# S100b on the square lattice

**S100b optimality certificate for review.** The maximum number of nonbonded H–H contacts in the specified two-dimensional square-lattice model is 50, corresponding to a minimum energy of −50. The 100-site walk printed by the program attains 50. This computation excludes every improvement. The contact interval [50,50] in `claim.json` is for S100b only. The combined problem also lists S100a and S85. The present computation makes no claim about those two sequences.

## Running the candidate

Use `python3 -I run.py` with assertions enabled, Python 3.12 and NumPy. No file besides the program is needed. There are no downloads, saved search tables, compilation steps, native helpers or worker processes. Local development used NumPy 2.3.5. The project pins 2.2.6. All tests use exact integer values. The counts accumulated by weighted histograms fit exactly in binary64. Floating-point logarithms only group work for throughput. Group order has no effect on the cases covered.

A successful run prints the witness moves, stage counts and the final line `{"interval": ["50", "50"]}`. The program reaches that line only after all generators have been exhausted without finding an improvement. A candidate improvement aborts the computation with its board and walk. A timeout or any unsuccessful exit provides no interval.

## Problem and credit

The benchmark is [hp-2d-square-benchmark-100mers](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers). The known scores are due to prior work, including [Lesh, Mitzenmacher and Whitesides](https://www.cs.mcgill.ca/~sue/papers/hp-model.pdf). Credit for the explicit walk string and earlier perimeter and row arguments goes to mrcoven94 in [#472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472) and [#564](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/564). The Python implementation and internal checks here were developed with OpenAI Codex.

## Outline

The score check expands 99 unit moves, checks that all 100 positions are distinct and counts unordered nonconsecutive H pairs at lattice distance one. The supplied walk attains 50. It remains to exclude 51 or more. The proof splits the marked set into disconnected and connected cases. For a connected set, use the shorter side as width. A box of width at most ten goes to `narrow_boards`. The sole wider possibility is an 11 × 11 square, handled by `square_boards`.

Each generator admits extra layouts, as it need only preserve a representative of every possible improvement. Whole-layout filters and an exact placement search test the remaining candidates. An orientation reduction always retains at least one representative because the two checkerboard colors have equal quotas and a reflected or rotated walk realizes the same contact count.

## Disconnected marked sets

For a finite set B of square-lattice cells let p(B) be half the number of exposed edges. It equals twice the population less the number of internal undirected edges. Write H for the H sites, and Q for the singleton P sites with an H immediately before and after in the sequence. S100b has 56 H, eight Q and 39 bonded HH pairs. If C counts nonbonded HH contacts, p(H) = 112 − 39 − C = 73 − C. An improvement implies p(H) ≤ 22.

Within each component of the union K of H and Q, adding Q to its H portion cannot increase the half-perimeter. Each Q has at least two H neighbors and lies in the H box. Every extreme row or column containing Q contains H as well. No two successive rows in a component's box can be devoid of H, since each Q in an H-free row needs H directly above and below. A connected component of half-perimeter d has bounding dimensions of sum at most d because each occupied line contributes at least one run. Thus its area is at most floor(d²/4). This area bound remains true for a union by summing over components and bounding the sum of squares by the square of the sum.

Each consecutive chain block of H and Q belongs wholly to one component. The shortest block has size two. If K is disconnected, select a component of minimum half-perimeter d. We have 3 ≤ d ≤ 11. The remaining components together have H half-perimeter at most t = 22 − d. `splits` tries every nonempty proper block subset. Its summaries count H, Q and H whose sequence positions require a bonded P. These last sites must be on the H boundary. Both selected and remaining sets must fit the corresponding area bounds, leaving 54 cases over all d.

Place the remaining component boxes in consecutive disjoint horizontal intervals and consecutive disjoint vertical intervals in the same order. No two boxes have adjacent sites. This preserves H degrees and Q candidacy. It may add other candidate sites, which only relaxes the test. After swapping axes if necessary the total width is at most floor(t/2), and there are no consecutive H-free rows.

The recurrence `strip` uses the row costs, pending neighbors and area bound explained for the narrow branch below. It minimizes the future count of surrounded H subject to each remaining demand for non-H cells with at least two H neighbors, ignoring color. A set with n H, q Q and b required boundary H needs at least q candidates and at most n − b surrounded H. Only one residual summary survives. It has t = 19, n = 54, q = 8 and b = 28. The two-site block has been removed. A further split could cover at most 4 + 56 = 60 of the 62 required sites since each remaining block has at least three sites and hence component half-perimeter at least four.

The search enumerates 288 qualifying row layouts for this residual case. A candidate with exactly two H neighbors must use both of them if chosen as a Q. No H can bond to two Q because the sequence contains no HPHPH. Consequently every H touching two or more degree-two candidates needs an omitted candidate, and an omission can resolve at most two conflicts. In each of the 288 layouts there are more than twice as many conflicts as omissions available. The disconnected case is exhausted.

## S100b width-ten halves

An H set with 51 or more nonbonded HH contacts has half-perimeter at most 22 since there are 56 H and 39 bonded HH pairs. This argument concerns the connected H plus Q case with width at most 10. Q denotes an isolated P between H. Its site must have at least two H neighbors. Write X for all non-H sites having at least two H neighbors and I for the H sites with four H neighbors. Every site of I must be occupied by an H index with no chain P neighbor. Each checkerboard color must contain exactly 28 H, at least 4 X and at most 13 I.

This section proves coverage of the perimeter cut and the grouping of physical layouts. The following sections justify the remaining filters and the complete chain placement search.

### Row cost

Write |x| for the population of a ten-bit row x and r(x) for its number of runs of ones. A transition from x to y costs r(y) plus the number of ones in y absent in x. Starting from the empty exterior, this sums to the number of horizontal and vertical runs, which is the half-perimeter. A row can be empty inside the H box, but two adjacent empty rows are impossible. A row devoid of H must then contain Q, and a Q in that row needs an H on both vertical sides. Both outer rows are nonempty.

A partial board with k sites in its last row and d cost left can add at most

$$
B(k,d) = \max_{0\le j\le d} j\min(10,k+d-j)
$$

sites. Indeed, j future nonempty rows use at least j horizontal runs and leave at most d minus j additional vertical runs. In each future row, every occupied column is inherited from the current row or paid for by such a new run.

### Choosing the join

For a full board of cost p, write P_i for the row cost up to and including row x_i, c(x) for r(x) + |x|, and

$$
D_i=2P_i-c(x_i).
$$

For consecutive rows x and y the increment in D is r(x) + r(y) + |x △ y|. It is strictly positive because there are no consecutive empty rows. Every c is at most 11. A set of 56 H has half-perimeter at least 15, since the numbers of occupied rows and columns have product at least 56 and sum at least 15. Thus the first D is below p and the last D exceeds p. Cut immediately after the last i with D_i ≤ p.

Reversing the row order, the cost from the far end through the same row x_i is p − P_i + c(x_i). This follows by counting runs on the two overlapping pieces. Each run through x_i is counted twice and all others once. Consequently the reverse D at this row is 2p − D_i. Both detached halves, read from their respective outer ends toward the join, obey D ≤ 22 at every step. The bottom half has strict inequality at the join. Collecting all such prefixes once supplies the possibilities for both sides.

More precisely, take two halves of costs u, v with join rows x, y. The full cost equals u + v − |x ∩ y| because the only newly joined runs are vertical pairs across the cut. Restore the exact test

$$
2u-c(x)\le p,\quad 2v-c(y)<p,\quad p=u+v-|x\cap y|\le22.
$$

These comparisons give the unique cut above. Both halves contain their own nonempty exterior row, so each contains between 1 and 55 H sites.

### Future interior bound

At each row, the other three known neighbors of a site are the two horizontal sites and the row just read before this one. Among non-H sites, credit those with two or more known H neighbors immediately. Keep a pending mask with the following two kinds of site.

* An H with all three known neighbors H will enter I exactly if the facing site in the next row is H.
* A non-H with one known H neighbor will enter X exactly if its facing site is H.

The pair of the last row and pending mask suffices to count the increments to I and X on any next row. In this uncolored calculation a pair and its horizontal reflection have the same set of future costs, so the smaller encoding represents both.

For a reachable pair, remaining H count n, remaining cost d and unmet total X demand q from 0 through 8, U is the minimum number of additional I needed to complete the rows and meet that demand. For n = 0 a completion is possible exactly when q = 0. Otherwise take the minimum, over next rows obeying the area and cost bounds, of the new I count plus the child value with its unmet demand reduced by the newly credited X count, floored at zero. The value 63 or greater represents impossibility. Increasing n in the reverse calculation is valid because every nonempty row decreases n. Within a fixed n and d an empty row can follow a nonempty one, so the reverse calculation processes the empty-row states first.

The reachability pass visits every pair and budget required by a complete board, starting from the empty exterior. In each subsequent construction step, total additional X demand is at least the sum of the two color deficits. Thus one may discard a half when the I already credited plus this uncolored minimum exceeds 26. This never excludes a half of a valid complete board.

### Enumerating and storing

The enumeration grows from the outer end. For spent cost u and last row x, the table of next rows puts first the y requiring least population in the already generated half to satisfy the remaining area bound. In exact terms the threshold is

$$
\max(0,56-|y|-B(|y|,22-u-\operatorname{cost}(x,y))).
$$

Rows violating the bound on D receive threshold 57. Each row with threshold no greater than the current H count is considered. The new totals are checked against the H and I quotas and U. On appending a row, the new row becomes row zero of the half. This interchanges checkerboard colors for all older rows. Each half stores counts in its local frame, with the least significant bit of row zero even. For a top half with A sites and E even sites, the bottom half must have 56 − A sites and 28 + E − A locally even sites. Across the join, the two nearest rows are adjacent and their local colors are opposite.

### Reducing the number of stored halves

Take the H half-perimeter p ≤ 22. For row x with cost u paid from the top through x, define D = 2u − |x| − runs(x). D increases strictly along the board. Reversing vertical order changes the D of a fixed row to 2p − D. Cut immediately after the last row with D ≤ p. The upper half therefore has terminal D ≤ p, and the lower half read from the bottom has terminal D < p. Let A be the H population of the upper half.

* If D never equals p, reversing the board swaps the populations of the two halves. Retain A ≥ 28.
* If D equals p on row x, whichever direction is chosen, x is the final row of the upper half. The upper populations in the two orientations sum to 56 + |x|. Retain 2A ≥ 56 + |x|, which implies A ≥ 28.

In particular, a detached half with terminal D = 22 can only serve as the upper half in the equality case at p = 22. It need not be stored when its population is less than (56 + |x|)/2. The implementation still visits its continuations, so a storage choice cannot suppress a later row.

Translate to place an H in column zero. If the lower outer row is t and the full width is w, one of the two left-aligned horizontal reflections has t ≤ rev_w(t). This orientation has t ≤ rev_10(t) as well, since rev_10(t) = 2^(10−w) rev_w(t). Use this latter, weaker condition to load the lower half. Load both orientations of the upper half. The storage mechanism initially keeps only halves with outer row b ≤ rev_10(b), then restores missing upper halves by reflection, reversing the checkerboard labels. A palindromic b needs no copy. The horizontal operations do not alter the cut or either vertical test.

These rules retain at least one image of each feasible improvement. Some groups still include more than one symmetric image. Since the program does not restore symmetry weights, the count here includes only the retained orientations.

Each stored record groups the population and even count, and retains the outer-to-inner length. Its rows are kept nearest to the cut first. The first six rows occupy distinct ten-bit fields of a 64-bit word. Any additional rows are stored separately. The implementation asserts every emitted half has at most ten rows. This assertion is checked while expanding the tree, never used to suppress a continuation. On loading, the code recovers the two population fields from the bucket key, recomputes the half-perimeter and all four X and I counts from the rows, and pads with zeros. The counts X and I on each side may increase on joining. Newly credited sites can occur only in either of the two rows at the cut and are determined by the pending mask facing the other half.

For arithmetic, the largest possible row charge is 11. The constraint D ≤ 22 implies spent cost at most 16. Counts of sites and the computed deficits fit the unsigned 16-bit fields. In the area test, infeasible next rows with negative residual budget receive the exclusion threshold 57 because they also violate the bound on D. The minimum-cost table uses bytes, where a finite interior count is at most 56 and the unreachable sentinel 63 plus at most 56 also fits. Half counts are accumulated in signed 64-bit fields. Candidate row indices and block prefix sums fit signed 32-bit fields, since a parent block has at most 180,000 entries and each row has at most 1,024 possible successors.

### Matching the signatures

For each upper population A and seam-relative even count E, the lower population and local even count are 56 − A and 28 + E − A. In `prepare`, each side is grouped by detached perimeter u, a bit indicating whether that half contains column zero, row x nearest the seam, pending mask t, both detached X counts and both detached interior counts. The pending mask marks precisely the H sites with three known H neighbors and non-H sites with one known H neighbor. X denotes a non-H site with at least two H neighbors. A detached interior is an H site with four H neighbors.

For a pair of row groups (u, edge, x) and (v, edge′, y), require one or both edge bits and compute p = u + v − |x ∩ y|. Test the cut and population restrictions above. At this fixed pair of row groups, all adjusted counts on a side depend only on that side's signature and the opposing row. In `proj`, signatures with identical adjusted counts in the same row pair are collected into a subgroup. Every member of a subgroup can pair with every member of a compatible opposing subgroup. Compatibility requires at least four X and at most 13 interiors on each color. The upper and lower row phases are opposite. Multiplying subgroup sizes counts the corresponding physical pairs.

The side signature contains the five-bit half-perimeter and the single left-edge bit, then ten bits each for x and t and five bits per count. Detached half-perimeter is at most 16, so the half has at most 32 boundary edges and at most 16 X. Each detached interior count is at most 13. The adjusted count word uses four bytes in order X on each color followed by 13 minus I on each color. When joined to a given row, any negative interior allowance is detected by a high bit in the corresponding byte. If subtraction in an earlier allowance borrows from the next byte, the earlier byte still has its high bit set and the word is discarded. Every retained allowance lies from zero to 13. In a pair, the two X sums must reach four and the two allowance sums must reach 13. Adding 124 to each X sum and 115 to each allowance sum sets a byte's high bit exactly when its threshold is reached. The full perimeter is at most 22, so X sums cannot exceed 22. Allowance sums cannot exceed 26. No byte can reach 256. The comparison reads the resulting bits as an unsigned word.

### Information available before joining individual boards

At a matched row pair, x is the local H mask and y is the opposite H mask. The interior mask on the local first row is x ∩ t ∩ y. For a non-H site of x, two or three already known neighbors imply that the site is outside t and has a horizontal H neighbor. Conversely a site outside t with a horizontal H neighbor already has at least two known neighbors. The remaining X sites are exactly the non-H sites in t ∩ y.

### Separating groups by slack

Each compatible pair of adjusted count groups has an exact four-component slack vector. In upper color order its entries are the two counts of X less four, followed by the two values 13 minus the corresponding interior counts. The two X entries count the X sites that must remain unused as singleton P. The last two entries count plain H available outside interiors. The packed subtraction is unsigned within each byte because the group comparison has already established all four lower bounds.

Assign a class to every compatible pair. The two bits state whether the respective X slacks are strictly positive, giving four classes. The same class key in upper colors is used on both sides. Only the numerical slack values passed to the lower half's score test are reversed by color.

For a given adjusted group and a given class, take the union of opposite H, empty, X and interior masks over the group's partners in that class. The complement of the empty union is the required H mask. Likewise maximize each of the four slacks independently over these partners. All detached signatures of the adjusted group can use these bounds. Take the same unions and maxima again over all adjusted groups, including other row-pair blocks, in which the same detached signature occurs with this class. As a result the bounds are conservative for every actual pair using that signature and class. A mask union of zero means no such partner exists, since a live partner supplies both the H mask and its complement as distinct fields.

The compact record for a side contains one occurrence of every detached signature in each live combination of adjusted group and class. Matched pairs are renumbered using these combinations. Thus an individual half can be scored in more than one class, but every full pair has a single class and is processed only with the two corresponding scores. No opposing mask or favorable slack from another class is required.

The scoring callback receives half layouts in lexicographic order of detached signature and class. It returns a selection and per-half charges. Counting selected layouts per key and taking prefix sums gives a range for every key. Each adjusted group and class receives the concatenation of the selected ranges of its member keys. A group pair with an empty side cannot contribute any selected layouts. In each resulting record pair k corresponds to the Cartesian product of the two ranges beginning at offsets[k] with lengths counts[k]. Several pairs can reuse the same range, and ranges can have gaps after partner deletion. The necessary nature of the callback's tests is a separate obligation.

### Arithmetic and coverage

The generator stores 77,585,146 halves before loading by population. Even the square of twice that count is below 2⁶³. Multiplicity products, the total number of physical pairs and all subtotal counters fit signed 64-bit integers. The largest loaded buckets contain 835,220 upper and 1,615,066 lower halves. There are no more signatures than halves. A row-pair block fits the target of 1,350,000 detached signature pairs unless it contains a single oversized row pair. Even in this case neither side can contribute more adjusted groups than its loaded half count. Group indices with four classes fit in signed 32 bits. The products of adjusted group counts are accumulated in signed 64-bit arithmetic and checked against the signed 32-bit bound before expansion.

In this run 453,382,505 adjusted subgroup pairs were compared and 36,049,787 met the perimeter, color and symmetry restrictions. These represent 29,174,466,991 physical pairs. Summing the two component multiplicities over the compatible subgroup pairs gives 1,776,200,743 upper memberships and 619,603,873 lower memberships. Every range expansion within a block is bounded by the corresponding total. Both are below 2³¹ and exactly representable as binary64 integers. These counts describe coverage before the individual half tests. They include some symmetry copies.

## Screening half-layouts for S100b

The function `score` uses necessary conditions for a walk on the full
layout. It evaluates them on pieces that can be reused for many joins.
Sequence positions below start at 1. The argument concerns the width-ten
search. Each piece has the cut row first, up to ten rows of H masks, and
zeros in the unused rows. In a piece, color 0 means that the row index
plus the column index is even. Two facing cells at the cut have opposite
colors, so color 0 on one piece is color 1 on the other.

Write X for the non-H sites with at least two H neighbors, I for H sites
with four H neighbors and B for the remaining H sites. Write Q for a
singleton P flanked in the chain by H. Every Q lies in X. A plain H has
no P chain neighbor, including the terminal H100. Every member of I
is plain. The chain has four Q and thirteen plain H on each color.
Thus for each color c the **full layout** has exactly

* x(c) = |X on c| − 4 unused X sites,
* s(c) = 13 − |I on c| plain H sites in B.

A negative count rules out a walk. Inputs `qe, qo, se, so` are upper
bounds on x(0), x(1), s(0), s(1), respectively, for the completions being
screened. Looser upper bounds weaken the tests safely.

### Neighbor information at the cut

For every completion, the opposite H row contains `lo` and is contained
in `up`. The opposite X and I rows are contained in `x0` and `i0`.
These are the only outside-row assumptions made by the screen.
A non-H site beyond an extreme row or column of the H box has at most
one H neighbor. Thus all X sites are in that box. The two-bit left
shift leaves space on both sides for an ordinary P next to H and a
second ordinary P next to that P. The shift preserves color. H and X
require no columns beyond the strip.

The function `degree` computes masks of sites with at least two, at
least three and exactly four H neighbors. Only the cut row depends on
the opposite piece. Using `lo` there gives lower masks `xl, y, il` for
X, sites of H-degree at least three and I. Replacing it by `up` gives
upper masks `x, yh, hi`. Consequently `b` contains B.

The operators `nh`, `nq` and `nf` take neighbors of masks for H,
Q and ordinary P, respectively. Across the cut they allow any member
of `up`, `x0` and the complement of `lo`, respectively. At the far
edge only ordinary P can enter from beyond the array, so `nf` admits
the entire last row. Tests counting actual conflicts within a piece
instead use zero outside the piece. The predicate `pair(a,b)` for
two H roles requires a neighbor in each mask and at least two neighbors
in their union. This keeps all true assignments to distinct neighbors
even if the role masks overlap.

### Rigid sites and required Q positions

Each H in `rigid` has at least three H neighbors and cannot be in I.
Its unique non-H neighbor is its only possible P chain neighbor.
Group these counted H by that site. A group of size k requires at
least max(0,k − 2) plain H because a P can bond to at most two H.
The groups are disjoint. The group centers in `tr` charge one and
those in `qq` charge one more, both to the opposite color. No group
is charged across the cut. The resulting fields `be, bo` are lower
bounds on the required boundary plain H of the two colors.

Subtracting these charges from the upper bounds on s gives `de, do`.
A negative remainder is impossible. If a remainder is zero, each
counted group of that H color must attain its minimum and no other
boundary H of that color can be plain. Therefore every center of
two or more such rigid H must be a Q bonded to two counted rigid H.
These centers form `qs`. This explains the color reversal in `sat`.
A group split across the cut causes no problem. The argument uses only
the counted group in this piece, which already has to attain its own
minimum.

If the upper bound on x(c) is zero, all definite X of color c must be
Q. Together with `qs` these give `req`. A required Q with at most
two possible H neighbors needs both. The H so identified in `must`
must flank Q. In particular they cannot be plain. On a saturated
color a boundary plain H must be a rigid member of a group of size
at least three. These observations justify the upper plain mask `pl`.

An ordinary P is outside H and `req`, and has at least one ordinary
P neighbor by the sequence. It is therefore in `prep`. At a center
of a nonempty saturated rigid group, at least one H in that group
must bond to the center. An ordinary P there could not also bond to an
H of degree at most two because it has at most one H chain neighbor.
Thus `safe` contains every ordinary P bonded to an H of degree at most
two. Similarly a Q in `qs` cannot bond to an H of degree at most two.
The mask `Q` in the code is the upper X mask with `qs` removed.

### Role masks

Each H flanking a Q is in B. If it does not have three H neighbors,
it must touch a Q outside `qs`. This gives the upper mask `N`. The
following table lists the roles used by the screen.

| Mask | H positions it must contain | Reason |
|---|---|---|
| `d` | 18, 19, 21, 22, 61, 62, 81, 82 | Both members of a QHHQ pair lie in N. |
| `s` | 59, 84, 87 | Each touches Q and an ordinary P, hence has H-degree at most two and touches a member of `safe`. |
| `P` | 4, 5, 8, 11, 14, 27, 36, 41, 44, 49, 74, 77, 91, 98 | Each touches an ordinary P and is outside `must`. Its ordinary P must be in `safe` if its H-degree is at most two. |
| `mid` | 15, 78, 90 | Each is plain with distinct neighbors in P and N. |
| `j` | 16, 79, 89 | Each lies in N and touches a member of `mid`. |
| `k` | 24, 64 | Each lies in N and touches a plain H with a plain H neighbor. |

These masks give initial upper domains for all Q positions.

| Initial domain | Q positions | Necessary pair of adjacent H roles |
|---|---|---|
| `q17` | 17, 80 | d and j |
| `q20` | 20 | two distinct d |
| `q23` | 23, 63 | d and k |
| `q60` | 60, 83 | s and d |
| `q88` | 88 | s and j |

The last two domains exclude `qs` because their s neighbor has at
most two H neighbors.

### Propagation through the sequence

The segment H84–P85–P86–H87 requires H84 in `bi` next to Q83 and
H87 in `ui` next to Q88. P85 and P86 lie in `safe` and are next to
H84 and H87 respectively, hence lie in `t` and `r`. An H84 in this
piece must reach `t` and then `r` in two steps. Both intermediate
masks are ordinary P domains, so the steps use `nf`. This retains
H84 in `bi` and similarly H87 in `ui`. Intersecting the Q83 and Q88
domains with neighbors of these H masks is then necessary.

Q20 touches H19 and H21. H18 and H22 are in `d` next to Q17 and
Q23 respectively, so both lie in `df`. Thus H19 and H21 are distinct
members of `d` next to `df`. The two-neighbor test permits the
opposite H upper mask at the cut.

For any run QHHQ both H positions are in `d`. A mask containing the
first Q propagates by `nq` to its H neighbor, then by `nh` to the
next H neighbor and by `nh` again to the second Q. This is `triple`.
Apply it to Q20 to support Q17 and Q23, to Q83 to support Q80 and
to Q60 to support Q63. The latter two pairs are also tested in reverse.

Every Q except Q88 has to touch a d site. Their seven domains form
`qa`. Each d site touches another d and one of the seven Q.
The s sites touch Q60, Q83 or Q88, the j sites touch Q17, Q80 or
Q88, and the k sites touch Q23 or Q63. Thus the refined union
`possible` contains every H flanking Q. For each of the seven Q
positions, one neighbor must be in the refined d mask and one in
j, k or s, except Q20 which requires two d neighbors. Q88 instead
requires distinct neighbors in `ui` and j. Finally a Q of degree two
cannot use an H outside `possible`. These operations preserve all
true Q in `q`. In particular at least seven sites must lie in `qa & q`
and at least one in `q20 & q` across the pieces. These are the last
two fields `a, m`.

### Unused X and boundary plain requirements

Every definite X in `denied` lies outside the possible Q and is
unused. Among the remaining definite X take those with at most two
possible H neighbors. Each such site used as a Q needs both neighbors.
No H can bond to two Q, by the sequence. Each H touching two or more
of these sites therefore requires an omission. One omitted site can
account for at most two such H, both of the opposite color. Add the
ceiling of half the number of these conflicts to the count of definite
exclusions. This gives `xe, xo`. Conflicts are counted using only sites
in this piece, making the separate upward rounding safe.

The mask `w` removes from H all possible interiors, neighbors of
interiors, d and s. Every remaining site is H4 or H5, itself a
boundary plain H or bonded to a boundary plain H. The exceptions
are of opposite colors and each plain can serve at most two chain
neighbors. Thus `we, wo` summed over the pieces are at most
1 + s(c) + 2s(d) on each color c with opposite color d.

The stronger test uses `v`, which additionally excludes j. Consider
any independent subset U of these sites under lattice adjacency.
At most one of H4 and H5 can be selected because they are bonded.
Each selected plain H uses itself. For every other selected H, the
following table gives its required plain chain neighbor.

| H index in U | Assigned plain H index |
|---|---|
| 8, 11, 14 | 9, 10, 15 |
| 24, 27 | 25, 26 |
| 36, 41, 44, 49 | 37, 40, 45, 48 |
| 64, 74, 77 | 65, 73, 78 |
| 91, 98 | 90, 99 |

The right-hand indices are distinct. Removing j matters because H16,
H79 and H89 could otherwise use H15, H78 and H90, already in the
table. All assigned sites are boundary plain H because no member of
`v` is in I or next to I. A site assigned to itself cannot also be
assigned by the table because U is independent. Hence every such U
has size at most 1 + s(0) + s(1). For each color take all `v` sites
on that color together with all isolated `v` sites on the other color.
The mask `z` certifies isolation by excluding sites facing any possible
H across the cut as well as sites touching `v` in this piece. The two
unions with `z` give the fields `ve, vo` and each is independent
even after combining pieces.

The mask `pp` contains H4 and H5, adjacent members of P. All other H
are plain, touch plain, or have roles d or s. This proves the `bad`
test. A true assignment also satisfies `must` contained in `possible`
and `req` contained in `q`.

### Early pruning within each half

Before refining the role domains, discard halves with a negative remaining boundary plain quota after the rigid group charges. Apply two additional inexpensive tests to the entire batch.

* Form a preliminary V by removing from H all possible interiors and all neighbors of possible interiors or possible X. This is a subset of the V in the independent-set argument since d, s and j all require adjacency to a Q. The masks `hi` and `x` supply upper bounds within this piece, and `i0` and `x0` supply upper bounds from the opposite cut row. For either color, its part of this preliminary V together with all isolated members is independent. As in the refined calculation, do not count a vertex as isolated if it may face an H in the other piece. Each count must be at most 1 + se + so.
* Each definite X with at most two possible H neighbors must use both if it is chosen as Q. Count each H that touches two or more such sites within the piece. Since no H has two Q bonds, at least one X at each conflict must be left unused. Each unused X can account for at most two conflicts of the opposite color. The conflict counts are therefore at most twice the corresponding upper bounds on unused X, with colors exchanged.

The remaining half indices pass to role refinement in their original order. Every input mask and quota array uses the same selection. The final Boolean flags and charges scatter back to those original indices. Rejected indices never contribute charges to a join.

### Combining scores

All charges are nonnegative, so a single piece can be rejected if
its charges exceed the upper bounds for a complete layout. The first
eight fields are added to the other piece's corresponding fields with
the two entries in each pair interchanged. The last two are added
without interchange. The resulting necessary bounds are

| Fields | Test after addition |
|---|---|
| `xe, xo` | at most x(c) |
| `be, bo` | at most s(c) |
| `we, wo` | at most 1 + s(c) + 2s(d) |
| `ve, vo` | at most 1 + s(0) + s(1) |
| `a, m` | at least 7 and at least 1 respectively |

The right sides may use safe upper bounds for x and s. In particular
they may be computed from upper X and lower I counts for a whole group.
All color counts use the local parity convention until this addition.
The signed-byte counts fit because there are 56 H, at most 22 X
(each needs two of the at most 44 exposed H sides), and at most ten
extra sites per piece in an upper X mask from uncertainty at the
cut. Only the cut row can gain those extra sites. Each group charge
is bounded by the population of the H sites charged, and each
unused-X charge by the count of definite X. Comparing the summed
fields uses integers with no floating-point thresholds.

## Packed comparisons and layout assembly

Each record from `families` specifies an upper range, a lower range
and four full-layout allowances in upper colors. These are the exact
unused X counts x₀, x₁ and remaining plain H counts s₀, s₁ after the
adjustments at the cut. The maxima used to screen halves individually
are no longer needed. Ranges use their own explicit starts and lengths.
They can be reused in several products and need not be contiguous.

### Ten simultaneous inequalities

`setup_side` interchanges the two color entries in each of the first
four pairs on the lower side. For each of the last two fields, with
required minimum m equal to 7 or 1, replace the count a by
m − min(a,m). The two resulting costs sum to at most m precisely when
the original counts sum to at least m. The ten upper budgets in order
are

    x₀, x₁, s₀, s₁, 1+s₀+2s₁, 1+s₁+2s₀, 1+s₀+s₁, 1+s₀+s₁, 7, 1.

The program checks that all allowances are between 0 and 7 and that
s₀+s₁ ≤ 7. Thus every budget is at most 15. All costs are nonnegative,
so capping them at 16 cannot affect a comparison.

The ten fields use six bits each, occupying the low 60 bits of an
unsigned 64-bit word. Subtract the two packed costs from the word of
budgets increased by 32 in every field. Each initial field lies between
32 and 47 and each cost is at most 16, so neither subtraction borrows
between fields. The bit of value 32 remains set precisely in fields
whose original budget covers both costs. Testing those ten bits together
therefore implements the ten inequalities. A padding word of 16 fails
the first inequality even when its partner costs zero.

The early reflection test uses the spare four high bits of the packed comparison. Let a be the upper width, b the lower width and t the lower outer row. Write r for its ten-column reflection. The test for a width w is that t is at most r shifted right by 10 minus w bits. This becomes no harder as w increases, and always passes at width ten for a loaded lower half. If b passes, set the lower charge to zero. Otherwise let the lower charge be the number of failing test widths from five through nine. Write m for the least passing width from five through ten. This count is m minus five. The upper charge is the minimum of five and 10 minus a. A charge sum over five would imply b fails, m exceeds five, and a is below m. Then both a and b fail, so their maximum fails as well. It is safe to require a charge sum at most five. The charges sum to at most ten. Subtracting them from 13 cannot borrow, and the lane's high bit remains set exactly on success.

### Reusing the packed scores

The ten charges and the high reflection field of an individual half depend on the selected layout and its slot. The partner supplies the other half and determines the budgets for the sum. Thus each selected half in each slot can be packed once before expanding the member ranges. For a member position j, gathering packed values at j gives exactly the same word as packing the individual fields gathered at j. The direct test interface retains the option to supply unpacked fields.

To keep the rectangular arrays small, bucket upper lengths b by the integer part of 4 log b. Within each bucket sort lower lengths h in decreasing order. The sorting key is the bucket number multiplied by 2³² minus h. Positive lengths fit signed 32 bits, so different buckets have disjoint key ranges. Cumulative counts locate the end of each bucket. The maximum upper length remaining in the bucket and the first lower length bound both lengths in the next block. Each iteration consumes a positive number of successive products, with the last block ending at the bucket boundary. A single oversized product is divided into stripes. The resulting enumeration covers each product regardless of bucket boundaries. Padding gathers an extra element holding the word 16, so the same first-field rejection applies.

### Table for dimensions and outer rows

For any outer row t the possible widths w run from 1 to 10. Its reflection in w columns is the ten-column reversal shifted right by 10 − w. This expression increases monotonically in w. Its first value at least t, if it exists, is at width m equal to one plus the number of failures. Otherwise m is 11. Equality is possible only at m because the occupied outer row is nonzero and a positive reflected value at least doubles on advancing a width.

Each side uses its own width and height, both in 1 through 10, and the m of its outer row in 1 through 11. The lower side also records whether m is an equality. Subtract one from every dimension and threshold before encoding. In row-major order the upper fields (height, width, threshold) use radices 10, 10, 11. The lower adds a final radix 2 for equality. The maximum indices are 1099 and 2199. Multiplying the upper index by 2200 and adding the lower index gives a unique in-range address in a table of 2,420,000 bytes.

The table first uses the greater width and the sum of heights. If width exceeds height or their sum exceeds 22, reject. The table uses values one below the actual dimensions, so its sum bound is 20. Require the full width to reach the lower threshold. In case of lower equality at that width also require the upper threshold. This is exactly the original comparison of the bottom and then the top against their true-width reflections. Entry zero rejects, entry one retains a nonsquare and entry two retains a square for the additional moment test. Vertical ties and the moment test are unchanged.

For row reconstruction the first ten slots hold the upper rows in reverse order, the next ten the lower rows, followed by six empty rows. The window starting at 10 minus the upper height has length 17 and fits even for an upper height of one.

### Traversal and reconstruction

Sorting by approximate product dimensions only reorders records. Both
starts, both lengths and the packed budget undergo the same permutation.
Each block forms a rectangular array on each side, padding shorter
ranges. Stripes of the upper array partition its columns and each stripe
is compared with every lower column for the same record. In a flattened
array of shape (records, upper stripe length, lower length), successive
divisions by the last and then the middle dimension recover the lower
column, upper column and record. Adding the stripe and block starts
recovers the original coordinates. The program checks the columns
against the actual lengths before gathering the two half-layout IDs.

For each joined pair column zero is occupied on at least one side.
Thus the maximum of the two occupied-column bit lengths is the true
width w. Each half is stored with its row nearest the cut first. Its
length is the last nonempty row index plus one, since the outer row
is occupied. This retains any empty row at or near the cut. The sum
of lengths is the height. Retain height at least w and the sum of
dimensions at most 22. The bottom mask b is compared with
`rev10[b] >> (10-w)`, its reflection within the true width. A horizontal
reflection always leaves an image satisfying this comparison. Choosing
that image is compatible with the earlier lower-half restriction
b ≤ rev10[b], since rev10[b] is the true reflection shifted left by
10 − w. Reflection does not affect the vertical cut or the population
test, and equal checkerboard quotas permit either color orientation.

The program checks that the retained height is at most 17 before
assembly. For a feasible improvement this bound also follows from
the rectangular equality case of the square argument. With height
at least 18, width at most three cannot accommodate 64 marked sites
under the dimension budget. The only other possibility is 4 × 18.
Here the marked set K has interval columns and every Q has exactly
two H neighbors. At most one Q can be straight by the bound S + D ≤ 1.
Every bent Q is an endpoint of a K column since one vertical neighbor
is absent. There are only eight column endpoints, counting both ends,
and the top and bottom rows each contain an H at an endpoint. This
leaves at most six endpoints for at least seven bent Q, a contradiction.

Batching preserves the pairing of IDs and flushes the final partial batch. The 17 rows reconstructed for each retained pair represent the full H set, with zero masks after the final occupied row.

### Choosing among reflected layouts

The vertical population choice can be a tie. When the last upper row x has D < p, the reversed upper population is 56 − A. A tie requires A = 28. When D = p the reversed upper population is 56 − A + |x|. A tie now requires |x| = 2A − 56. Since |x| ≤ 10, all ties have 28 ≤ A ≤ 33. Every retained pair with A = 28 is a tie, including a possible D = p row of zero population.

For these ties, let h and k be the upper and lower heights. Vertical coordinates y run from −h to k − 1. Retain the orientation for which the sum of y over H is at most 28(k − h − 1). This selects the centroid at or above the midpoint of the full height. Vertical reflection negates its displacement from the midpoint, even if the cut moves by one row, since translation leaves the displacement unchanged.

After that choice, compare the bottom row with its reflection in the true width, breaking a tie by the top row with the same rule. This horizontal choice preserves the vertical test. The constraint on the bottom row used earlier to load a lower half is respected by the resulting image.

For horizontal coordinates x define the projected second moment to be 56 times the sum of x² over H minus the square of the sum of x. Define the vertical moment identically using y. Since there are 56 H, these values are unchanged under translation, and reflection in either axis. In the width-ten search, for a square H box one may require the vertical moment to be at most the horizontal moment. Transposing the axes exchanges the moments and preserves the width restriction for a square. The vertical and horizontal orientation choices in the perimeter cut leave the moments unchanged. Ties are retained. To combine the halves before assembly, measure y as −1 minus the row index in the upper half and as the row index in the lower half. The first moments and sums of squares then add across the cut without any translation. All absolute coordinates are at most ten. Intermediate values fit signed 32-bit integers.

## S100b in the 11 × 11 square

This case assumes the separate connected-core reduction. Let H be the 56 H sites, Q the eight singleton P sites flanked by H, and K their union. The S100b sequence has 39 bonded HH pairs. Its 28 H of each checkerboard color include 13 per color with no bonded P, counting the terminal H. There are four Q of each color and no QHQ subsequence.

### Equality at the perimeter bound

For a finite set A write p(A) for its half-perimeter, equal both to twice the population minus the number of internal grid edges and to the total number of runs over all rows and columns. An improvement has p(H) ≤ 22. Each Q has at least its two bonded H neighbors, so p(K) ≤ p(H), with equality only when each Q touches exactly two H and no two Q touch. The two H neighbors put Q inside the H box. Connected K spans every row and column, so an 11 × 11 box forces p(K) = p(H) = 22. Every K row and column is an interval. Consecutive K rows overlap, as do consecutive K columns. All H neighbors of any Q are its bonded flanks, so no H touches two Q.

Call a non-H site with at least two H neighbors an X. It has exactly two. Outside K, opposite H neighbors would force it into K by the interval property. Inside K the assertion holds for every Q. Write X also for the count of these sites. Let S count the Q with opposite H neighbors. Let D count 2 × 2 windows containing just two diagonally opposite H, with the other two sites arbitrary non-H.

Each D window has exactly one Q. Without a Q its two K rows would be disjoint, as each interval stops at the missing corner on its side. Two Q would share an H. Both vacant H corners are X sites and each is unique to its D window because its two H neighbors determine the window. Thus X ≥ 8 + D. If c₁ and c₃ count windows with one and three H respectively, the X sites with perpendicular H neighbors give

    c₃ = X − S − 2D.

The 64 K sites have 64 − 11 vertical edges. Each overlap of consecutive rows of size t contributes t − 1 full K windows. Hence there are 53 − 10 = 43 full K windows. Only a Q with perpendicular H neighbors can belong to a full K window. It belongs to exactly one unless it is in a D window. A full K window has at most one Q since adjacent Q are impossible and diagonal Q would share their H flanks. The number f of full H windows is therefore 43 − (8 − S − D) = 35 + S + D.

There are 112 − 22 = 90 internal H edges. Sum over all 2 × 2 windows the number of H minus twice the number of internal H edges in the window, plus four for a full window. A site is counted four times and an edge twice. Comparing the sum by window type gives

    c₁ + 2D − c₃ = 4(56 − 90 + f) = 4(1 + S + D).

Let I count the H surrounded on four sides by H. These must have no bonded P, so I ≤ 26. The excess E of exposed H sides over the number of boundary H satisfies E = 44 − (56 − I) ≤ 14. Let T count H with exactly two opposite H neighbors, J the H without any H neighbors. Pairs of consecutive exposed sides at one H count c₁ + 2D. At a boundary H with d exposed sides such pairs contribute d − 1, except that opposite exposed sides contribute one less, and an isolated H contributes one more. Hence

    E = c₁ + 2D + T − J = 4 + X + 2D + 3S + T − J.

Each isolated H needs a Q neighbor by connectivity. That Q must be straight or in a D window since any full square around the Q would give this H an H neighbor. No Q serves two isolated H since that would be an entire three-site component of K. Thus J ≤ S + D. Combining inequalities gives

    14 ≥ E ≥ 12 + 2(S + D).

So S + D ≤ 1, with J = 1 whenever S + D = 1. The argument so far also applies to rectangular boxes of width plus height 22 because the full K window count is then 64 − width − (height − 1) = 43.

### The three initializations

Every Q except a straight Q or a Q in a D window can be bypassed between its two flanks via the opposite H in its full window. Thus if S + D = 0 the H set is connected. If S + D = 1, removing the unique isolated H and its Q leaves connected H after bypassing the remaining Q. In a K interval a Q strictly between its ends must be straight because its two neighbors in that interval cannot be Q. Each straight Q is alone in its perpendicular K line, by its degree and the interval property.

Use coordinates 0 through 10 with row 0 at the top. Reflections and rotations preserve feasibility.

- Mode 0 has S = D = 0. H rows and columns are intervals and consecutive rows overlap.
- Mode 1 has D = 1. In the absence of straight Q the isolated H is alone in both its H row and H column. The connected remainder must be entirely on one side of each. Place the isolated H at (0,0). Its diagonal partner is at (1,1), so the next row starts at 1. Column 0 has already been reached. The two X sites (1,0) and (0,1) count toward the same color quota.
- Mode 2 has S = 1. Rotate to make the straight Q vertical. Its row has no H. The isolated H has no others in its row, and the connected remainder lies beyond the empty row. Put the isolated H at (x,0), with x ≤ 5 by reflection. Row 1 is empty and row 2 contains x. The X site (x,1) counts toward the color opposite to (x,0).

The remaining nonempty H rows in each initialization are overlapping intervals, and their columns have no gaps. In mode 2 the initial x already occurs in the starting interval of the remainder. In mode 1 the singleton column cannot recur. Every case must reach both extreme columns.

### Python row graph

`square_boards` uses NumPy arrays and Python integers. Each output column contains one board as eleven uint16 row masks followed by six zero masks for compatibility with the general scanner. The low bit is column 0. Exhausting the generator checks the counts below. Sequence tests and full placement are separate stages.

In a sequence of overlapping intervals [l,r], the left endpoint cannot increase before it reaches 0. Otherwise column l disappears and would have to reappear en route to 0. After reaching 0 the endpoint cannot decrease because any column reintroduced that way was already visited. The right endpoint obeys the mirrored rule. The profile in `grid` consists of the interval, two flags for extremes reached and the subset of the interval with H above and on both sides. Intersecting this subset with the next row counts the interiors just determined. No final-row interior is possible.

For a transition from [l,r] in row y to [L,R] below it, L < l gives an X at (l−1,y), L > l one at (L−1,y+1). The right endpoint contributes (r+1,y) if R > r and (R+1,y+1) if R < r. These are exactly the vacant corners of three-H windows at this transition. Along with the special initial X sites they account for all X of a genuine layout. Even and odd counters refer to colors relative to (0,y), and switch on advancing a row.

The first pass in `dag` lower-bounds the additional interiors for a given height, profile, remaining X requirement from 0 to 8 and remaining H count from 0 to 56. It takes the minimum over next intervals, adding the newly determined interiors and reducing the X requirement. It ignores color. At zero rows the only successful state has no H or X requirement left and both extremes reached. Impossible costs can be capped at 63 since at most 26 interiors can be used. Column 57 in the cost table always stores this sentinel. A transition into a negative population reads the sentinel in this pass and is explicitly rejected in the colored pass.

The colored pass starts with an allowance of 13 interiors and a requirement of four X per color, less the special X credits. It keeps the difference d of accumulated H counts relative to the current row's color convention. A next row of even-column count minus odd-column count δ changes this difference to δ − d. Each subsequent interval can correct the difference by at most one. The lower bound from the first pass discards transitions that would exceed the combined interior allowance. At the bottom the remaining H count, d and remaining X requirements must vanish and both extremes must have been reached.

Each height is handled separately. The packed state uses 10 bits for one of 956 profiles, 6 bits for the remaining H count, 5 bits for d + 11, 4 bits for each interior allowance and 3 bits for each X requirement. The ranges 0–955, 0–56, 0–22, 0–13 and 0–4 fit respectively. NumPy's unique operation therefore merges only identical continuation states. The initial states of all three modes are included at their respective depths, retaining every initial row choice when two have equal continuation states. A reverse sweep drops edges to dead states. Every retained parent–child occurrence is stored, including the specific terminal profile on the final edge.

The helper `expand` enumerates every index in each supplied range, retaining the index of its source range. The traversal builds the last four rows grouped by state using this operation. At height one the terminal rows are already grouped by source. At higher levels each edge prepends its destination row to every continuation of its destination state. The last four rows have 16,826,934 total continuations across the state lists. Each seven-row prefix is joined to its own complete list. Batches only limit the intermediate array sizes. Integer indices into these tables fit signed 32 bits, and the cumulative lengths used to split the joins into batches use platform integers on the 64-bit runner.

Only mode 0 uses further symmetry. Choose an image minimizing the top row as a nonnegative binary integer with bit x for column x. Reflection requires l + r ≤ 10 there. Each extreme column and its reversal must have highest set bit at least r. Thus each extreme column first appears by row 10 − r and last appears no earlier than row r. The traversal uses these necessary bounds while expanding prefixes. The join compares the top mask with both orientations of the bottom and the two extreme columns. Ties may survive.

| Mode | Boards emitted |
|---|---:|
| 0, connected | 203,065,455 |
| 1, diagonal | 1,580,472 |
| 2, straight | 14,376,600 |
| **Total** | **219,022,527** |

These totals agree with the independent C++ traversal. The coverage argument comes from the geometry and graph construction. Counts alone do not imply that a fold is impossible.

## Full-layout tests for S100b

The input of each test is a batch of unsigned 16-bit row masks with one layout per column, bit zero on the left and at most eleven occupied columns. Full layouts are padded to 17 rows. The square branch can omit the final six zero rows when calling `preliminary`. A site outside the bounding box of H has at most one H neighbor. Thus all tests involving only H and sites with two H neighbors work without an exterior margin. All neighbors below are orthogonal.

Use one-based sequence indices. Call P between consecutive chain neighbors H a Q, and all other P ordinary. A plain H has no P neighbor along the chain. The other H split into those touching Q along the chain (N) and those touching only ordinary P along the chain among their P neighbors (role P). In mask names, P denotes that H role. No H lies between two Q along this sequence.

| Role | Indices |
|---|---|
| D, with chain neighbors Q and another D | 18, 19, 21, 22, 61, 62, 81, 82 |
| U, with chain neighbors Q and ordinary P | 59, 84, 87 |
| J, with chain neighbors Q and plain H in a three-H run | 16, 79, 89 |
| L, with chain neighbors Q and plain H in a longer run | 24, 64 |
| P | 4, 5, 8, 11, 14, 27, 36, 41, 44, 49, 74, 77, 91, 98 |
| Plain H | All remaining H, including H100 |

N comprises D, U, J and L. Each checkerboard color contains 28 H with eight N, seven P and thirteen plain H. Each color contains four Q. The checkerboard color corresponding to even indices can be either color.

### Preliminary elimination

Write X for non-H sites with at least two H neighbors, Y for sites with at least three H neighbors and I for H with four H neighbors. Every Q belongs to X and every site of I must be plain. Write B for H outside I.

Let V be the H outside I and not adjacent to I or X. For an independent subset of V, at most one member is H4 or H5 because those two sites are adjacent. Every remaining member is a boundary plain H or is bonded along the chain to a boundary plain H. In fact an N site would neighbor X, and every P-role H except H4 and H5 has a plain H neighbor along the chain. This neighbor cannot be in I. Distinct P-role H outside H4 and H5 have distinct plain partners, by inspection of the sequence. Also no plain partner assigned to a P-role H in the independent subset can itself lie in that subset because of adjacency. This injects the subset after at most one exception into the 26 − |I| boundary plain sites.

The test uses an independent subset for each color, taking V on that color together with all sites of V having no V neighbor. Each cardinality must be at most 27 − |I|. This test remains valid when excluding a smaller set of sites than those next to X, as long as all possible N sites are excluded. The tighter version below also allows sites of role L, since the additional plain partners H25 and H65 are distinct from each other and from the twelve plain partners of P roles. In the original argument the twelve partners are H9, H10, H15, H26, H37, H40, H45, H48, H73, H78, H90 and H99.

For each layout that survives, put N = H next to X and D = N next to N. Seven distinct Q at 17, 20, 23, 60, 63, 80, 83 touch a D. A degree-two X used as Q must serve both H neighbors. Every H touching at least two such candidates needs at least one of them unused. Each unused candidate can cover at most two such conflicts on the opposite color. The number of conflicts on each color is therefore at most twice the number of opposite-color X in excess of four.

An H with three H neighbors belongs to R and has a unique non-H neighbor. At a non-H site shared by k members of R at least max(0, k − 2) of those members must be plain since at most two H can bond to a P. These groups charge disjoint R. Count one charge per group of at least three and one more per group of four. The charges on each color, plus its interiors, cannot exceed thirteen.

The signed eight-bit counts of the preliminary step cover the needed range. There are 56 H and at most 56 X on either color, since 28 opposite-color H supply at most 112 edges and each X needs at least two. Doubled color excesses fit. Each H of R contributes to at most one charged group. The same bounds allow the role tests to use signed eight-bit counts. In particular each independent subset and each set of charged rigid members lies in H. Subtracting these sizes and the number of interiors from 27 fits a signed byte because they are disjoint in the combined test. During the later domain sweeps, a P mask can be larger. Those counts use signed sixteen-bit integers for at most 320 sites.

### Combining independent sets with rigid groups

The V test and the rigid group test compete for the same boundary plain H. They can be added when their claims use disjoint sites. In the preliminary test take V to be the H outside I and away from I and X. For either color take the independent subset U comprising that color in V together with all isolated V. Every boundary plain charged by U in the argument above is in U or immediately adjacent to U, hence in V or adjacent to V. There are at least |U| − 1 such charges.

Now take the H of degree three outside V and its neighbors. For the preliminary test it suffices to remove the neighbors of V. A group of at least three of these H at a common vacancy cannot contain a member of V since the vacancy itself belongs to X. Each such group of size k still needs at least k − 2 boundary plain H among its own members. The groups are pairwise disjoint because a degree-three H has only one non-H neighbor. Every charged member lies outside the sites used for U. Writing T for the number of these groups of size at least three and F for the number of groups of size four gives

$$
|I| + |U| + T + F \le 27.
$$

For the narrow search the filter checks both choices of U. The separate square generator uses the original independent-set bound without the extra charges. Its equality argument already excludes X sites of degree greater than two. The original per-color test on all rigid groups still applies separately. 

The implementation counts groups using H with at least three H neighbors. An interior H cannot touch a non-H group center, so including interior H in this intermediate mask does not alter a group count. The mask of centers with at least three members is disjoint from I, and the mask of centers with four members is disjoint from U. Each of those sums can therefore be computed with a bitwise union before counting.

For the narrow branch each preliminary batch is processed in slices of at most 8,192 columns. The slice can omit any trailing zero rows beyond row 11. A site beyond the H box has at most one H neighbor, so it cannot be X or a shared vacancy with three or four rigid neighbors. Returned indices include the slice offsets.

### Full-layout domains

#### Height groups

The function `late` partitions the 17-row inputs by the first permitted height h in 11, 13, 17 for which every row from index h onward is empty. These classes are disjoint and exhaustive. The implementation keeps the original indices, passes the first h rows to `_lf_blocks` and converts each returned index to the corresponding original index. Sorting the final list restores the input order. These reductions preserve every occupied H row, including those separated by a blank row. The change affects the necessary tests only. Exact placement still uses all 17 input rows.

For each height h the shifted H masks occupy the first h rows of a cyclic array of h + 3 rows, which is even. Leave the vertical coordinates 0 through h − 1 unchanged. For negative coordinates use the representative of matching parity in {h + 1, h + 2}. For coordinates at least h use the representative of matching parity in {h, h + 1}. This maps row −1 to h + 2 and row h to h. A unit vertical step always maps to a unit step on the cyclic array. Every site of the rectangle and its one-cell fringe has a distinct image within that region, and all projected exterior sites stay outside the rectangle. The first h rows therefore keep the same H, X and I masks as on the unbounded grid. For columns add two to the input column index, leave 2 through 12 unchanged and project lower and higher coordinates by parity into {0, 1} and {13, 14} respectively. All rows use the same column map. Only projected sites farther from the rectangle can create coincidences. Those positions occur in long P stretches, where the test allows repetitions.

The masks for the two checkerboard colors alternate through all h + 3 rows. Cached neighbor masks refer to the versions of their arguments at the time of computation. Multiplying a Boolean value by a fixed unsigned mask selects that mask or zero. The local 8,192-column role batches fit exactly eight times in each 65,536-column outer batch. The final partial batch retains its actual length.

`near` finds sites neighboring any site of a mask. `two` tests for at least two such neighbors. The helper `pair(a,b)` requires distinct neighbors of types a and b by checking adjacency to each and two neighbors in their union. It remains valid if a and b overlap.

Write se and so for the remaining plain quotas on the two colors after interiors, and de and do for those after additionally subtracting the group charges of the preliminary test. If a quota is exhausted, all R groups on its color attain their minimum. At non-H sites serving at least two such R, exactly two of the R must be bonded to a Q. These sites belong to qs. The following equality condition also contributes to qs. A site serving even one saturated R cannot be an ordinary P bonded to a lower-degree H.

#### Consequences of equality

The full-layout domains repeat the combined count with V defined using X and I. Take either independent subset of maximum size among the two tested. Let R′ be the degree-three H outside V and its neighborhood. If the combined bound attains 27, all the boundary plain H are accounted for. They can be used only in V or its neighborhood, or among members of R′ whose common vacancy has at least three R′ neighbors. Every group of R′ attains its own minimum of boundary plain H. Thus a group of size at least two meets a required Q occupied by bonds to two of its own members. One of size two needs both members. Even a group of size one requires its site to bond to the sole member, so that site cannot serve as an ordinary P bonded to an H with at most two H neighbors. These tests supplement the separate saturation criterion for each color.

For the conflict test let c be the number of H touched by at least two degree-two X of one color, and let a be the count of X on that color. If c exceeds 2(a − 5), every one of the a − 4 omissions is needed to resolve at least one conflict. Indeed, the remaining a − 5 possible omissions could account for at most 2(a − 5) conflicts. Every X on that color that is not a degree-two site touching such a conflict is therefore required. This also covers a = 4, when no omission is possible.

If a color has exactly four X, all four are required as Q. These sites, the sites forced by the conflict test and qs together form req. Each required Q of degree two forces both H neighbors to belong to N, giving must. Every ordinary P site lies in free, outside H and req. Each has an ordinary P neighbor, giving prep. For ordinary P bonded to lower-degree H, lo also imposes the saturated group rule.

An N of degree below three must touch X outside qs, giving the refined N mask. D must neighbor another N and U must have degree at most two and touch lo. A = X next to D contains every Q except possibly Q88. G contains H59 and H84, since their adjacent Q in A cannot be in qs due to these H having degree below three. M consists of X with two D neighbors and contains Q20.

An upper bound for the plain domain keeps I, H of colors with positive remaining plain quotas and R in groups of at least three. Remove must, then impose the combined equality restriction just proved. Thus when the combined count is tight, every possible boundary plain is in V or adjacent to V or is a member of a distant group with at least three members. Here V uses the initial X and I masks.

The P mask excludes must and requires an adjacent prep site, with lo required when the H degree is below three. The plain H at 15, 78 and 90 each touch distinct P and N sites, giving mid. Their P neighbors at 14, 77 and 91 belong to PM, and their N neighbors at 16, 79, 89 belong to J. H4 and H5 belong to PP since they are adjacent P-role H. Every other P-role H touches a plain H with a further plain neighbor, giving RU. H24 and H64 satisfy the analogous N restriction, giving L.

### Q bridges and parity

The initial Q candidates require distinct flanking H roles as follows. Q17 and Q80 require D and J, Q23 and Q63 require D and L, Q60 and Q83 require G and D, and Q88 requires U and J. Candidates in the last two classes must avoid qs. The H84–H87 segment runs through two adjacent lo sites connecting a G flanking a Q83 candidate to a U flanking a Q88 candidate. This yields bi and ui, refining Q83 and Q88. H18 and H22 are D adjacent to Q17 or Q23 and hence lie in df. H19 and H21 are distinct D touching df, refining Q20 to uw.

Each QHHQ pair requires the partner Q reachable through two D sites. Apply this condition to the four pairs 17–20, 20–23, 60–63 and 80–83. The operation named triple finds endpoints at the end of these three steps. Repeating with already refined masks keeps every true assignment.

The four odd Q must be distinct on one color, the four even Q distinct on the other. For each phase, count the union for each parity on its required color. Retain phases meeting both bounds. The two masks odd and even include all colors still possible for odd and even sequence indices respectively. Their use may combine the surviving phases. This is conservative. The resulting union qq of Q possibilities must include req and pass the same degree-two conflict bound as X. The D roles need adjacency to a supported Q other than Q88 and to a second such D. J, L and each U must touch a supported Q of their respective types. Every H must be covered by a role and every site of must must have an N role. The plain H coverage mask is the union of mid and plain2. The only plain H lacking an adjacent plain H along the chain are H15, H78 and H90, all in mid. The tests use the two distinct odd U, two odd J, two even L, Q17 and Q80 of opposite parities and two distinct Q23/Q63. The independent-set test repeats with the refined D, J and U excluded and L permitted as proved above.

### Propagation

The H and Q domains come from the role masks above. Ordinary two-P bridges use prep. Longer P stretches use free. Omitting the initial three P sites here relaxes the problem. A sweep intersects each next domain with the neighbors of the previous one. Where the sweep tracks incoming directions, it also forbids a step directly back to the preceding site. The four masks represent possible arrivals from each direction. Retaining any arrival from the other three directions is necessary when excluding a reversal.

The short sweeps in `_lf_probe` cover 4–27, 59–64 and 74–91 in both directions. All these sites are H, Q or ordinary P directly adjacent to H. The projection is injective on their possible true locations. An immediate reversal would therefore violate self-avoidance. It suffices to retain direction masks at internal indices whose two chain neighbors have equal H/P types. Dropping direction information elsewhere retains every valid path.

For each checkerboard phase, H27, H64 and H91 must have candidate locations. The four Q domains of each parity must jointly cover at least four sites of the corresponding color. Every required Q location must also appear in the union on its color. Similarly the eight N indices of each parity require at least eight sites. To test coverage of every H, combine N with the two plain and RU masks from outside the short sweeps, plus the exceptional indices 4, 14, 78 and 90 on even parity and 5, 15, 77 and 91 on odd parity. Both plain and RU still occur on both parities outside the short sweeps, at H37 and H38 for plain and H36 and H41 for RU. Thus this union contains every H of its stated parity. Failure on either color excludes the phase.

Each surviving phase is then propagated separately. The complete forward and reverse sweeps in `_lf_sweep` drop the incoming direction on entering positions 28–36, 50–59 and 92–98. This permits reversals through projected long P gaps. In every triple where a reversal is forbidden, each site is either inside the H rectangle or on its one-site fringe. In particular, P28, P50 and P92 touch H27, H49 and H91 respectively. Thus no projected true assignment can be lost by forbidding these reversals.

The 74 checked indices comprise all H, all Q and the ten P in two-P bridges. Their projections must be distinct. Every H site and every required Q site must be covered. A site covered by just one index forces that index to it. An index forced to two different sites, an empty domain or two singleton domains sharing a site are impossible. Reserve singleton sites by excluding them from the other domains before the next sweep.

The first uniqueness pass applies the individual forced-site and singleton tests only to 4–27, 59–64 and 74–91. The other checked indices, in 36–49, 65–73 and 98–100, are initially represented by the union of the domains of 36, 37, 38, 41, 42 and 43. This list includes both parities of RU, plain and prep. Treating their union as already covered twice can only suppress a forced-site deduction. Singleton sites from the tested indices are removed equally from all untested checked domains. Until the first full sweep, unprobed indices of the same parity and role therefore share identical masks. Reusing these masks is exact. In particular 44 and 98 reuse 36, 49 reuses 41, other unprobed plain H reuse 37 or 38, and long ordinary P reuse 28 or 29. The subsequent sweeps assign new masks individually.

Both rounds of complete forward and reverse sweeps are followed by a uniqueness pass over all 74 checked indices. After the last round no later domain calculation uses the masks, so removing reserved singletons at that point is unnecessary. Retaining any board for which at least one phase remains possible preserves coverage. The final exact placement search tries both phases independently.

## From a surviving H board to an exact S100b walk

This argument covers `check_boards`, the handoff from `late`, and `place` in
`run.py`. It assumes the earlier board generators and necessary tests preserve
every possible improvement. Sequence positions below start at 1.

### Handoff

Each column is a complete H layout of 17 row masks, with bit 0 at the left.
The square branch omits six trailing zero rows on entry to the preliminary test. The narrow branch trims only after slicing, as described above.
`np.take` copies the original 17 rows of every selected column. Concatenation
preserves that order. Pending columns are processed at the batch threshold
and again at exhaustion if any remain.

Within each height group in `late`, each local index from the role test gains its slice offset.
The resulting `positions` and the mask arrays are concatenated in the same
order. The parity test can duplicate an index. Subsequent masks and IDs
undergo the same selections, and `np.unique` retains each board for which
either phase survives. The inner slice offset maps these IDs back through
`positions`. The final search receives the original H masks and independently
tries both phases.

### Necessary conditions in the final search

A Q is a singleton P between H sites. The eight Q are at 17, 20, 23, 60,
63, 80, 83 and 88. A plain H has no chain P neighbor, including H100.
Alternation on the square grid gives each color 28 H, four Q and 13 plain H.
Each H surrounded by H must be plain, so only the remaining quota can be
spent on other plain H. Each Q lies in X, the non-H sites with at least two
H neighbors. When one color has only four X, all four are required. For a
required X of degree two both neighboring H must bond to that Q. No H in
this sequence bonds to two Q.

The role masks follow directly from immediate neighbors in the sequence.

| Sites | Reason for the mask |
| --- | --- |
| H4, H5 | Two adjacent H, each touching an ordinary P |
| H59, H84, H87 | Each touches both Q and another P and needs two free neighbors |
| H84–H87 | The intervening two P are adjacent and each touches one of these H |
| H15, H78, H90 | Plain H between a Q-adjacent H and an H touching ordinary P |
| Remaining plain H | Have a plain neighbor, with two required inside a plain run |
| H18–19, H21–22, H61–62, H81–82 | The central pair of a QHHQ block |

Every other H borders a plain run. An ordinary P next to H has a distinct
ordinary P neighbor, even at the start of the chain. All Q except Q88
participate in QHHQ, and Q20 touches two central-pair H. For Q23 and Q63
the common mask must offer at least two sites of their shared color.

### Remaining H sites in the exact placement search

The following three tests use the specific order in `_PLAN`. At depth k, the first k positions in that order have been assigned. Every H site outside `used` must be occupied by a remaining H index, since the layout has exactly 56 H cells for 56 distinct H positions. Let R denote this residual cell set.

At each indicated depth every unplaced H still needs at least one H chain neighbor. That neighbor is either in R or belongs to an already assigned H index with an unassigned H next to it in the sequence. Call the latter indices anchors. The table follows by inspecting the order and the sequence. Ranges in the middle column list all unassigned H indices within those ranges, omitting P.

| Depth | Unassigned H in the listed ranges | Anchors |
|---|---|---|
| 24 | 4–27, 36–49, 65–73, 98–100 | 64, 74 |
| 33 | 4–15, 25–27, 36–49, 65–73, 98–100 | 16, 24, 64, 74 |
| 48 | 36–49, 65–73, 98–100 | 64, 74 |

Thus every cell in R must touch a cell in R or an anchor. At depth 24, Q20 also needs an unused candidate site of the even-index color.

At depth 33, no unassigned H flanks Q. Every remaining H must be in the `regular` or `plain` domain. A remaining H outside `regular` needs two distinct H chain neighbors, with the sole exception of the terminal H100. Consequently among the sites outside `regular` with fewer than two neighbors in R plus anchors there may be at most one, and it must have even-index color.

At depth 48 the remaining nonplain H are 36, 41, 44, 49 and 98. Each is next to a plain H with a plain neighbor and therefore in `side`. Every unassigned plain H is in `double` as it has a plain H chain neighbor. The same two-neighbor argument now applies outside `side`. All these rejections use necessary conditions and preserve any valid completion.

### Exhaustion and verification

The 74 positions in `_PLAN` are 4–27, 36–49, 59–91 and 98–100. The search
tries every unused candidate in each mask. It checks adjacency to placed
chain neighbors. The additional distance test for a separation of r steps
allows every site at Manhattan distance at most r of the correct parity.
The radius-one test also enforces the second neighbor when both are placed.

`_finish` recursively places all remaining P at 1–3, 28–35, 50–58 and
92–97, backtracking across gaps. The longest internal gap has ten steps
between endpoints, so every internal P is within five steps of an H. The
free prefix extends at most three steps. Six cells of padding on each side
therefore suffice. The 23-by-29 grid has odd stride, so bit parity gives
checkerboard color. The adjacency table forbids crossing a row boundary.

A completed branch is rechecked for 100 distinct positions, 99 unit steps
and equality to the prescribed H board. Any such branch aborts the claimed
exclusion. A negative result requires exhaustive failure of both phases.
