# S100a in a tight 8 × 11 box

**Partial result toward proving that 48 contacts is optimal for S100a.** Assume the smallest axis-aligned rectangle containing all H sites has dimensions 8 × 11, up to rotation. Then the walk has **at most 48 contacts**. This result leaves other rectangles open and gives no new global interval. It does not assert that a 48-contact walk exists in this box.

Two new searches complete the case split in the [coverage table](#coverage-of-the-rectangle). They exclude 49 contacts for hole-free K at half-perimeter 21 with one Q–Q edge and at half-perimeter 22. In 1,615,069,355 H/Q placements only five assignments of the 64 marked labels survived. In every one, at least one segment between two fixed labels requires more steps than the sequence allows.

The [Python certificate](#python-certificate) and mathematical arguments for the two new cases are included below. The full rectangle bound also uses the older searches linked in the table. The [downloadable package](https://github.com/knewberg/left-to-solve-biology/raw/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11.zip) includes the earlier proofs, programs, timing records, search transcripts and supplementary audits. Its SHA-256 is `0617aed4b37f4415c162f4778a6896b9d9bcc905fb5f2cc44e76c942ba20200a`.

The 100-site walk is self-avoiding on the square lattice. A contact is a pair of H labels adjacent on the lattice but nonconsecutive along the chain. Let C be their number, so energy is −C. Use zero-based indices. A P flanked by H in the chain is called Q, and K is the set of H and Q sites. The half-perimeter p(S) is half the number of exposed unit sides of S. A hole in S means a finite component of the lattice complement under unit steps, independent of the chain's use of the sites.

## Replaying the two searches

Use 64-bit Linux, Python 3.12 and NumPy 2.2.6 with assertions enabled. The [standalone file](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/proof.py) and the final code block are identical. To extract the program from a checkout of this PR and run it in a fresh directory, use the following commands from the repository root.

```sh
set -eu
note=notes/hp-2d-square-benchmark-100mers/knewberg-6.md
work=$(mktemp -d)
awk '/^```python$/ {copy=1; next} /^```$/ && copy {exit} copy' "$note" > "$work/proof.py"
cd "$work"
echo "9c1bb8b7fe41c2874e198e5e404e0e79ea7764bae44061ea30945b339c270cec  proof.py" | sha256sum -c -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
timeout 600 python3 -I -u proof.py
timeout 600 python3 -I -u proof.py 22
```

The first command that runs Python checks half-perimeter 21. The second checks 22. The program reconstructs the boards from the sequence. The default argument and an explicit argument of `21` select the same case.

Each command must exit with status zero and end in a PASS naming its own case. They require no saved layouts, logs or network. A timeout leaves that case unverified. The single-file computations and the mathematical reductions below together give the two exclusions.

| Hole-free K in 8 × 11 | Retained K boards | H/Q placements | Initial recursive entries | Complete marked assignments | Wall time |
|---|---:|---:|---:|---:|---:|
| [21, one Q–Q edge](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/proof21.out) | 150,634,605 | 1,272,004,489 | 3,262,490 | 4 | 7:36.59 |
| [22, all Q of degree two](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/proof22.out) | 1,013,274,142 | 343,064,866 | 524,700 | 1 | 7:22.22 |

The [timing records](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/timings.tsv) refer to distinct invocations of the same file in an offline sandbox with one logical CPU per invocation, a 2 GiB address-space limit, Python 3.12.16 and NumPy 2.2.6. Some jobs ran concurrently. Both invocations finished within ten minutes individually. Their elapsed times sum to **14 min 58.81 s**. This does not meet a ten-minute limit for the two cases together. The totals exclude the earlier packages. They also exclude the preliminary run of the one-edge case used for comparison. The SHA-256 of the final verifier is `9c1bb8b7fe41c2874e198e5e404e0e79ea7764bae44061ea30945b339c270cec`.

## Coverage of the rectangle

For C ≥ 49 the [connectivity argument](#connectivity-and-an-upper-bound-without-a-search) proves that K is connected. It has the same tight box as H because each Q must have two neighbours in H. Thus K occupies all eight columns and eleven rows. The run count below gives 19 ≤ p(K) ≤ p(H) ≤ 22. The disjoint cases in the table exhaust this interval.

| Case | Where the upper bound is proved |
|---|---|
| Any C ≥ 50 | [Earlier direct H and hole searches](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/prior/S100a-side19-partial.zip) |
| C = 49, p(K) = 19, H has a hole | [Earlier H-hole searches](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/prior/S100a-side19-partial.zip) |
| C = 49, p(K) = 19, H has no hole | [Earlier half-perimeter 19 proof](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/prior/S100a-p19-hole-free.zip) |
| C = 49, p(K) = 20 | [Earlier half-perimeter 20 proof](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/prior/S100a-p20.zip) |
| C = 49, p(K) = 21 or 22, K has a hole | [K-hole proof in the same package](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/prior/S100a-p20.zip) |
| C = 49, p(K) = 21, K has no hole, no Q–Q edge | [Additional 8 × 11 search in that package](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/prior/S100a-p20.zip) |
| C = 49, p(K) = 21, K has no hole, one Q–Q edge | [Default run](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/proof21.out) |
| C = 49, p(K) = 22, K has no hole | [Second run](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/proof22.out) |

The three earlier archives are also in the `prior/` directory of the full package. Unpack each in its own directory for its proof and replay instructions. Their searches were timed in earlier work. The current audit checks their checksums. Replaying the earlier searches is additional work beyond the two new runs. Neither new search uses those files as input.

A checked witness gives 48 contacts somewhere on the lattice. The general argument gives C ≤ 50 across all boxes. In 9 × 10, the remaining C = 49 cases have K without holes at p(K) = 21 (one isolated degree-three Q or one adjacent pair) or p(K) = 22 (all Q of degree two). There are also other box sizes outside this claim.

## Instance and lower bound

The 100 letters in the problem statement are

    PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH

The following 99 unit moves reproduce the 48-contact walk from #472. The function `controls` checks that the walk visits 100 distinct sites and recounts the contacts directly.

    UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLDDLDRRDDRRURRUURDDDRURULURRURULLDLU

## Counting the marked sites

Use zero-based indices. There are 55 H with 28 even and 27 odd indices and 39 consecutive HH bonds. The nine Q indices are 7, 18, 24, 37, 43, 54, 57, 86 and 97. Their 18 H neighbours along the chain are distinct. All other P are called ordinary. Put K = H ∪ Q. Each Q has two H neighbours, so cannot be outside the H box. K and H therefore have the same box.

For a finite set S define p(S) to be half its number of exposed unit sides. If e adjacent pairs lie in S, then p(S) = 2|S| − e. It is also the sum of the row and column run counts. In the search for a counterexample with C ≥ 49 nonbonded contacts we have

    p(H) = 71 − C ≤ 22
    p(H) − p(K) = sum over Q of (H degree − 2) + number of Q–Q edges ≥ 0.

## The chain roles

Use U for H with no P chain neighbour, R for H next to an ordinary P only, N for H next to Q, and X for the subset of N also next to an ordinary P. Call the two N sites of a Q its arms. The word gives 13 even and 14 odd U, five R of each colour, ten even and eight odd N, and two even and one odd X. Within each H or Q block the roles are as follows.

    6–9     X Q N R
    15–26   R U N Q N U U U N Q N R
    31–32   R R
    35–64   R N Q N U U U N Q N U U U U U U U U N Q N N Q N U U U U U R
    76–82   R U U U U U R
    85–89   X Q N U R
    96–99   X Q N U

## Perimeter budget and connectivity

Assume a counterexample in one of the two cases. At p(K) = 21 the one Q–Q edge uses at least one unit of the available perimeter difference, and at 22 no unit is available. In either case p(H) = 22 and C = 49. Every Q has exactly two H neighbours and both must be its chain arms. Thus at 21 there are two adjacent Q of degree three in K with seven degree-two Q. At 22 all nine Q have degree two. No Q has degree four.

Call a site a centre if all nine sites in its 3 × 3 square belong to K. A neighbour of a centre has at least three K neighbours. Thus a degree-two Q cannot be adjacent to a centre. A degree-three Q can touch at most one centre, opposite its missing neighbour. Since a centre cannot itself be Q or touch an ordinary P, it is U or an arm of a degree-three Q. This gives at most 29 centres at 21 and 27 centres at 22.

For these new cases the connectivity deduction also has a short proof. Each component of K contains at least one entire marked block of length at least two. Since K has no holes, each component has no holes of its own. Otherwise a finite region enclosed by that component contains a vacant site next to its boundary, which cannot be occupied by another component of K. That site could not reach infinity outside K. By the [centre bound](#how-many-square-centres-can-k-have) each component A supplies at least |A| − 2p(A) + 4 centres. Two or more components would supply at least 64 − 2p(K) + 8 centres, exceeding the upper limit by at least one. Thus K is connected. H need not be connected.

The [square and component identity](#full-squares-and-h-components-at-21-and-22) also gives H at most two components in these cases. If there are two, at least 26 of the 27 U sites have four H neighbours. This deduction is supplementary. The verifier does not rely on it to discard any placements.

## Building the search

Adding row y below x costs the horizontal runs of y plus the bits of y absent from x. Starting from an empty row gives exactly the total row and column run count. The suffix table minimizes remaining cost at a given area by dynamic programming. Entries with impossible area are discarded and the final row is nonempty. Using relaxed intermediate rows in this bound can only admit extra work.

The function `dense_graph` enumerates 64 marked sites with exactly 32 of each colour. Every row is nonempty by connectivity and tightness. It retains the preceding row, remaining area, remaining half-perimeter and remaining population of the locally first colour. These fields use nine, seven, five and six bits respectively. The same horizontal and vertical run count applies. This time the budget must end at exactly zero. No assumptions about H holes, Q positions or chain phase enter this enumeration.

Read the first three rows with x = 0 as the low bit and the top row most significant. Retain a minimum such score among all rectangle symmetries, keeping ties.

Merge equal states, trim dead transitions backwards, and count paths by addition. Split after floor(h/2) rows. For each joining state sort the suffixes by the state index times 2²⁷ minus the score from the bottom, taking the smaller bottom score when there are two orientations. Scores use at most 27 bits. A right insertion lookup includes exactly the suffixes whose bottom score is at least the top score. Combine the two masks by OR. The first and last rows are nonempty. Full width is checked after this join. For K both colours have the same size. Use the two reflections and their product even for the rectangle, then test both choices of phase on each retained geometry. All comparisons use a single joined layout. Neighbour and vacancy masks are never combined across alternative partners.

In the transfer the colour being counted locally is that of the first site of the next row. The positions of even x in the new row consume that colour. Since moving to the next row reverses the local colour, after the move its remaining count is the remaining area minus the old remaining count plus the number of occupied even x in the row just added. Remaining capacities are the two halves of the remaining rectangle, rounded up for the local colour and down for its opposite. These are exact capacities before specifying any more of K.

The 8 × 11 rectangle uses the identity, two reflections and their product. A rotation into this orientation is sufficient if the original rectangle was 11 × 8. The [geometry proof at 21](#counting-connected-k-without-holes-at-half-perimeter-21) and [its extension at 22](#board-count-at-22) justify counting occupied unit squares and detecting enclosed vacancies to select exactly the connected hole-free boards. They include independent row recurrences that check coverage before reflection.

| p(K) | Raw row paths | Extreme columns and symmetry | Connected, no hole, before symmetry | Connected, no hole, retained |
|---:|---:|---:|---:|---:|
| 21 | 801,857,567 | 186,108,272 | 599,148,428 | 150,634,605 |
| 22 | 6,818,159,694 | 1,624,918,725 | 4,034,107,688 | 1,013,274,142 |

## Choosing Q for the one-edge case

The routine `select` groups candidates by the number of bits available. Within each group it enumerates every subset of the required size by combinations of bit positions. It may instead choose the complementary positions and remove their bits. Use checkerboard colour (x+y) modulo two. The global variable M in the code stores the 64 marked labels. The local M in the placement function stores the degree-three sites.

A score of 49 gives p(H) = 22 and p(K) = 21 in this case. Each Q has two distinct H chain neighbours, called its arms. All 18 arms are distinct. The difference of half-perimeters equals the number of Q–Q edges plus the sum of H degrees of Q minus two each. Hence with one edge each Q has exactly two H neighbours in K and must use both as its arms. The two adjacent Q have degree three in K, all seven others degree two. Write L, M and I for positions of K-degree two, three and four. Each I must be an H with no ordinary P chain neighbour, thus an arm or a U. There are 13 even and 14 odd U. A centre of a full 3 × 3 square has no neighbouring L and at most one such centre can be adjacent to each M because that M has one absent neighbour. Thus there are at most 14 even and 15 odd centres.

Take geometric colour c as the colour of even chain indices and d = 1 − c as the other colour. Both choices occur. Of four even Q and five odd Q, one of each must occupy M. Require a neighbouring M of opposite colour for each M candidate. Any eligible pair survives if this test is applied to the two colours successively.

Select four L in d. Their eight distinct pins in c form f. No L in c can be selected from f. A high Q in d, denoted y, must avoid the neighbours of f, as a hit on f would require sharing an arm or placing Q on a pinned H. Select three other L in c, avoiding f. Their six distinct pins in d form b. A high Q in c, denoted x, must avoid all neighbours of b. Require x and y adjacent. This already implies that x avoids f and y avoids b. The high Q can each use their two nonpartner K neighbours as arms. The chosen low Q cannot be adjacent to each other or to any high Q, and each high Q has avoided the low pins among its own neighbours. The arms of the two high Q differ in colour.

The speedup comes from testing the U quotas before expanding pairs. Let n be the number of I in c outside f. At least n − 13 of these must be arms of y. Since y avoids neighbours of f, every I in c adjacent to y lies outside f. The partner x of y has degree three, so cannot use any such I. Thus the number covered is exactly the number of I adjacent to y on the *original* K. Precompute the M masks for requiring at least two, one or zero adjacent I in that order. Reject n > 15 and otherwise read block min(15 − n, 2). In d the same rule applies to I outside b, the partner x, the bound 16 and the threshold 14. Signed array indices avoid any subtraction underflow. Any temporary lookup for rejected n above the bound uses block zero. The remaining expansion enumerates x, then each adjacent y, then emits the two H and two Q masks in chain parity order.

The five entries of the placement counter at 21 count the surviving choices after the first low colour, after both low colours, after choosing x, after choosing y and at emission. The last two counts agree because the U restrictions have already been applied.

## Choosing Q at 22

Every Q has degree two. The routine `all_low` tries each colour c for the even labels. Write d for its opposite. All centres of full 3 × 3 squares must be U, giving limits of 13 in c and 14 in d. Choose five degree-two sites in d, requiring exactly ten distinct neighbours in c. Each of these neighbours is forced to be an arm. Every other interior site in c must be U, so there are at most 13 such sites. Choose four degree-two sites in c outside those ten pins. This prevents any adjacency between chosen Q. Require eight distinct pins in d and at most 14 remaining interior sites there. Emit the two H masks and two Q masks, with all arms fixed as sets.

The five counter entries at 22 count boards with a proposed phase, first low selections after the pin tests, second low selections before the pin tests, an unused slot, and emitted placements. In either computation, a placement is counted for every occurrence, including ties in the reflection test.

## Chain verification

The per-phase `enqueue` threshold is 1,000,000 placements. The routine `flush` tests them in slices of at most 49,152. The solver collects survivors with a threshold of 3,072 before the first sweeps and drains the remaining buffers before switching phase. Equality checks compare the numbers emitted, received and sent to the recursive solver.

In both new cases, each Q has exactly two H neighbours. Both must be its chain arms. There are 18 distinct arms, so every H adjacent to Q has an arm label. In each parity the H sites excluding arms therefore form the disjoint union of the U and R sites. Write R for the five H per parity next to ordinary P but not Q. Each R must have a neighbour outside K. If just five exposed non-arm H sites occur on a parity, all five must be R and the remaining non-arm H sites must be U.

The first filter uses the index triples 15–16–17 and 89–88–87. Both have roles R–U–arm, and the following Q labels 18 and 86 are distinct. At least two even U positions must touch both an odd R and an odd arm. Their neighbours must include two odd R sites and odd arms supported by two even Q sites. Q86 needs another arm, H85, that is itself exposed. The early filter allows duplicates in separate roles whenever it would take further work to distinguish them. Later domain intersections and the complete chain search still apply.

For H32–H35 and H82–H85, an internal three-step path can use two ordinary adjacency expansions intersected with vacancies followed by an expansion into occupied H sites. The two intermediate sites have opposite checkerboard colours, so they are distinct. Neither can equal either endpoint by occupancy. The endpoints have opposite colours too. Thus any resulting path is non-reversing. The outside alternative is still checked separately.

### Chain checks

The following tests apply to each candidate, retaining supersets of possible label positions. A domain is the set of possible sites for a label. A filter using several labels requires at least that many distinct sites in their union.

* U16 and U88 each lie between an odd R and an odd N. They require two distinct U, two R and two Q reached across the N. One Q must touch a possible X85. The end of a run of at least three U has a U neighbour with at least two U neighbours. Four even N (38,42,44,58), three odd N (19,23,53) and three even R (64,76,82) must touch such ends. Five even N touch U.
* Form the possible sites for each Q from its two chain roles. For example Q43 requires two arms adjacent to long U runs. Q54 and Q57 need the link N55–N56. An arm also in the other arm's domain requires a neighbouring Q with two options for that other arm, as in `opposite`. The three-U links N19–N23 and N38–N42 forbid an immediate reversal between the two internal U-to-U steps. A forced Q site is unavailable to any other Q. All mandatory Q sites must be covered by the labels.
* The two ordinary P between H32 and H35 or H82 and H85 require three non-reversing steps. Try internal steps through free cells. If an intermediate P is outside, both must be outside since an outside cell has at most one inside neighbour. The endpoints are then adjacent on the boundary.
  In the outside case for H32–H35, H32 must have two distinct R neighbours, H31 and H35. The internal case needs no such extra test.
* For the five, four and six ordinary P following H9, H26 and H89, `pp` allows excursions on a second copy of the box boundary. A real excursion projects by clamping both coordinates to the box, giving a boundary walk with possible stationary steps. Exit and return each cost one step. The remaining stationary steps occur an even number of times by parity. Replace each pair with a two-step backtrack on the boundary. Thus the relaxed walk retains every true endpoint.

### H26 and H31

The routine `fast` performs an additional test before its usual sweeps. A true walk joining H26 to H31 has five steps. Its endpoints are inside the box, and their Manhattan distance is an odd integer at most five. There is a shortest path inside the box, even if the actual chain goes outside. For a shorter path one can add two-step backtracks to reach length five, allowing reuse of sites and ignoring all intervening occupancy. Expand the first endpoint domain inside the box by exactly five steps under this relaxation, then intersect the second domain with the reachable positions. Repeat in the other direction. The true endpoint positions always survive. This catches coordinate collisions that a periodic representation of outside P sites can miss.

### Checking the marked assignments

Store (x,y) at bit floor((x + Sy)/2) in a word for its checkerboard colour, using odd stride S = 13 for heights up to nine and 11 otherwise. In 8 × 11 the largest index is 11·10 + 7 = 117. All box indices are below 128 before division. Indices inside the box are injective within each colour. Physical steps between marked labels use shifts with spare columns between rows. For ordinary P project the entire plane modulo 128. A P at sequence distance r from the nearest marked site lies in the box enlarged by r. Restore all possible outside aliases in this enlargement, even when a bit also represents an occupied site. Shifts across P rotate modulo 64 in the appropriate colour word. In the relaxation positions before index five are omitted. They can only add constraints.

The word has 32 marked labels of each parity. `initial` demands that every Q site be covered by the domains of the labels of its colour. Some of these tests are deliberately repeated after narrowing.

The variable `r82` at first covers all three even R adjacent to long U runs. Its union with the R26 and R32 domains therefore needs at least five sites. Only later is it narrowed specifically for H82.

The initial forward and backward passes require chain support. Later sweeps distinguish four arrival directions and forbid immediate reversal. Within each colour the union of all marked domains must have size 32. A singleton reserves its site. A site supported by only one label forces that label, and two such sites for one label are impossible. After three rounds branch on all bits of a smallest nonsingleton marked domain. Repeat two rounds on descendants. The branch flag distinguishes initial states from descendants. Each branch fixes a new label and the queue is drained before another phase begins. Empty domains cannot extend. If a complete assignment is encountered, `exact_finish` checks distinctness and attempts to fill the missing chain segments by unit steps without reuse, including the prefix. For every internal gap, the routine first rejects impossible Manhattan distances. It then fixes each missing site by trying all four steps, forbidding any reuse, and pruning when even the Manhattan distance to the next fixed site is too great. The prefix is filled in reverse. Each gap begins at a fixed site, so sorting by length does not lose any completion. A full self-avoiding walk would cause immediate failure.

### Arithmetic and coverage

A row has at most 256 choices. Every transition layer is checked before 32-bit indexing. The partial path expansions are batched, with total expansion checked against 2³¹. Trimming removes only states with no suffix. Prefix and suffix expansion counts from active states therefore cannot exceed the number of full paths. Suffix counts have at most six rows to consider at the join. Path additions use signed 64-bit integers with a check before summing up to 256 terms. The temporary row-transition table counts at most 256 × 65 × 23 × 256 entries, which fits in a signed 32-bit integer. The largest root has 6,818,159,694 paths, and the 27-bit scores combined with 32-bit join indices fit in signed 64 bits. Mask steps use unsigned 64-bit shifts. Set enumeration and perimeter counts use exact integers. The 48-contact control uses integer coordinates exactly representable by complex numbers at these magnitudes. No floating-point estimate is used for pruning.

## Complete assignments

The verifier prints each complete marked assignment before attempting to place the remaining P sites. Each byte encodes x + 16y, in increasing marked index order. The printed phase is the geometric colour of the even chain labels.

At 21, four complete assignments arise. In two, H9 and H15 are 12 or 10 lattice steps apart, exceeding the six available bonds. In the other two, H64 and H76 are ten steps apart by direct distance. With all other marked sites blocked, their shortest route is 20 steps, exceeding the twelve bonds. At 22 the only complete assignment needs at least eight steps from H9 to H15 and sixteen from H64 to H76, exceeding the respective limits of six and twelve.

The [obstruction table](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/obstructions.tsv) records the distances. The [independent check](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/residual.py) reconstructs all contacts, coordinates, Q degrees, marked bonds and the two connectivity tests. It also enumerates self-avoiding paths for each gap when the direct distance test passes. Represent a gap by the set of occupied ordinary P sites. Gaps with disjoint sets can coexist. The free prefix is tested backwards from H6. None of the recorded assignments has a completion.

For a separate shortest-path check it suffices to enlarge the box by one step in each direction. Clamp any farther excursion to the enlarged rectangle. No exterior site projects onto a mark. Remove stationary steps and loops. This gives a path of no greater length, so the shortest distance in this finite region is also the distance on the whole lattice.

## Reproducibility

With the same Python environment, run `bash audit.sh` in the `S100a-8x11` directory of the downloaded package to check hashes, prior archives, row counts, placements, control walks, component identities and recorded assignments. These tests supplement the complete enumeration. Run the two commands at the top to reproduce the new exclusions directly.

* [Coordinate checks and positive controls](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/audit.md) compare the geometry and placements with independent integer-coordinate calculations. They also exercise the complete search on 24 known walks, counting reflections.
* [Choosing the M–M edge first](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/highfirst.py) compares the full phase-specific placement multisets against the low-first verifier on every 127th board, starting at zero before hole filtering. The two orders agree on all 10,078,236 placements from 1,186,076 retained boards. See the [test output](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/highfirst.out).
* [Component checks](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/corners.py) test the separate counting argument on 8,570,581 placements from 1,011,016 sampled boards at 21. See the [component totals](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/corners.out).
* The [timing check](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/records.py) verifies the script digest, exit status, timing, peak resident set and the search counters. The SHA-256 manifest covers the code, proof, prior packages and transcripts. The primary verifier operates without them.

Prepared with Codex, GPT-6. This extends the earlier work of knewberg on the [LeftToSolve square-lattice benchmark](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers), including [the singleton-Q result, #1520](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1520). The 48-contact walk is from [mrcoven94, #472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472). No conclusion relies on the mask aggregation across different partners questioned in the review of #1476. The checks here are local. Independent review is welcome, particularly for the row joins and the chain filters. The timing logs in the public copy replace machine-specific paths with generic paths. The measurements, search transcripts and Python files are unchanged.

## Connectivity and an upper bound without a search

For S100a, **C ≤ 50**, and **C ≥ 49 implies K is connected**. This holds in every rectangle, including cases where H or K has holes. It combines the earlier connectivity and 50-contact arguments by adjusting the half-perimeter for the number of components.

The definitions in the [case split](#coverage-of-the-rectangle) apply. The chain has 64 marked labels, 27 U labels with no P chain neighbour and 18 distinct Q arms. The lengths of the seven maximal marked blocks are 4, 12, 2, 30, 7, 5 and 4. All ordinary P runs have length at least two.

### Reduction to one inequality

Suppose either C ≥ 51 or C ≥ 49 with disconnected K. Write p = p(K), k for the number of components and δ = p(H) − p. Then p ≤ 22. A set of n sites has half-perimeter at least g(n) = ⌈2√n⌉ by its occupied rows and columns. Every component contains one or more whole blocks. For k ≥ 3, group the components into the smallest two and the rest. These groups have sizes at least 2, 4 and 4. Concavity of the square root makes the sum of the real bounds smallest at a permutation of 2, 4, 58 or 4, 4, 56. Even the first sum exceeds 22. Thus k is one or two.

For k = 2 the sum is at least g(2) + g(62) = 19. For smaller-side sizes 3 through 32 the unrounded sum exceeds 19 by monotonicity. For k = 1 we have p ≥ 16. Put

    b = p − 2(k − 1).

Then 16 ≤ b ≤ 20 and δ ≤ 20 − b by the supposed contact counts. Also b ≥ 17 for k = 2. This adjustment lets us use the same argument in both cases.

### How many square centres can K have?

A centre is a marked site with all eight other sites of its 3 × 3 square marked. For a connected set A with no holes and at least two sites, the number of centres satisfies

    |J(A)| ≥ |A| − 2p(A) + 4.

Draw a unit square about each site. Two diagonally opposite occupied quadrants alone at a vertex are impossible. A simple path of A joining the diagonal pair, closed through the shared vertex, would separate the two vacant quadrants, enclosing a hole. The boundary is therefore a simple rectilinear polygon, with four more convex corners than concave corners. A boundary site with j exposed sides supplies j−1 convex corners except for a site with two opposite neighbours, which supplies zero. Let T count the exceptions and V the concave corners. Summing gives |A| − 2p(A) + 4 + T + V interior sites. Each interior site that is not a centre has a missing diagonal. The corresponding 2 × 2 square supplies a concave corner, and that corner uniquely identifies the opposite occupied site. At most V interior sites are lost.

Write m, i for the number of degree-three and degree-four Q in K and f for the number of Q–Q edges. Since every Q has two H arms,

    m + 2i − f = δ,     s = m + 2i − 2f ≥ 0,     m + 2i ≤ 2δ.

For δ ≤ 3 we have i ≤ 2. The only other option, three degree-four Q with no degree-three Q and three Q–Q edges, requires a triangle. A centre must be U, Q or an arm since it has no ordinary P neighbour. No degree-two Q can touch a centre. A degree-three Q can touch only one, in the direction opposite the missing neighbour. Degree-four Q can supply two centre arms each.

A Q that is itself a centre has degree four. If it touches fewer than two Q, it uses at least one unit of the unused neighbour capacity s. Otherwise at least one of its two Q neighbours has degree three since i ≤ 2. This neighbour loses its only possible centre arm because the adjacent centre is Q. No degree-three Q can be used twice. Hence whenever i ≤ 2,

    |J(K)| ≤ 27 + m + 2i + s = 27 + 2δ.

If each component is hole-free, even if there is a hole formed jointly, sum the lower bounds over components. A full square lies in a single component. For b ≥ 17 this gives

    68 − 2b ≤ |J(K)| ≤ 27 + 2δ ≤ 67 − 2b,

a contradiction. The case b = 16 forces k = 1, p = 16 and a full 8 × 8 square.

### The square at p = 16

Here K is a full 8 × 8 square with 36 centres. If i ≤ 2, the charging proof still gives |J(K)| ≤ 27 + 2δ ≤ 35, because δ ≤ 3 was used there only to establish i ≤ 2.

Otherwise i ≥ 3. There are only four degree-two positions, so m + i ≥ 5. Also m + 2i ≤ 2δ ≤ 8. Hence i = 3, m = 2 and δ = 4. All four corners are Q and every Q has exactly two H neighbours. The five high Q have Q-neighbour counts 1, 2, 2, 2, 1. They form a single path, since a cycle would need at least four degree-four sites. Its two degree-three endpoints are on the square boundary. Neither can be adjacent to a corner Q. Neither can lie two steps from a corner, as the intervening H would be a required arm of both Q. Thus an endpoint occupies one of the two middle sites of a side. On the same side the endpoints would be adjacent, contradicting the path. On different sides their distance is at least six, exceeding the four available steps.

### Holes within components

Fill the finite complement components of each individual component. Filling saves the sum of the half-perimeters of the holes. For k = 1 the filled set has at least 65 sites and half-perimeter at least 17. For k = 2 the sum of the filled half-perimeters is at least 19 by the original sizes. Thus the combined saving is at most three. The only possible hole within a component is a singleton or a pair of adjacent sites, by the row and column bound. Such a hole cannot contain a site of another component since every site in it touches the enclosing component. No other component has a hole.

Let A be the union after filling. For a hole with r sites, the saving is r+1. Summing the lower bounds over the filled components gives

    |J(A)| ≥ 68 − 2b + r + 2(r+1).

The possible cases are a singleton with b = 19 or 20 and a domino with b = 20. A hole formed jointly by separate components need never be filled.
A centre of A can be a filled site, a Q, a Q arm, a U, or an H with an ordinary P chain neighbour in the hole. For any Q of degree two in A neither it nor its arms are centres. A Q of degree three in A supplies at most one centre arm, by the same missing-neighbour argument as before. A Q of degree four in A can contribute at most three centres counting itself and its two arms.

**Singleton at b = 20.** All Q have degree two in K. Every ordinary P has another ordinary P as a chain neighbour, so the single hole site must be unused. Only its four neighbours can increase in degree, each by one. Thus |J(A)| ≤ 27 + 1 + 4 = 32. The lower bound is 65 − 36 + 4 = 33.

**Singleton at b = 19.** Here δ ≤ 1, so there are at most two degree-three Q in K and no degree-four Q. Indeed m + 2i ≤ 2, and one degree-four Q alone cannot have a Q neighbour to lower the cost. The same filled site is unused. If no original degree-three Q touches it, at most six Q can contribute one centre arm each. Otherwise at most three low Q become degree-three sites in A. At most one original degree-three Q touches the filled site, since two such Q must be adjacent to one another and the lattice has no triangle. The upgraded Q and its two arms can contribute three centres. If it is a centre, any other original degree-three Q cannot supply a centre arm, because its sole possible adjacent centre is already the upgraded Q. If it is not a centre, these two Q together contribute at most three centres through their arms. Thus |J(A)| ≤ 27 + 1 + 3 + 3 = 34. The lower bound is 65 − 34 + 4 = 35.

**Domino at b = 20.** All Q have degree two in K. No site touches both members of a domino, so each affected Q can gain just one neighbour in A. The six edges around the domino account both for these Q and for any H with an ordinary P chain neighbour in the domino. They contribute at most six centres in all. Thus |J(A)| ≤ 27 + 2 + 6 = 35. The lower bound is 66 − 34 + 4 = 36.

This exhausts both hypotheses. Thus every C ≥ 49 fold has connected K, and every fold has at most 50 contacts. The argument requires only the sequence counts and no search over placements.

## Counting connected K without holes at half-perimeter 21

The box is 8 × 11, with 64 K sites, 32 of each checkerboard colour. A hole means a finite component of the complement joined by horizontal and vertical unit steps. The test below concerns K. It does not require H to be connected or to have a particular complement.

### Two local tests

Let F count the fully occupied 2 × 2 squares in K. Call a vacant site surrounded if all four of its unit neighbours are in K. For this box and half-perimeter, K is connected without holes **if and only if F = 44 and no vacant site is surrounded**.

Draw the planar graph with the occupied sites as vertices and all occupied unit adjacencies as edges. There are 64 vertices and 2·64 − 21 = 107 edges. If connected it has 107 − 64 + 1 = 44 bounded faces by Euler's formula. Each filled square contributes a distinct unit face. Any nonunit bounded face encloses a vacant site. Indeed, the face is a union of elementary square interiors and the intervening parts of the grid. If it contains more than one such square, one separating grid edge is absent. At least one endpoint of that edge must be vacant. A walk on vacant sites cannot cross the occupied graph, so this vacancy lies in a hole. Hence connected K without holes passes both tests.

Conversely, suppose K passes both tests. If there are k > 1 connected components, summing their individual bounded-face counts gives 107 − 64 + k > 44. All filled squares are internal to one component. Thus some individual component has a nonunit bounded face and a hole in its own complement. A singleton hole there would have four neighbours in the component, hence could not be occupied by a different component. This would be a surrounded vacancy in K.

If such a hole has at least two sites, filling it decreases the component's half-perimeter by at least three. The sum of component half-perimeters would drop to at most 18 at a total size of at least 66. Count the filled component and all others separately, even if they overlap after filling. Each n-site set has half-perimeter at least twice the square root of n by the occupied row and column counts. The sum for two or more positive sizes totalling at least 66 is at least 2 + 2√65 > 18, by merging all but one size and minimizing at an endpoint. Both possibilities are impossible. Thus K is connected. Now filling its holes would leave a connected set still spanning 19 rows and columns in total, saving at most two. Any hole must be a singleton, already excluded.

For the compressed masks a and b of even and odd geometric colour, raw index x + 11y is stored at bit floor((x + 11y)/2). With the upper-left site at bit i in a, the right, lower and diagonal sites are at i, i+5 in b and i+6 in a. Starting in b gives i+1, i+6 in a and i+6 in b. Intersecting those four bits and counting them over both colours gives F. To detect a surrounded vacancy, intersect the four shifted neighbours of either colour and remove occupied sites of that colour. Three unused columns separate rows, so these shifts cannot create a square or surrounded vacancy across the row boundary.

### Independent transfer

The [audit](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/geometry.py) counts all connected boards without holes from whole rows. If r is the number of row runs in excess of eleven, the excess for columns is 2 − r. Thus r is 0, 1 or 2. The recursion starts with both excess counts available, both colour quotas of 32 and no previous row.

* Choose a nonempty row with at most the remaining row excess plus one runs. The mask of previously seen columns missing in the last row is called closed. Each chosen bit in a closed column consumes one column reopening. The new closed mask contains the formerly closed or previously present columns outside this row.
* Record each occupied component of the partial board by its sites in the last row. Begin the new frontier with the individual runs in the new row. For each previous component merge all frontier groups with an overlap in the corresponding columns. Reject if there is no overlap, since the component cannot reach any later row. The resulting disjoint masks record exactly the connected components still present.
* Record each vacancy in the new row flanked by occupied sites on both sides with an occupied site above. Forbid occupancy directly beneath any such vacancy. This excludes exactly the singleton holes. No larger hole is possible on a connected terminal board by the perimeter argument.
* Subtract the row's populations and swap the colour quotas because the row origin changes colour. If k rows remain, each quota is between 0 and 4k. The remaining area is at least k plus the remaining row excess. A closed column can occur again only by spending one reopening, giving the upper bound in the recursion.
* Accept precisely when all eight columns have appeared, both quotas and both excess counts are exhausted, and exactly one component remains.

The recursion uses Python integers. Its counts are compared with a second calculation on the search stream. The latter checks the two local tests, both colour totals, row and column excess counts, and the score from the first three rows under each of the four rectangular symmetries. If t transformations attain the minimum score including ties, each retained board in the orbit contributes 4/t to the count before symmetry. This holds even with a stabilizer of size b, since t/b of the 4/b distinct boards are retained. The code scales all these weights by twelve for pure integer arithmetic.

| Extra row runs | Independent count before symmetry | Retained after symmetry |
|---:|---:|---:|
| 0 | 286,925,104 | 72,250,740 |
| 1 | 255,688,112 | 64,188,450 |
| 2 | 56,535,212 | 14,195,415 |
| Total | 599,148,428 | 150,634,605 |

Of 186,108,272 generated tight boards including symmetry ties, 16,241,762 fail only the square count, 2,311,743 fail only the vacancy test and 16,920,162 fail both. The remaining 150,634,605 give precisely the three independent totals when weighted. The [recorded audit](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/geometry.out) checks the layout stage. Testing the chain labels and completions is a separate part of the proof.

## Board count at 22

This geometry check for the all-low case uses the same two compressed words and row generator as at 21. It does not test Q placement.

In the [Euler argument](#two-local-tests), replace E by 106 and F by 43. Require F = 43 and reject every hole of size one or two. For connected K the half-perimeter saving on filling any holes is at most three. For disconnected K, F = 43 implies that within some component there is a nonunit bounded face and therefore a hole. If the hole has size one or two, every one of its sites is adjacent to the component, so none can be occupied by any other component. It remains a hole of K. If it has size at least three, filling it saves at least four. This gives the impossible sum of half-perimeters at most 18 for at least two component sizes with total at least 67.

A singleton vacancy has four K neighbours. A domino consists of two adjacent vacancies each with at least three K neighbours. In the latter test all three other neighbours of each vacancy must be in K, which is exactly enclosure of the domino. For a,b the two colour words, the exclusion is implemented as follows.

```py
m, j = deg(b, 1)
l, k = deg(a, 0)
vacancy = ((j & ~a) | (k & ~b) | (m & ~a & nb(l & ~b, 1))) != 0
```

The independent [row transfer](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/transfer22.py) uses three excess runs divided between rows and columns. It packs three parts into the mask of forbidden next-row occupancies. The low byte records one-site horizontal gaps with their upper neighbour occupied. The second byte records those gaps continuing into the current row from the previous one, with both rows flanked by occupied sites. Closing either kind of gap below would create a singleton or vertical domino. The third byte records the starting columns of flanked two-site gaps with both sites occupied in the preceding row. Reoccupying both positions below one of these gaps would enclose a horizontal domino.

| Extra row runs | Before symmetry | Retained |
|---:|---:|---:|
| 0 | 1,236,671,692 | 311,290,069 |
| 1 | 1,816,174,302 | 455,814,627 |
| 2 | 851,532,300 | 213,627,973 |
| 3 | 129,729,394 | 32,541,473 |
| Total | 4,034,107,688 | 1,013,274,142 |

The [audit](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/restore22.py) reconstructs each retained board and weights the ties by the same 4/t rule as at 21. It checks the complete stream against the [independent transfer](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/transfer22.py) and records the [results](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/restore22.out). There are 6,818,159,694 raw paths, of which 1,624,918,725 survive the extreme-column and symmetry tests.

## Full squares and H components at 21 and 22

Consider S100a with 49 contacts. Assume K is connected and has no holes. The argument works in any bounding rectangle. Count a full square when all four vertices of a lattice unit square are present. These are 2 × 2 sets of sites, distinct from the 3 × 3 squares used to define centres.

**H has at most two components. If there are two, at least 26 of the 27 U labels have all four neighbours in H. In the one-edge case at 21, the M–M edge must lie in a full K square. At most one of the seven low Q can lack a full K square.**

### A local counting identity

Use nearest-neighbour graph components throughout. A low Q has two neighbours in K. An M has three. Each Q has two distinct H arms and no H is an arm of two Q. Let k count H components, s count singleton H components and q count full K squares with two Q. For H define

* I as the number of sites with four H neighbours,
* T as the number of sites with exactly two opposite H neighbours,
* V as the number of unit squares with three H,
* W as the number of those squares whose remaining site lies outside K.

At p(K) = 21 the Q comprise seven lows and an M–M edge, or eight lows and one M. At p(K) = 22 all nine Q are low. Every Q has an adjacent vacancy outside K. Since K has no hole, every site outside H can reach infinity without using H. Thus H has no hole. A bounded face of either lattice graph must be a unit square. Any closed lattice cycle surrounding an absent lattice site would trap it, and adjoining full squares have their common edge present. In particular there is no larger bounded face.

There are 88 edges on 55 H sites. By Euler's formula there are 33 + k full H squares. Counting unordered perpendicular pairs of H edges meeting at each H gives

    4(33 + k) + V = 2·88 − 55 + I + s − T.

Indeed the local counts at H degrees zero through four are 0, 0, 1, 2, 4, with 0 instead of 1 for the opposite pair. Therefore I = 11 + 4k + T + V − s. An interior H cannot have a P chain neighbour, so I ≤ 27.

No full K square contains diagonal Q. Such a pair would have two common H neighbours, because no third Q can occupy the square. At least one of the diagonal Q must be low, as the two M if present are adjacent. That low Q needs both common H as arms. The other Q then has at most one remaining H neighbour available. This is impossible.

The number of full K squares is 44 at 21 and 43 at 22 by the same Euler count, since K has 64 sites and 128 − p(K) edges. Subtract the full H squares and the q squares with two Q. The remainder is precisely V − W. Consequently

    (27 − I) + T + W = 5 − 3k + q + s       at 21,
    (27 − I) + T + W = 6 − 3k + s           at 22.

### Consequences for the M–M edge at 21

Every Q has exactly two H neighbours here. Hence each Q can contribute at most one square with three H. There are 11 − k − q such squares. If q ≤ 1 then 3k ≤ 6 + s. Since s ≤ k − 1, this gives k ≤ 2. If q = 0, the upper limit of nine such squares forces k = 2. Equality in that limit would give a square with three H at each Q. But the counting identity requires s ≥ 1. Any singleton H must be H6, H85 or H96 and hence must be an arm of a Q. Both H arms of any Q contributing a square with three H touch another H. This excludes q = 0.

If q = 1, there are 10 − k squares with three H. At most one Q lacks such a square and the unique possible singleton must be its arm. When k = 1 both high Q each have a square with three H. Their missing neighbours must therefore point to the same side of the edge. Each needs a perpendicular pair of H arms, precluding a missing neighbour on the line of the edge, and their shared square fixes the occupied side.

If q = 2, the M–M edge has an adjacent H–H edge on both sides. Neither M can contribute a square with three H, as its arms are opposite. There are 9 − k squares with three H among seven low Q. This implies k ≥ 2. No H touching either M is a singleton. A singleton must therefore be an arm of a low Q lacking a square. Each such Q can supply at most one singleton arm because S100a has no Q with two singleton H runs beside it. Hence s ≤ k − 2. Substituting this bound into the identity gives 3k ≤ 7 + k − 2, forcing k = 2, s = 0. All seven low Q contribute a square.

At k = 2 the right side of the identity is at most one, so I ≥ 26. If q = 1 and s = 0, equality forces I = 27 and T = W = 0.

### Other cases

At 21 with one M and no edge, q = 0 and 3k ≤ 5 + s. This gives k ≤ 2, and k = 2 forces s = 1 and I = 27. A degree-three M contributes at most two squares with three H. Hence at least seven of the eight lows contribute one each.

At 22, the identity gives 3k ≤ 6 + s, so k ≤ 2, and k = 2 implies I ≥ 26. All 10 − k squares with three H and one Q come from low Q. Thus at most one of the nine lows lacks a full square.

These restrictions are necessary conditions. No assertion of existence, optimality, or global exclusion follows solely from them.

## Python certificate

The opening comment refers to the [README in the package](https://github.com/knewberg/left-to-solve-biology/blob/ccf221e916213772b6285b720772faa700b9060c/S100a-8x11/README.md). The code runs on its own.

```python
"""S100a. Exclude one M–M edge, C=49, hole-free K, 8x11, p(K)=21. Python 3.12 and NumPy 2.2.6.
Run with no arguments for the one-edge exclusion.
Pass 22 for all hole-free K layouts at p(K)=22 in this box.
Each command is a separate partial result. See README.md. Control by mrcoven94 (#472).
"""
import sys
from functools import lru_cache
from itertools import combinations
from time import process_time
import numpy as np
import resource

if not __debug__:
    raise RuntimeError("enable assertions")
U = np.uint64
pc = np.bitwise_count


def log(*a):
    print(
        *a,
        "CPU",
        round(process_time(), 2),
        "KiB",
        resource.getrusage(0).ru_maxrss,
        flush=True,
    )


def expand(deg):
    assert int(deg.sum(dtype=np.int64)) < 2**31
    end = deg.cumsum(dtype=np.int32)
    ii = np.repeat(np.arange(len(deg), dtype=np.int32), deg)
    off = np.arange(len(ii), dtype=np.int32) - (end - deg)[ii]
    return ii, off


def layouts(w, g, p, marked=False):
    h = len(g)
    init(w, h)
    # Use 3 entire rows, taken from the outside inward.
    F = (1 << w) - 1
    rev = np.array([int(f"{x:0{w}b}"[::-1], 2) for x in range(F + 1)], np.int64)
    lut = np.array(
        [
            [
                [
                    sum(
                        1 << ((x + y * S) // 2)
                        for x in range(w)
                        if (x + y) % 2 == c and r >> x & 1
                    )
                    for r in range(F + 1)
                ]
                for c in (p, 1 - p)
            ]
            for y in range(h)
        ],
        U,
    )

    def half(n, lo, hi):
        a = b = np.zeros(len(n), U)
        code = np.zeros(len(n), U)
        source = np.arange(len(n), dtype=np.int32)
        for y in range(lo, hi):
            start, d, t, row = g[y]
            i, f = expand(d[n])
            e = start[n[i]] + f
            n = t[e]
            r = row[e]
            a = a[i] | lut[y, 0, r]
            b = b[i] | lut[y, 1, r]
            code = (code[i] << w) | r.astype(U)
            source = source[i]
        return n if lo == 0 else source, a, b, code

    cut = h // 2
    ix, a, b, t = half(np.array([0], np.int32), 0, cut)

    def reflect(r):
        return sum((rev[(r >> (w * i)) & F] << ((2 - i) * w)) for i in range(3))

    top = (t >> ((cut - 3) * w)).astype(np.int64)
    if marked:
        j = np.flatnonzero(
            top <= sum((rev[(top >> (w * y)) & F] << (w * y)) for y in range(3))
        )
        ix, a, b, t, top = [v[j] for v in (ix, a, b, t, top)]
    count = np.ones(1, np.int64)
    for o, d, z, r in g[cut:][::-1]:
        count = np.add.reduceat(count[z], o)
    log("halves", w, len(ix), int(count.max()))
    assert count.max() <= 3000000 and len(ix) < 2**31
    pos = np.argsort(ix, kind="stable").astype(np.int32)
    ix, a, b, t, top = [v[pos] for v in (ix, a, b, t, top)]
    st = np.flatnonzero(np.r_[True, ix[1:] != ix[:-1]])
    roots = ix[st]
    st = np.r_[st, len(ix)]
    cs = count[roots].cumsum()
    cuts = np.unique(
        np.r_[0, cs.searchsorted(np.arange(250000, cs[-1], 250000)), len(cs)]
    )

    for l, r in zip(cuts, cuts[1:]):
        sel = roots[l:r]
        assert count[sel].sum() < 2**31
        src, c, d, z = half(sel, cut, h)
        low = z.astype(np.int64) & ((1 << (w * 3)) - 1)
        v = reflect(low)
        if marked:
            v = np.minimum(
                v, sum((low >> (w * i) & F) << ((2 - i) * w) for i in range(3))
            )
        keys = (src.astype(np.int64) << 27) - v
        j = np.argsort(keys, kind="stable").astype(np.int32)
        keys, c, d, z = [x[j] for x in (keys, c, d, z)]
        first = st[l]
        last = st[r]
        ns = ix[first:last]
        source = np.searchsorted(sel, ns)
        beg = np.r_[0, count[sel].cumsum()[:-1]][source].astype(np.int32)
        nd = np.searchsorted(
            keys, (source << 27) - top[first:last], side="right"
        ).astype(np.int32)
        lengths = nd - beg
        assert (lengths >= 0).all() and lengths.sum() < 2**31
        sums = lengths.cumsum()
        split = np.unique(
            np.r_[0, sums.searchsorted(np.arange(65536, sums[-1], 65536)), len(sums)]
        )
        for low, up in zip(split, split[1:]):
            i, f = expand(lengths[low:up])
            if not len(i):
                continue
            i += int(low)
            k = beg[i] + f
            i += int(first)
            yield a[i] | c[k], b[i] | d[k]


def dense_roles(p, pack):
    # All nine Q have exactly two H neighbours in this pattern. Every
    # H adjacent to Q therefore has an arm label and no other H can.
    a, b, n, e = [], [], [], []
    ok = True
    for c in (0, 1):
        k = p ^ c
        h = pack[c]
        o = pack[1-c]
        q = pack[3-c]
        pins = h & nb(q, 1-k)
        assert np.all(pc(pins) == 10 - 2*c)
        free = h & ~pins
        out = ~deg(o | q, 1-k)[1]
        r = free & out
        a.append(np.where(pc(r)==5, free ^ r, free))
        b.append(r)
        n.append(pins)
        e.append(pins & out)
        ok = ok & (pc(r) >= 5)
    return (a, b, n, e, b), ok


WALK48 = (
    "UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLD"
    "DLDRRDDRRURRUURDDDRURULURRURULLDLU"
)

SEQ = "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH"
Q = [i for i in range(1, 99) if SEQ[i - 1 : i + 2] == "HPH"]
H = [i for i in range(100) if SEQ[i] == "H"]
M = sorted(Q + H)
# Per parity, group H indices by exposure to neither P type, ordinary P,
# singleton P or both. Index 99 has no successor.
GG = [
    [
        [
            i
            for i in H
            if i % 2 == c
            and (
                2 * bool(i - 1 in Q or i + 1 in Q)
                + int(any(0 <= j < 100 and j not in M for j in (i - 1, i + 1)))
            )
            == k
        ]
        for k in range(4)
    ]
    for c in range(2)
]


def setup(w, h):
    global S, L, R
    S = 13 if h <= 9 else 11
    assert (h - 1) * S + w <= 128
    L = S // 2
    R = L + 1


def dirs(v, c):
    if c:
        return v, v << 1, v >> L, v << R
    return v >> 1, v, v >> R, v << L


def nb(v, c):
    if c:
        return v | (v << 1) | (v >> L) | (v << R)
    return v | (v >> 1) | (v >> R) | (v << L)


def deg(v, c):
    a, b, d, e = dirs(v, c)
    return a & b & (d | e) | d & e & (a | b), a & b & d & e


def two(v, c):
    a, b, d, e = dirs(v, c)
    return a & b | d & e | (a | b) & (d | e)


def both(x, y, c):
    return nb(x, c) & nb(y, c) & two(x | y, c)


def union(xs):
    r = U(0)
    for z in xs:
        r = r | z
    return r


def halo(w, h):
    return [
        [
            U(
                sum(
                    1 << z
                    for z in {
                        (x + S * y) // 2 % 64
                        for x in range(-r, w + r)
                        for y in range(-r, h + r)
                        if (x + y) % 2 == k and (x < 0 or x >= w or y < 0 or y >= h)
                    }
                )
            )
            for k in range(2)
        ]
        for r in range(14)
    ]


def sweep(D, p, start, end, ok):
    # Track four possible directions of arrival modulo 128. Each next
    # direction has three eligible predecessors, excluding its inverse.
    step = 1 if end > start else -1
    a = b = d = e = D[start]
    for i in range(start + step, end + step, step):
        k = (i & 1) ^ p ^ 1
        v = D[i]
        if i in M and i - step in M:
            a, b, d, e = turn(a, b, d, e, k)
            a, b, d, e = a & v, b & v, d & v, e & v
            D[i] = a | b | d | e
            continue
        left = a | d | e
        r = b | d | e
        u = a | b | d
        t = a | b | e
        if k:
            a = left & v
            b = ((r << 1) | (r >> 63)) & v
            d = ((u >> L) | (u << (64 - L))) & v
            e = ((t << R) | (t >> (64 - R))) & v
        else:
            a = ((left >> 1) | (left << 63)) & v
            b = r & v
            d = ((u >> R) | (u << (64 - R))) & v
            e = ((t << L) | (t >> (64 - L))) & v
        D[i] = a | b | d | e
    ok &= D[end] != 0


def take(D, k):
    return [None] * 5 + [z[k] for z in D[5:]]


def check(D, p, ids, ok):
    # Within each group the number of required sites equals the number
    # of labels. A site covered by a single domain forces that label.
    for z in ids:
        seen = rep = pin = U(0)
        for i in z:
            x = D[i]
            one = np.where(x & (x - U(1)) == 0, x, U(0))
            ok &= (pin & one) == 0
            pin = pin | one
            rep = rep | seen & x
            seen = seen | x
        ok &= pc(seen) == len(z)
        for i in z:
            x = D[i]
            must = x & ~rep
            ok &= (must & (must - U(1))) == 0
            D[i] = np.where(
                must != 0, must, np.where((x & (x - U(1))) == 0, x, x & ~pin)
            )


stat = np.zeros(80, np.int64)


def solve(D, p, ids, depth=0):
    stat[8 + depth] += len(D[6])
    for r in range(3 if not depth else 2):
        ok = np.ones(len(D[6]), bool)
        sweep(D, p, 5, 99, ok)
        if not depth and not r:
            for z in ids:
                ok &= pc(union(D[i] for i in z)) == len(z)
            k = np.flatnonzero(ok)
            stat[1] += len(k)
            if not len(k):
                return
            D = take(D, k)
            ok = ok[k]
        sweep(D, p, 99, 5, ok)
        check(D, p, ids, ok)
        k = np.flatnonzero(ok)
        if not depth:
            stat[2 + r] += len(k)
        if not len(k):
            return
        D = take(D, k)
    ix = sum(ids, [])
    Z = np.stack([D[i] for i in ix])
    size = pc(Z)
    size[size == 1] = 128
    pick = size.argmin(axis=0)
    ii = np.arange(len(D[6]))
    f = size[pick, ii]
    done = np.flatnonzero(f == 128)
    if len(done):
        for jj in done:
            exact_finish({i: int(D[i][jj]) for i in ix}, p)
        f[done] = 0
    assert depth < 32
    rows, k = expand(f.astype(np.int32))
    B = take(D, rows)
    A = Z[:, rows]
    best = Z[pick, ii]
    best[done] = 0
    start = f.cumsum(dtype=np.int32) - f
    for z in range(int(f.max())):
        idx = np.flatnonzero(f > z)
        bit = best[idx] & -best[idx]
        A[pick[idx], start[idx] + z] = bit
        best[idx] ^= bit
    assert not best.any()
    for i, x in zip(ix, A):
        B[i] = x
    for j in range(0, len(rows), 8192):
        collect(take(B, slice(j, j + 8192)), p, 1)


STEP = {"U": 1j, "D": -1j, "R": 1, "L": -1}


def dist(z):
    return abs(z.real) + abs(z.imag)


def exact_finish(assignment, phase):
    """Only needed if a complete assignment survives the relaxation."""
    fixed = {}
    for i, bit in assignment.items():
        assert bit.bit_count() == 1
        y, x = divmod(2 * (bit.bit_length() - 1) + (phase ^ (i & 1)), S)
        fixed[i] = x + 1j * y
    if len(set(fixed.values())) < len(fixed):
        stat[6] += 1
        return
    stat[5] += 1
    print(
        "assignment",
        phase,
        bytes(int(fixed[i].real + 16 * fixed[i].imag) for i in M).hex(),
        flush=True,
    )
    used = set(fixed.values())
    assert len(used) == len(fixed)
    keys = sorted(fixed)
    gaps = []
    for a, b in zip(keys, keys[1:]):
        if dist(fixed[a] - fixed[b]) > b - a:
            return
        if b > a + 1:
            gaps.append((a, b, 1))
    gaps.sort(key=lambda g: g[1] - g[0])
    if keys[-1] < 99:
        gaps.append((keys[-1], 100, 1))
    if keys[0] > 0:
        gaps.append((keys[0], -1, -1))
    order = [(i, stop, d) for a, stop, d in gaps for i in range(a + d, stop, d)]
    assert keys == M

    def visit(k):
        if k == len(order):
            raise AssertionError(("unresolved full walk", fixed))
        i, b, d = order[k]
        for offset in STEP.values():
            z = fixed[i - d] + offset
            if z in used:
                continue
            if 0 <= b < 100 and dist(z - fixed[b]) > abs(b - i):
                continue
            fixed[i] = z
            used.add(z)
            visit(k + 1)
            used.remove(z)

    visit(0)


def init(w, h):
    global edge, box, hm, ids
    setup(w, h)

    def mask(f):
        return [
            U(
                sum(
                    1 << ((x + S * y) // 2)
                    for x in range(w)
                    for y in range(h)
                    if (x + y) % 2 == c and f(x, y)
                )
            )
            for c in range(2)
        ]

    edge = mask(lambda x, y: x in (0, w - 1) or y in (0, h - 1))
    box = mask(lambda x, y: True)
    hm = halo(w, h)
    ids = [[i for i in M if i % 2 == c] for c in (0, 1)]


def turn(a, b, d, e, c):
    l = a | d | e
    r = b | d | e
    if c:
        return l, r << 1, (a | b | d) >> L, (a | b | e) << R
    return l >> 1, r, (a | b | d) >> R, (a | b | e) << L


def three(z, p, v, w):
    # Callers intersect the result with H sites. Intermediates have
    # opposite parity and are vacant, so neither step can reverse.
    return nb(nb(nb(z,p) & v,1-p) & w,p)


def bridge(z, p, v, w):
    return three(z, p, v, w) | (nb(z & edge[p], p) & edge[1 - p])


def interior(v,c):
    a,b,d,e=dirs(v,c)
    return (a & b) & (d & e)


def initial(p, pack, cut_limit=None):
    q=1-p
    he,ho,x,y=pack
    stat[66] += len(he)
    no=ho & nb(x,p)
    ne=he & nb(y,q)
    ue=he ^ ne
    uo=ho ^ no
    oi=interior(he | x,p)
    ei=interior(ho | y,q)
    re=ue & ~ei
    ro=uo & ~oi
    ue=np.where(pc(re)==5, ue ^ re, ue)
    nr0=nb(ro,q)
    m=ue & nr0 & nb(no,q)
    near=nb(m,p)
    nr=no & near
    arm=x & nb(nr,q)
    xo=no & ~oi
    ok=(pc(arm)>=2) & (pc(m)>=2) & (pc(ro & near)>=2) & ((arm & nb(xo,q))!=0)
    k=np.flatnonzero(ok)
    stat[67]+=len(k)
    if not len(k):
        return None
    he,ho,x,y,ne,no,ro,ue,re,xo,ei,nr0,nr,m = [z[k] for z in (he,ho,x,y,ne,no,ro,ue,re,xo,ei,nr0,nr,m)]
    uo=ho ^ no
    uo=np.where(pc(ro)==5, uo ^ ro, uo)
    xe=ne & ~ei
    re4 = re
    ro4 = ro
    long_o = uo & nb(ue & two(uo, q), p)
    long_e = ue & nb(uo & two(ue, p), q)
    le3 = ne & nb(long_o, q)
    lo3 = no & nb(long_e, p)
    le = ne & nb(uo, q)
    e = box[p] & ~(he | x)
    o = box[q] & ~(ho | y)
    # simultaneous length-three bridges
    r32 = re & nr0
    r82 = re & nb(long_o, q)
    # If both P are outside, R35 is adjacent to R32, and differs from R31.
    r35 = ro & (three(r32, p, o, e) | (nb(r32 & edge[p] & two(ro, q), p) & edge[q]))
    h85 = xo & bridge(r82, p, o, e)
    n36 = ne & nb(r35, q)
    a = ne & nr0
    b = no & nb(re4, p)
    z18 = x & both(lo3, nr, q)
    z24 = x & both(lo3, b, q)
    z86 = x & both(h85, nr, q)
    z54 = x & both(lo3, no & nb(ne, p), q)
    z7 = y & both(xe, a, p)
    z37 = y & both(le3, n36, p)
    z43 = y & two(le3, p)
    z57 = y & both(le3, ne & nb(no, q), p)
    z97 = y & both(xe, le, p)
    ok = (
        (z18 != 0)
        & (z24 != 0)
        & (z86 != 0)
        & (z54 != 0)
        & (z7 != 0)
        & (z37 != 0)
        & (z43 != 0)
        & (z57 != 0)
        & (z97 != 0)
    )
    ok &= (pc(le3) >= 4) & (pc(lo3) >= 3) & (pc(r82) >= 3) & (pc(le) >= 5)

    def covers(e, o):
        covered = ((x & ~(e | he)) == 0) & ((y & ~(o | ho)) == 0)
        return covered

    ok &= covers(z18 | z24 | z86 | z54, z7 | z37 | z43 | z57 | z97)
    ok &= (no & nb(z54, p) & nb(ne & nb(z57, q), p)) != 0
    stat[68] += int(ok.sum())
    kk = np.flatnonzero(ok)

    def opposite(z, n, v, c):
        return nb(z, 1 - c) & n & (~v | nb(z & two(v, c), 1 - c))

    def path3(v, u1, u2, c):
        a, b, d, e = dirs(nb(v, c) & u1, 1 - c)
        a, b, d, e = turn(a & u2, b & u2, d & u2, e & u2, c)
        return nb((a | b | d | e) & u1, 1 - c)

    (
        he,
        ho,
        x,
        y,
        ue,
        uo,
        re,
        ro,
        ne,
        no,
        xe,
        xo,
        le,
        le3,
        lo3,
        long_o,
        z7,
        z18,
        z24,
        z37,
        z43,
        z54,
        z57,
        z86,
        z97,
        nr,
        b,
        n36,
        h85,
        r35,
        r32,
        r82,
        a,
        m,
    ) = (
        z[kk]
        for z in (
            he,
            ho,
            x,
            y,
            ue,
            uo,
            re,
            ro,
            ne,
            no,
            xe,
            xo,
            le,
            le3,
            lo3,
            long_o,
            z7,
            z18,
            z24,
            z37,
            z43,
            z54,
            z57,
            z86,
            z97,
            nr,
            b,
            n36,
            h85,
            r35,
            r32,
            r82,
            a,
            m,
        )
    )
    re4 = re
    ro4 = ro
    n19 = opposite(z18, no, nr, q) & lo3
    n23 = opposite(z24, no, b, q) & lo3
    n38 = opposite(z37, ne, n36, p) & le3
    n42 = nb(z43, q) & le3
    n23 &= path3(n19, ue, uo, q)
    n42 &= path3(n38, uo, ue, p)
    z24 &= nb(n23, q)
    z43 &= nb(n42, p)
    n55 = no & opposite(z54, no, lo3, q)
    n56 = ne & opposite(z57, ne, le3, p)
    n56 &= nb(n55, q)
    n55 &= nb(n56, p)
    z54 &= nb(n55, q)
    z57 &= nb(n56, p)

    def diff(x, y):
        return x & ~np.where((y & (y - U(1))) == 0, y, U(0))

    z37 = diff(z37, z43)
    z18 = diff(z18, z24)
    z86 = diff(z86, z24)
    z86 = diff(z86, z54)
    z7 = diff(z7, z97)
    z97 = diff(z97, z7)
    ok = (
        (z18 != 0)
        & (z24 != 0)
        & (z37 != 0)
        & (z43 != 0)
        & (z86 != 0)
        & (z7 != 0)
        & (z57 != 0)
        & (z97 != 0)
        & (z54 != 0)
    )
    ok &= covers(z18 | z24 | z54 | z86, z7 | z37 | z43 | z57 | z97)
    ok &= (
        (pc(z18 | z86) >= 2)
        & (pc(z24 | z54) >= 2)
        & (pc(z43 | z57) >= 2)
        & (pc(z37 | z43 | z57) >= 3)
    )
    n8 = opposite(z7, ne, xe, p) & a
    n17 = opposite(z18, no, n19, q) & nr
    n87 = opposite(z86, no, h85, q) & nr
    n25 = opposite(z24, no, n23, q) & b
    n36 = opposite(z37, ne, n38, p) & n36
    m16 = m & nb(n17, q)
    m88 = m & nb(n87, q)
    r9 = ro4 & nb(n8, p)
    r15 = ro4 & nb(m16, p)
    r89 = ro4 & nb(m88, p)
    r35 = r35 & nb(n36, p)
    r31 = ro4 & nb(r32, p)
    r26 = re4 & nb(n25, q)
    ok &= (pc(m16 | m88) >= 2) & (pc(r9 | r15 | r89 | r35 | r31) >= 5)
    ok &= (
        (pc(r15 | r89) >= 2)
        & (pc(r31 | r35) >= 2)
        & (pc(r9 | r15 | r89) >= 3)
        & (pc(r9 | r31 | r35) >= 3)
    )
    ok &= (pc(r32 | r26 | r82) >= 5) & (pc(r32 | r26) >= 2)
    l = np.flatnonzero(ok)
    stat[69] += len(l)
    ro4 = ro4[l]
    he, ho, x, y, re, ro, xe, xo, z97, z86, r9, r15, r89, r35, r26, r32, r82 = (
        z[l]
        for z in (
            he,
            ho,
            x,
            y,
            re,
            ro,
            xe,
            xo,
            z97,
            z86,
            r9,
            r15,
            r89,
            r35,
            r26,
            r32,
            r82,
        )
    )
    e = box[p] & ~(he | x)
    o = box[q] & ~(ho | y)
    r32 &= bridge(r35, q, e, o)
    r31 = ro4 & nb(r32, p)
    x85 = xo & nb(z86, p)
    h82 = r82 & bridge(x85, q, e, o)
    x96 = xe & nb(z97, q)

    def pp(a, c, N):
        b = U(0)
        for _ in range(N):
            t = c ^ 1
            a, b = (
                (nb(a, c) | b) & (e if t == p else o),
                (a & edge[c]) | (nb(b, t) & edge[c]),
            )
            c = t
        return nb(a, c) | b

    # R9 -> R15, R26 -> R31, R89 -> X96
    r15 &= pp(r9, q, 5)
    r31 &= pp(r26, p, 4)
    x96 &= pp(r89, q, 6)
    ok = (x96 != 0) & (r31 != 0) & (r15 != 0) & (h82 != 0)
    ok &= (
        (pc(r9 | r15 | r89 | r35 | r31) >= 5)
        & (pc(r32 | h82 | r26) >= 3)
        & (pc(r32 | h82) >= 2)
    )
    ok &= (
        (pc(r15 | r89) >= 2)
        & (pc(r31 | r35) >= 2)
        & (pc(r9 | r15 | r89) >= 3)
        & (pc(r9 | r31 | r35) >= 3)
    )
    sel = np.flatnonzero(ok)
    stat[70] += len(sel)
    # Align the original pack and all narrower domains with the survivors.
    weak = (
        n8,
        m16,
        n17,
        n19,
        n23,
        n25,
        n36,
        n38,
        n42,
        n55,
        n56,
        n87,
        m88,
        z7,
        z18,
        z24,
        z37,
        z43,
        z54,
        z57,
    )
    strong = (r9, r15, r26, r31, r32, r35, h82, x85, z86, r89, x96, z97)
    return (
        [a[sel] for a in (he, ho, x, y)]
        + [a[l[sel]] for a in weak]
        + [a[sel] for a in strong]
    )




def fast(D, p):
    ok = np.ones(len(D[6]), bool)
    # Real endpoints H26 and H31 are in the box and at most 5 apart.
    # The parity correction of any geodesic can be realized by backtracking.
    for start, end, k in ((26, 31, p), (31, 26, 1-p)):
        reach = D[start]
        for _ in range(5):
            reach = nb(reach, k) & box[1-k]
            k = 1-k
        D[end] = D[end] & reach
    for t in (M, M[::-1]):
        for a, b in zip(t, t[1:]):
            c = p ^ (a & 1)
            if abs(a - b) == 1:
                if a in Q:
                    x = D[2 * a - b]
                    D[b] = D[b] & nb(D[a], c) & (~x | nb(D[a] & two(x, 1 - c), c))
                else:
                    D[b] = D[b] & nb(D[a], c)
            else:
                v = D[a]
                for i in range(a + 1 if b > a else a - 1, b, 1 if b > a else -1):
                    v = D[i] & pnb(v, c)
                    c = 1 - c
                D[b] = D[b] & pnb(v, c)
        ok &= D[t[-1]] != 0
        for z in ids:
            ok &= pc(union(D[i] for i in z)) == len(z)
        for z in [[i for i in Q if i % 2 == j] for j in (0, 1)]:
            seen = U(0)
            for i in z:
                x = D[i]
                one = np.where(x & (x - U(1)) == 0, x, U(0))
                ok &= (seen & one) == 0
                seen = seen | one
            for i in z:
                x = D[i]
                D[i] = np.where((x & (x - U(1))) == 0, x, x & ~seen)
        k = np.flatnonzero(ok)
        stat[71 + (t[0] != 6)] += len(k)
        if not len(k):
            return False
        D[:] = take(D, k)
        ok = ok[k]
    return True


def pnb(v, c):
    if c:
        return (
            v
            | (v << 1)
            | (v >> 63)
            | (v >> L)
            | (v << (64 - L))
            | (v << R)
            | (v >> (64 - R))
        )
    return (
        v
        | (v >> 1)
        | (v << 63)
        | (v >> R)
        | (v << (64 - R))
        | (v << L)
        | (v >> (64 - L))
    )


ordinary = [(i, i & 1, min(abs(i - j) for j in M)) for i in range(5, 100) if i not in M]


def starting(p, data):
    pack = data[:4]
    D = [None] * 100
    roles, _ = dense_roles(p, pack)
    for c in (0, 1):
        for r, group in enumerate(GG[c]):
            for i in group:
                D[i] = roles[r][c]
        for i in Q:
            if i % 2 == c:
                D[i] = pack[c + 2]
    D[64] = D[76] = roles[4][0]
    for i, c, r in ordinary:
        D[i] = ~(pack[c] | pack[c + 2]) | hm[r][c ^ p]
    for i, v in zip(
        (
            8,
            16,
            17,
            19,
            23,
            25,
            36,
            38,
            42,
            55,
            56,
            87,
            88,
            7,
            18,
            24,
            37,
            43,
            54,
            57,
            9,
            15,
            26,
            31,
            32,
            35,
            82,
            85,
            86,
            89,
            96,
            97,
        ),
        data[4:],
        strict=True,
    ):
        D[i] = v
    return D


fast_data = []
fast_size = 0


def main_solve(p, data):
    global fast_size
    if data:
        fast_data.append(data)
        fast_size += len(data[0])
        if fast_size < 3072:
            return
    if not fast_size:
        return
    data = [np.concatenate(z) for z in zip(*fast_data)]
    assert fast_size == len(data[0])
    fast_size = 0
    fast_data.clear()
    D = starting(p, data)
    if fast(D, p):
        collect(D, p, 0)


pending = [[], []]
length = [0, 0]


def collect(D, p, branch):
    if D is not None:
        pending[branch].append(D[5:])
        length[branch] += len(D[6])
    if length[branch] and (D is None or length[branch] >= 7000):
        group = [None] * 5 + [np.concatenate(a) for a in zip(*pending[branch])]
        pending[branch].clear()
        length[branch] = 0
        for i in range(0, len(group[6]), 8192):
            solve(take(group, slice(i, i + 8192)), p, ids, branch)


def controls():
    assert len(SEQ) == 100 and len(H) == 55 and len(Q) == 9 and len(M) == 64
    assert all(i + 2 not in Q for i in Q)
    assert [sum(i % 2 == c for i in H) for c in range(2)] == [28, 27]
    assert [sum(i % 2 == c for i in Q) for c in range(2)] == [4, 5]
    assert [len(g[0]) for g in GG] == [13, 14]
    assert sum(i + 1 in H for i in H) == 39
    assert len(WALK48) == 99
    z = [0j]
    for m in WALK48:
        z.append(z[-1] + STEP[m])
    assert len(set(z)) == 100
    assert sum(dist(z[i] - z[j]) == 1 for i in H for j in H if j > i + 1) == 48
    log("48 contacts checked")


def drain(phase):
    main_solve(phase, None)
    collect(None, phase, 0)
    while length[1]:
        collect(None, phase, 1)
    assert not any(length) and not any(pending) and stat[8] == stat[72]
    # Full assignments are checked by exact_finish.


def dense_graph(w, height, phase, cap=22):
    """All nonempty-row K masks, 32 of each colour and exact cost cap."""
    assert phase == 0

    F = (1 << w) - 1
    V = np.arange(F + 1, dtype=np.int32)
    pop = pc(V).astype(np.int32)
    ev = pop[V & 0x555]
    size = pop
    x = V[:, None]
    y = V[None, :]
    left = (y << 1) & F
    d = pop[y & ~left] + pop[y & ~x]
    # Minimum suffix cost ignoring colours
    best = np.full((height + 1, len(V), 65), 60, np.int16)
    best[0, :, 0] = 0
    m = np.arange(65)[None, :] - size[:, None]
    for r in range(1, height + 1):
        B = best[r - 1, x, m].copy()
        B[m < 0] = 60
        if r == 1:
            B[0] = 60
        best[r] = np.min(d[:, :, None].astype(np.int16) + B[None, :, :], axis=1)

    def code(x, m, d, h):
        return ((x.astype(np.int64) * 128 + m) * 32 + d) * 64 + h

    current = np.array([code(np.int64(0), 64, cap, 32)])
    dag = []
    for r in range(height, 0, -1):
        h = (current & 63).astype(np.int32)
        budget = ((current >> 6) & 31).astype(np.int32)
        m = ((current >> 11) & 127).astype(np.int32)
        x = (current >> 18).astype(np.int32)
        v, u = np.unique(x * 4096 + m * 32 + budget, return_inverse=True)
        a = v >> 12
        z = (v >> 5) & 127
        mm = z[:, None] - size
        e = d[a] + best[r - 1, V, mm]
        ok = (mm >= 0) & (e <= (v & 31)[:, None])
        ok[:, 0] = False  # K is connected and spans the box.

        n = ok.sum(axis=1, dtype=np.int32)
        off = n.cumsum(dtype=np.int32) - n
        choices = np.nonzero(ok)[1].astype(np.int32)
        n = n[u]
        ii = []
        jj = []
        locs = n.cumsum()
        cuts = np.unique(
            np.r_[0, locs.searchsorted(np.arange(250000, locs[-1], 250000)), len(x)]
        )
        for s, e in zip(cuts, cuts[1:]):
            f, k = expand(n[s:e])
            f += int(s)
            y = choices[off[u[f]] + k]
            xx = x[f]
            nn = m[f] - pop[y]
            hh = nn - h[f] + ev[y]
            D = budget[f] - d[xx, y]
            area = (r - 1) * w
            ok = (
                (hh >= 0)
                & (nn >= hh)
                & (hh <= (area + 1) // 2)
                & (nn - hh <= area // 2)
            )
            ii.append(f[ok])
            jj.append(code(y[ok], nn[ok], D[ok], hh[ok]))
        del x, m, budget, h, locs, u, off, choices, n, mm, current
        assert sum(map(len, jj)) < 2**31
        zs = np.concatenate(jj)
        del jj
        perm = np.argsort(zs, kind="stable").astype(np.int32)
        zs = zs[perm]
        split = np.r_[True, zs[1:] != zs[:-1]]
        current = zs[split]
        child = np.empty(len(perm), np.int32)
        child[perm] = split.cumsum(dtype=np.int32) - 1
        del perm, split, zs
        dag.append((np.concatenate(ii), child, (current >> 18).astype(np.int32)))
        del ii, child
    result = []
    ids = np.where(((current >> 6) & 31) == 0, 0, -1).astype(np.int32)
    p = np.ones(1, np.int64)
    while dag:
        src, dest, y = dag.pop()
        ok = ids[dest] >= 0
        src = src[ok]
        a = y[dest[ok]]
        dest = ids[dest[ok]]
        size = len(dag[-1][2]) if dag else 1
        degree = np.bincount(src, minlength=size).astype(np.int32)
        ids = np.full(size, -1, np.int32)
        ids[degree > 0] = np.arange((degree > 0).sum())
        dd = degree[degree > 0]
        if not dag:
            assert len(dd) == 1
        start = dd.cumsum(dtype=np.int32) - dd
        assert int(p.max()) < 2**54
        p = np.add.reduceat(p[dest], start)
        result.append((start, dd, dest, a))
    return result[::-1], p


@lru_cache(None)
def pairs_of_indices(n, k):
    return np.array(list(combinations(range(n), k)), dtype=np.intp).T


def select(mask, need):
    sizes = pc(mask)
    assert sizes.min() >= need
    ix = []
    values = []
    for n in range(need, int(sizes.max()) + 1):
        i = np.flatnonzero(sizes == n).astype(np.int32)
        if not len(i):
            continue
        x = mask[i]
        if n == need:
            ix.append(i)
            values.append(x)
            continue
        k = min(n - need, need)
        terms = pairs_of_indices(n, k)
        ix.append(np.tile(i, terms.shape[1]))
        y = x.copy()
        bits = np.empty((n, len(i)), U)
        for j in range(n):
            bits[j] = y & -y
            y ^= bits[j]
        q = bits[terms[0]]
        for z in terms[1:]:
            q |= bits[z]
        if k != need:
            q ^= x
        values.append(q.ravel())
    return np.concatenate(ix), np.concatenate(values)


ready = [[], []]
sizes = [0, 0]


def enqueue(p, pack):
    assert len(set(map(len, pack))) == 1
    ready[p].append(pack)
    sizes[p] += len(pack[0])
    if sizes[p] >= 1000000:
        flush(p)


def flush(p):
    if not ready[p]:
        return
    arrays = [np.concatenate(x) for x in zip(*ready[p])]
    ready[p].clear()
    assert len(arrays) == 4 and len(arrays[0]) == sizes[p]
    sizes[p] = 0
    for off in range(0, len(arrays[0]), 49152):
        data = initial(p, [z[off : off + 49152] for z in arrays], None)
        if data and len(data[0]):
            main_solve(p, data)
    drain(p)


def bits1(mask):
    src = []
    bits = []
    while 1:
        z = np.flatnonzero(mask)
        if not len(z):
            break
        src.append(z)
        bits.append(mask[z] & -mask[z])
        mask = mask & (mask - U(1))
    if not src:
        return np.empty(0, np.int32), np.empty(0, U)
    return np.concatenate(src), np.concatenate(bits)


def single(K):
    I = []
    M = []
    L0 = []
    J = []
    for c, x in enumerate(K):
        z = K[1 - c]
        g, j = deg(z, 1 - c)
        I.append(x & j)
        M.append(x & g & ~j)
        L0.append(x & two(z, 1 - c) & ~g)
        J.append(pc(I[-1] & (x << L) & (x >> L) & (x << R) & (x >> R)))
    M[0] &= nb(M[1],1)
    M[1] &= nb(M[0],0)
    T = [two(I[t],t) for t in (0,1)]
    V = [nb(I[t],t) for t in (0,1)]
    h = len(K[0])
    masks = [np.concatenate((M[1-t]&T[t],M[1-t]&V[t],M[1-t])) for t in (0,1)]
    nums = [0]*5
    for c in (0,1):
        d=1-c
        pick = np.flatnonzero((pc(L0[c])>=3) & (pc(L0[d])>=4) & (J[c]<=14) & (J[d]<=15) & (M[c]!=0))
        if not len(pick):
            continue
        i,v=select(L0[d][pick],4)
        a=pick[i]
        f=nb(v,d)&K[c][a]
        w=L0[c][a]&~f
        na=pc(I[c][a]&~f)
        Y = masks[c][a + h*np.clip(15-na.astype(np.intp),0,2)] & ~nb(f,c)
        k=np.flatnonzero((pc(w)>=3) & (pc(f)==8) & (na<=15) & (Y!=0))
        nums[0]+=len(k)
        if not len(k):
            continue
        i,u=select(w[k],3)
        r=k[i]
        a=a[r]
        b=nb(u,c)&K[d][a]
        nn=pc(I[d][a]&~b)
        Y = Y[r]
        X = masks[d][a + h*np.clip(16-nn.astype(np.intp),0,2)] & ~nb(b,d) & nb(Y,d)
        k=np.flatnonzero((pc(b)==6) & (nn<=16) & (X!=0))
        nums[1]+=len(k)
        if not len(k):
            continue
        i,x=bits1(X[k])
        k=k[i]
        cells=Y[k]&nb(x,c)
        i,y=bits1(cells)
        nums[2]+=len(k)
        k=k[i]
        g=a[k]
        nums[3]+=len(k)
        nums[4]+=len(k)
        e = u[k]|x[i]
        o = v[r[k]]|y
        enqueue(c,[K[c][g]^e,K[d][g]^o,e,o])
    return nums


def boards(w, cap):
    init(w, 19 - w)
    g, n = dense_graph(w, 19 - w, 0, cap)
    col = [
        [
            U(sum(1 << ((x + y * S) // 2) for y in range(19 - w) if (x + y) % 2 == j))
            for j in (0, 1)
        ]
        for x in (0, w - 1)
    ]
    total = 0
    for a, b in layouts(w, g, 0, True):
        k = np.flatnonzero(
            (((a & col[0][0]) | (b & col[0][1])) != 0)
            & (((a & col[1][0]) | (b & col[1][1])) != 0)
        )
        size = len(k)
        total += size
        if len(k):
            yield np.array([a[k], b[k]])
    assert (total,int(n[0])) == {21:(186108272,801857567),22:(1624918725,6818159694)}[cap]
    log("p(K)", cap, w, "raw", int(n[0]), "tight", total)


def hole_free(a, b):
    # Count occupied unit squares, then reject isolated vacancies.
    faces = pc(a & b & (b >> 5) & (a >> 6)) + pc(b & (a >> 1) & (a >> 6) & (b >> 6))
    missing = (b & (b << 1) & (b << 6) & (b >> 5) & ~a) | (
               a & (a >> 1) & (a << 5) & (a >> 6) & ~b)
    return (faces == 44) & (missing == 0)


def verify():
    stat[:] = 0
    counts = np.zeros(5, np.int64)
    processed = 0
    step = 6144
    for block in boards(8, 21):
        use = block[:,hole_free(*block)].copy()
        for j in range(0,use.shape[1],step):
            counts += single(use[:,j:j+step])
        if (processed + use.shape[1])//5000000 > processed//5000000:
            log("progress", processed + use.shape[1], counts.tolist())
        processed += use.shape[1]
    assert processed == 150634605
    for p in (0,1):
        flush(p)
    assert not any(sizes) and not any(ready) and not any(length) and not any(pending)
    assert not fast_size and not fast_data
    assert stat[8] == stat[72] and stat[66] == counts[-1]
    log("single",8,49,counts.tolist(),stat[66:73].tolist(),stat[:10].tolist())


def hole_free22(a,b):
    fa=a & b & (b>>5) & (a>>6)
    fb=b & (a>>1) & (a>>6) & (b>>6)
    ma,ia=deg(b,1)
    mb,ib=deg(a,0)
    return (pc(fa)+pc(fb)==43)&(((ia&~a)|(ib&~b)|(ma&~a&nb(mb&~b,1)))==0)

def all_low(K):
    a,b=K
    G,H=deg(b,1)
    M,N=deg(a,0)
    L0=a & two(b,1) & ~G
    L1=b & two(a,0) & ~M
    I0=a&H
    I1=b&N
    J0=pc(I0 & (a>>L) & (a>>R) & (a<<L) & (a<<R))
    J1=pc(I1 & (b>>L) & (b>>R) & (b<<L) & (b<<R))
    t0,t1=pc(L0),pc(L1)
    nums=np.zeros(5,np.int64)
    for c,X,Y,A,B,n,m,j,l in (
        (0,L0,L1,I0,I1,t0,t1,J0,J1),
        (1,L1,L0,I1,I0,t1,t0,J1,J0)):
        d=1-c
        pick=np.flatnonzero((n>=4)&(m>=5)&(j<=13)&(l<=14))
        nums[0]+=len(pick)
        if not len(pick):
            continue
        i,y=select(Y[pick],5)
        r=pick[i]
        p=nb(y,d)&K[c][r]
        choices=X[r]&~p
        z=np.flatnonzero((pc(choices)>=4)&(pc(p)==10)&(pc(A[r]&~p)<=13))
        nums[1]+=len(z)
        if not len(z):
            continue
        i,x=select(choices[z],4)
        k=z[i]
        a=r[k]
        q=nb(x,c)&K[d][a]
        nums[2]+=len(x)
        o=np.flatnonzero((pc(q)==8)&(pc(B[a]&~q)<=14))
        if len(o):
            x,y=x[o],y[k[o]]
            nums[4]+=len(o)
            enqueue(c,[K[c][a[o]]^x,K[d][a[o]]^y,x,y])
    return nums


def verify22():
    stat[:] = 0
    counts = np.zeros(5, np.int64)
    processed = 0
    step = 16384
    for block in boards(8, 22):
        use = block[:,hole_free22(*block)].copy()
        for j in range(0,use.shape[1],step):
            counts += all_low(use[:,j:j+step])
        if (processed + use.shape[1])//25000000 > processed//25000000:
            log("progress", processed + use.shape[1], counts.tolist())
        processed += use.shape[1]
    assert processed == 1013274142
    for p in (0,1):
        flush(p)
    assert not any(sizes) and not any(ready) and not any(length) and not any(pending)
    assert not fast_size and not fast_data
    assert stat[8] == stat[72] and stat[66] == counts[-1]
    log("low",8,49,counts.tolist(),stat[66:73].tolist(),stat[:10].tolist())



if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["21"], ["22"]):
        raise ValueError("use 21 or 22")
    controls()
    if sys.argv[1:] == ["22"]:
        verify22()
        log("PASS partial S100a. C<=48 in 8x11 with hole-free K and p(K)=22.")
    else:
        verify()
        log("PASS partial S100a. C<=48 in 8x11 with hole-free K, p(K)=21 and one Q-Q edge.")
```
