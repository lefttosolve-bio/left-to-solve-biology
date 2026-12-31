# Excluding singleton-Q holes in 8 × 10 and 9 × 9 boxes for S100a

**Partial result toward proving that 48 contacts is optimal.** Consider any S100a fold with at least 49 contacts whose hydrophobic sites have a tight 8 × 10 or 9 × 9 bounding box. The complement of those sites cannot have exactly one enclosed lattice site. This excludes the singleton-Q case in both boxes, as well as the case where the only enclosed site is unused.

**What remains open.** This leaves hole-free layouts, other hole patterns and other boxes outside the singleton exclusion. The verifier checks a 48-contact walk. It does not prove that 48 is optimal or improve the global [48, 49] enclosure reported in [#1476](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1476).

For the [square-lattice HP benchmark](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers), C counts nonconsecutive hydrophobic pairs a unit edge apart in an injective walk of the specified sequence. Energy is −C. All adjacency and connectivity here use edges. The box is the tight rectangle of the H sites, counting lattice positions, with short side w and long side h. A hole is a finite edge component of the complement in the infinite lattice. A Q is a P with H immediately before and after it along the chain.

**Additional restriction.** Under the same contact and box hypotheses, put K = H ∪ Q. If its half-perimeter is at most 20, the H31 and H32 exits must be consecutive among the chain exits around the filled K boundary. This also restricts hole-free layouts. Indices start at zero. For the boundary argument the verifier checks that K is connected and H has at most two components for C ≥ 49 in any box.

The proof combines the arguments below with one Python program. The singleton exclusion does not require the component or boundary arguments. No earlier search, log or saved solution list is an input.

## Running the certificate

Use 64-bit Linux with Python 3.12 and NumPy 2.2.6. Leave assertions enabled. The first Python block at the end of this note is the full certificate. The second is an optional audit. In the verifier's opening comment, README.md refers to this note.

From the repository root, extract both blocks into a fresh directory and run only the verifier.

```sh
set -eu
note=notes/hp-2d-square-benchmark-100mers/knewberg-5.md
work=$(mktemp -d)
awk '/^```python$/ {block++; next} /^```$/ {if (block == 1) exit} block == 1' "$note" > "$work/proof.py"
awk '/^```python$/ {block++; next} /^```$/ {if (block == 2) exit} block == 2' "$note" > "$work/audit.py"
cd "$work"
echo "0351301c4646d6887ad5d181dacacc4354ab10a6624bab59cf9f72624cbb1fa3  proof.py" | sha256sum -c -
echo "e4bc2e76012394be62911018b65670c5093cc8acf5bba8e1387e793f720a2398  audit.py" | sha256sum -c -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
timeout 600 python3 -I -u proof.py > proof.out
tail -n 1 proof.out
```

Expect a zero exit status and a final line beginning `PASS partial S100a`. The full replay took 5 minutes 25.69 seconds locally. Timing and memory fields vary by machine.

## Instance and lower bound

The 100 letters in the problem statement are

    PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH

The following 99 unit moves reproduce the 48-contact walk from #472. The function `controls` checks that the walk visits 100 distinct sites and recounts the contacts directly.

    UUUUURURDDLDRRUUUURDDRRULUURRDRRURDDRDLLULLDRDRRDLLDDLULLURRULLLDDLDRRDDRRURRUURDDDRURULURRURULLDLU

## Counting the marked sites

Use zero-based indices. There are 55 H with 28 even and 27 odd indices and 39 consecutive HH bonds. The nine Q indices are 7, 18, 24, 37, 43, 54, 57, 86 and 97. Their 18 H neighbours along the chain are distinct. All other P are called ordinary. Put K = H ∪ Q. Each Q has two H neighbours, so cannot be outside the H box. K and H therefore have the same box.

For a finite set S define p(S) to be half its number of exposed unit sides. If e adjacent pairs lie in S, then p(S) = 2|S| − e. It is also the sum of the row and column run counts. With C nonbonded contacts we have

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

## Excluding a single enclosed cell

Assume there is exactly one enclosed cell t in the complement of H. Every neighbour of t must be H. The ordinary P runs have lengths 6, 5, 4, 2, 11, 2 and 6, so every ordinary P has an ordinary P neighbour. Hence t is unused or Q. Put A = H ∪ {t}. Adding a site with four neighbours reduces half-perimeter by two, so A has 56 cells, the original tight box and p(A) ≤ 20.

Give site (x,y) colour (x+y+phase) mod 2 so chain parity equals colour. Let s_c indicate whether t has colour c and let q_c indicate whether it is also Q. In `singleton` the root requirements are

    number of A cells of colour c = 28 − c + s_c
    number of exterior Q sites of colour c = 4 + c − q_c
    number of interior A cells of colour c ≤ 13 + c + s_c + 2 q_(1−c).

Here an interior site has all four neighbours in the set. To see the last bound, only U, the filled cell, or one of the two arms of a filled Q can be interior. An arm of an exterior Q touches a vacancy of A. Any H next to an ordinary P on the chain does too.

These counts do not require connected H. They also test C above 49, since the perimeter is capped rather than fixed.

### Enumerating A by rows

The function `graph` builds a layered graph of binary rows. The first and last rows must be nonempty. Every intermediate mask is allowed, including zero. Full width is relaxed at this stage. Adding row y below x costs the number of runs of y plus the number of bits in y outside x. Summing from an empty initial row gives the half-perimeter. The table `best` minimizes the remaining cost over all rows with the specified remaining area by backward induction. Infeasible entries have cost at least 60. Negative area differences are discarded.

The search state stores the last row, a pending mask, remaining area and cost allowance, one colour's remaining population, two remaining vacancy demands and two interior capacities. The local colour origin flips every row. A suffix rectangle of area m has at most ceil(m/2) of its local first colour and floor(m/2) of the other.

The root uses 56 cells and the budgets derived above.

* A vacancy with two neighbours among left, right and above immediately meets the Q test. A vacancy with one such neighbour is pending. An occupied site with all three is also pending. When the next row covers a pending position, finalize it as an eligible vacancy or an interior site according to the preceding row bit. The vacancy demands saturate at zero. Until then there must be enough future vacancies plus pending vacancies. No pending site gains a neighbour after the last row. Both demands must have reached zero at the end.
* More precisely, after row y take the remaining rectangle's colour origin at the first site of the **next** row. Let h′ be the A count in the first colour and n′ the total remaining A. This first colour has ceil(m/2) positions and the second has floor(m/2). A pending vacancy in an even column of y can receive its required lower neighbour only from the first colour. Its own colour is the second. Therefore the number of further second-colour vacancies is at most floor(m/2) − (n′ − h′) plus the smaller of h′ and the number of such pending vacancies. The other demand has the swapped bound.
* Each future row except the last has at most four possible interior positions of each colour, since only columns 1 through w − 2 qualify. For each colour reduce its unused interior capacity to at most four times that row count plus the pending interior count of that colour. Larger capacities have identical continuations.

The stored state uses, from the low end, two five-bit interior capacities, two three-bit demands, five bits for one colour population, five for perimeter, six for area and two nine-bit masks. The area never exceeds 56, each population is at most 29 and all accepted counters fit their fields. Infeasible transitions are removed before packing. The signed 16-bit suffix table has sentinel 60 and small row increments. The sign test on the bitwise OR of the feasibility margins rejects exactly when at least one is negative.

### Symmetry and joining halves

A horizontal reflection exchanges colour phases in 8 × 10. Use phase zero, then compare against rotation by 180 degrees. In 9 × 9 all eight square symmetries preserve phase, so test both phases separately. Read the first three rows, with x = 0 the low bit of each row and the top row most significant. Retain the minimum such score among the respective images, keeping all ties. In the square the four transposed comparisons use the first and last three columns in both orientations.

Merge equal states, trim dead transitions backwards, and count paths by addition. Split after floor(h/2) rows. For each joining state sort the suffixes by the state index times 2²⁷ minus the score from the bottom, taking the smaller bottom score when there are two orientations. Scores use at most 27 bits. A right insertion lookup includes exactly the suffixes whose bottom score is at least the top score. Combine the two masks by OR. The first and last rows are nonempty. Full width is checked after this join. Allowing holes in A can only add tests.

The `sides` masks then require both extreme columns to occur. This is necessary since A has the same tight rectangle as H. For the unused-site roots no path survives this test. The program aborts if one ever does.

### Delaying the choice of the enclosed Q

For each remaining A choose just its eight exterior Q sites. They must be vacancies in the box touching at least two A sites. No exterior Q can touch the enclosed cell because that cell already has all four neighbours in A. Thus both neighbours of an exterior degree-two Q are forced arms. These reservations must be distinct and every higher-degree Q must have two unreserved options.

The function `dpack` bounds the number of distinct available arms by the size of the full union, and separately by the size of the degree-two union plus two per higher-degree candidate. It selects the required exterior Q by deleting surplus candidates in increasing bit order. With r deletions left among m available bits, the next deletion has to be among the first m − r + 1. This enumerates every selection. The arm tests are repeated on the chosen sets.

The key saving is to treat all possible interior Q sites of the specified colour as **one domain**. The H mask remains A. The Q mask is the union of the fixed exterior Q sites and eligible interior sites. These two masks can overlap. Ordinary P sites exclude their union, which is exactly K regardless of where t lies. Only the appropriate Q labels can use the extra sites. The H and Q labels together must use all 32 marked sites in each colour exactly once. Since only Q can occupy the eight exterior sites, this forces precisely one Q to take a site inside A. We therefore need no loop branching separately over the filled positions. For the boundary calculation later on, H and Q sites are fixed disjoint sets and the extra counts q_c are zero.

### Saturation and distinct arms

Let J be the sites of A of one colour c without a possible ordinary P exit. An exit requires a free site and a free continuation. Allow all edge exits and any free neighbour that is itself on the boundary or touches another free site. Write F for the arms pinned by degree-two exterior Q and m = 10 − 2c for the arm quota. The count of non-arm sites without an exit is bounded by L = 13 + c + q_c since it can include U and the filled Q. Consequently

    |J| + |F outside J| ≤ L + m.

Equality puts every U and the filled Q of this colour in J. It also forbids any additional arm outside J. This is the `constrained` case in `dense_roles`.

Consider sites in J not supported as exterior arms, calling their set M₀. If there is an enclosed Q on the opposite colour, M₀ has size at most L + 2. At L + 2, the enclosed Q must take both arms from M₀. At L + 1, it must take at least one from there. These requirements prune candidate positions of t. Every candidate must also have two available neighbours outside F respecting the equality condition. The union of the remaining options supplies the possible new arms.

Each high-degree exterior Q must retain two eligible unreserved neighbours. When only two remain, reserve both and reject double reservations. If the possible arm union has size m, all are forced. Remove forced arms from U and R. A site with no arm option and no exit can only be U or the enclosed Q. If that count reaches L, all U positions are confined to these sites. X requires both an arm option and an exit. All these filters allow supersets of the true positions.

The ordinary P runs have lengths 6, 5, 4, 2, 11, 2 and 6. H26, H64, H76 and H9, H15, H31, H89 are three even and four odd R respectively that need a run at least four sites long. So do both even X, H6 and H96. If neither the H nor the first P is on the box boundary then the second P is inside. It is on the boundary or has at least two free neighbours for the first and third P. The longer-exit test imposes this condition.

### Chain checks

The following tests apply to each candidate, retaining supersets of possible label positions. A domain is the set of possible sites for a label. A filter using several labels requires at least that many distinct sites in their union.

* U16 and U88 each lie between an odd R and an odd N. They require two distinct U, two R and two Q reached across the N. One Q must touch a possible X85. The end of a run of at least three U has a U neighbour with at least two U neighbours. Four even N (38,42,44,58), three odd N (19,23,53) and three even R (64,76,82) must touch such ends. Five even N touch U.
* Form the possible sites for each Q from its two chain roles. For example Q43 requires two arms adjacent to long U runs. Q54 and Q57 need the link N55–N56. An arm also in the other arm's domain requires a neighbouring Q with two options for that other arm, as in `opposite`. The three-U links N19–N23 and N38–N42 forbid an immediate reversal between the two internal U-to-U steps. A forced Q site is unavailable to any other Q. All mandatory Q sites must be covered by the labels.
* The two ordinary P between H32 and H35 or H82 and H85 require three non-reversing steps. Try internal steps through free cells. If an intermediate P is outside, both must be outside since an outside cell has at most one inside neighbour. The endpoints are then adjacent on the boundary.
  In the outside case for H32–H35, H32 must have two distinct R neighbours, H31 and H35. The internal case needs no such extra test.
* For the five, four and six ordinary P following H9, H26 and H89, `pp` allows excursions on a second copy of the box boundary. A real excursion projects by clamping both coordinates to the box, giving a boundary walk with possible stationary steps. Exit and return each cost one step. The remaining stationary steps occur an even number of times by parity. Replace each pair with a two-step backtrack on the boundary. Thus the relaxed walk retains every true endpoint.

### Checking the marked assignments

Store (x,y) at bit floor((x + Sy)/2) in a word for its checkerboard colour, using odd stride S = 13 for heights up to nine and 11 otherwise. All box indices are below 128 before division. Indices inside the box are injective within each colour. Physical steps between marked labels use shifts with spare columns between rows. For ordinary P project the entire plane modulo 128. A P at sequence distance r from the nearest marked site lies in the box enlarged by r. Restore all possible outside aliases in this enlargement, even when a bit also represents an occupied site. Shifts across P rotate modulo 64 in the appropriate colour word. Positions before index five are omitted. They can only add constraints.

The word has 32 marked labels of each parity. `initial` demands that every exterior Q site be covered by the domains of the labels of its colour. With a hidden Q, some label must also have interior support and at most one label can lack exterior support. Some of these tests are deliberately repeated after narrowing.

The variable `r82` at first covers all three even R adjacent to long U runs. Its union with the R26 and R32 domains therefore needs at least five sites. Only later is it narrowed specifically for H82.

The initial forward and backward passes require chain support. Later sweeps distinguish four arrival directions and forbid immediate reversal. Within each colour the union of all marked domains must have size 32. A singleton reserves its site. A site supported by only one label forces that label, and two such sites for one label are impossible. After three rounds branch on all bits of a smallest nonsingleton marked domain. Repeat two rounds on descendants. The branch flag distinguishes initial states from descendants. Each branch fixes a new label and the queue is drained before another phase begins. Empty domains cannot extend. In this certificate **any complete marked assignment aborts the verification**, even if its ordinary P segments do not fit. No complete assignment survives.

### Arithmetic and coverage

A row has at most 512 choices. Every transition layer is checked before 32-bit indexing. The partial path expansions are batched, with total expansion checked against 2³¹. Trimming removes only states with no suffix. Prefix and suffix expansion counts from active states therefore cannot exceed the number of full paths. Suffix counts have at most five rows to consider at the join. Path additions use signed 64-bit integers with a check before summing up to 512 terms. The largest root has 232,175,456 paths, and the 27-bit scores combined with 32-bit join indices fit in signed 64 bits. Mask steps use unsigned 64-bit shifts. Set enumeration and perimeter counts use exact integers. The 48-contact control uses integer coordinates exactly representable by complex numbers at these magnitudes. No floating-point estimate is used for pruning.

## Reducing the number of H components in all boxes

Here is the counting argument behind `components`. It treats the component boxes separately. It does not assume that K is connected.

Let k count H components, s the singleton components and b the Q sites with their two chain neighbours in different H components. Define d = C − 49. For a component F write t(F) for the sum of its two tight box dimensions. All rows and columns within this box are occupied since F is connected. Thus e(F) = p(F) − t(F) counts the extra runs. Half-perimeters add across components.

If k ≥ 3, let t₁ through tₖ be the side sums of the individual H boxes in nondecreasing order. Write a(t) = floor(t²/4). Each t is at least two, their sum is at most 22, and at most three can equal two since the only possible singleton labels are 6, 85 and 96.

There cannot be five or more components. At five the maximum total box capacity occurs at (2,2,2,3,13), giving only 47 H sites. Extra components only decrease this maximum. To see this, transfer all available units above the minima to the last entry, using the nondecreasing increments of a(t). Removing one of the extra entries of size three and transferring its three units to the largest can only increase the bound.

Each Q internal to an H component is in that component's box. Each crossing Q has a distinct arm among the first k − 1 components. Put A = sum a(tᵢ) and M = A − a(tₖ). Thus

    A ≥ 55,     64 − A ≤ b ≤ min(9,M).

For reproducibility the table lists **all** integer possibilities at k = 3 and 4 after just these tests. One can obtain it by choosing the first k − 1 entries in increasing order allowing equality, with each entry at most the remaining budget divided by the remaining number of entries. Then increase the last entry through the remaining budget.

| Initial entries | Possible last entry |
|---|---|
| 2, 2, 2 | 16 |
| 2, 2, 3 | 15 |
| 2, 2 | 16, 17, 18 |
| 2, 3 | 16, 17 |
| 2, 4 | 15, 16 |
| 2, 5 | 15 |
| 2, 6 | 14 |
| 2, 7 | 13 |
| 3, 3 | 15, 16 |
| 3, 4 | 15 |
| 3, 5 | 14 |
| 4, 4 | 14 |

This leaves at most two extra runs in total, since sum e(F) ≤ 22 − sum tᵢ.

### Interior and corner counts

For a component F let I count interior cells and T cells with precisely two opposite F neighbours. For a vacancy z of F let c(z) count the two-by-two squares in which z is the only vacancy. First suppose each F separately has connected complement. This permits a hole formed jointly by several components. Then two diagonally opposed cells of F cannot be the only two occupied cells at a vertex. Indeed a simple F path between them closed through the common vertex would separate the other two vacant quadrants.

For e(F) ≤ 2 the sum of c is at least the number of distinct vacancies with at least two F neighbours. Perpendicular neighbours give a corner by the diagonal observation. A deficit requires precisely opposite neighbours, say left and right of (0,0). A connecting path in F has an excursion from row zero to one side, say upwards, returning on the other side of the gap. Row one therefore has a gap too, exhausting both extra runs. An excursion from left to right on row one through higher rows must visit row two on both sides. Row two is an interval, as are the columns. Thus row two contains all three positions over the neighbours and gap, and row one contains both flanking sites. Now c(0,1) ≥ 2, compensating the deficit. No other gap remains.

Use the same letters for counts summed over components and let V be the sum of c with multiplicity. Every Q with both arms in one component uses a distinct such vacancy, so V ≥ 9 − b. Let α = V − (9 − b). The boundary of each component has four more convex than concave corners. A cell with m exposed sides contributes m − 1 convex corners if on the boundary, except that a straight cell contributes one fewer and a singleton one more. The number of concave corners is the sum of c. Consequently

    I = 55 − 2p(H) + 4k + T + V − s
    (27 − I) + T + α + 2d + 4(k − 1) = 3 + s + b.

Here I ≤ 27 because an interior H cannot have P next to it on the chain.

The only case with a possible hole in an individual component is (2,2,16). Indeed, each row and column through a hole requires an extra run. This forces two extra runs, an isolated one-site hole, d = 0 and s = 2. The site cannot be H as all four neighbours are in F. It cannot be ordinary P because every ordinary P has an ordinary P chain neighbour. Put u = 1 if it is Q and zero if empty.

Fill the hole. The filled set has 56 cells, half-perimeter 20 and the same k and s. Each component now has interval rows and columns. The corner identity applies to the filled components. Among the remaining 9 − u Q at least 9 − u − b are internal links. For the new interior count J we have

    56 − 40 + 4k − s + (9 − u − b) ≤ J ≤ 27 + 1 + 2u.

Only the filled cell and its possible two chain neighbours can add to the 27 U candidates. Thus 4k ≤ 3 + 3u + s + b. The two singleton components give b ≤ 2, so the right side is at most ten, a contradiction.

Thus in all cases **s + b ≥ 4(k − 1) − 3 + 2d**. At k = 4 both rows have s + M = 6, below the required nine. At k = 3 this rules out the rows beginning (2,2), (2,3) and (3,3).

Three other rows fail by counting whole HH runs. The first two components together must include at least one arm of every crossing Q. They contain whole runs because consecutive H are adjacent. To cover at least seven Q takes at least nine H and to cover all nine Q takes at least fifteen H. In detail the minimum costs for covering zero through the maximum number of Q in each marked block are as follows.

* Blocks 6–9, 85–89 and 96–99 each give (0,1).
* In 15–26 the H runs have lengths 3,5,2, giving (0,2,5).
* In 35–64 the lengths are 2,5,10,2,7, giving (0,2,2,4,7).
* The two other blocks contain no Q.

These lists come from selecting whole runs and counting incident Q. Adding the costs with a fixed total coverage gives (0,1,2,3,4,5,7,9,12,15). The row (2,7,13) needs b = 9 with room for only 13 H in the first two boxes. Both (3,5,14) and (4,4,14) need at least seven with room for eight.

This leaves (2,4,15), (2,4,16), (2,5,15), (2,6,14) and (3,4,15). Each uses the entire half-perimeter 22 except possibly the first. There s + b ≤ 6, so 5 + 2d ≤ 6 forces d = 0 as well. Hence **three components require C = 49**. In the first case one extra run is necessary. The small components have none, since a connected set in a box of side sum at most four is an interval in every row and column. Thus the sorted **component half-perimeters** in the three-component case reduce to just

    (2,4,16),  (2,5,15),  (2,6,14),  (3,4,15).

### Eliminating the four triples

Call the components in increasing order of t by the names S, B, A. The function `sizes` reproduces the table by integer enumeration through k = 11, the maximum allowed by perimeter. It computes the costs by checking all subsets of whole HH runs. The only extra run among surviving triples is in A when p(A) = 16 and t(A) = 15.

S is a singleton or domino, with size 2 − s. At least 5 − s crossing Q are needed. At most |S| can use S because the arms are distinct. Hence at least **three Q must link B to A**, using three different B sites at distance two from A. At least 9 − |S| vacant sites need two neighbours among A and B.

* `generate` lists shapes in boxes of side sum t with prescribed size and half-perimeter. Consecutive rows must overlap. Each row costs its number of runs minus one, plus the number of columns used earlier, absent in the preceding row and now reopened. For actual connected shapes all columns occur, so the total is exactly e(F). With `a` units left, at most `a` currently closed columns can ever be used again. This gives an upper bound on future area. Both extreme columns must occur. Extra disconnected patterns admitted by these tests are harmless.
* `pairs` tries each of the four triples. The size of B ranges from t(B) − 1 to floor(t(B)²/4), since its first cell accounts for two coordinate values and adding an adjacent cell can add at most one new value. A is fixed up to translation and axis exchange. All rotations and reflections of B are tried. In `attach`, bits represent translations. For each cell offset i, shifting the distance-two set right by i marks the translations putting that cell at distance two. The descending update counts at least three hits on distinct cells. Overlap or adjacency is forbidden. The vacancy counts above and the cap of 27 interiors apply before S is placed.
* A starts at (10,10) in a bitmap of stride 32 and has width at most eight and height at most 15. B spans at most five in either direction. Touching the distance-two set keeps all B coordinates within 4 through 23 horizontally and 4 through 30 vertically. S and the neighbour tests have room on all sides. The colour mask covers 48 rows. Python integers have unbounded precision.
* There are 18,076 surviving pairs, **all with S a singleton**. The program stops on any surviving domino case. A singleton must be H6, H85 or H96, each with a Q neighbour. The other arm lies in A or B. Place S at each distance-two site and check H counts, potential Q counts and interior capacities by colour. Translating, exchanging axes and reflecting the resulting H set while carrying its colour phase leaves 26,708 distinct keys.
* `getq` enumerates Q choices by colour, reserving the two neighbours of every degree-two choice. Their reservations must be distinct. The union of possible arms must be large enough and each higher-degree Q must have two unreserved neighbours. Exactly 328 marked configurations pass.
* `chain` uses ordinary coordinate sets. Restrict labels by type and colour, require a neighbour for a Q arm or ordinary P exit, and when all 27 interior places are filled require every U to be interior. Trace non-reversing walks in both directions from 6 to 99. Ordinary P can visit any unmarked point, even repeatedly. Discard unsupported endpoints, require the union to cover all marked sites, and reserve positions forced by single-label domains. Every actual walk would survive any number of rounds. Within six rounds 194 configurations have no supported path and 134 lose coverage. None survive.

This proves k ≤ 2. The program tests the counts as consistency checks and uses no supplied solution lists.

## Why K is connected

Suppose K is disconnected. Each component contains a whole marked block, hence a consecutive HH pair. Since H has at most two components, there must be exactly two components of each, and each Q joins two sites of the same H component. Thus s = b = 0 in the preceding notation. Each Q lies in the box of its own H component. Let W be the sum of the two component box side sums. Then W ≤ p(H) ≤ 22.

At W ≥ 20 there are at most two extra runs. For hole-free individual H components the corner identity above gives 4(k − 1) ≤ 3, impossible. If a component by itself has a hole, it must be a singleton hole using both extra runs. Again fill it. The filled inequality gives 4k ≤ 3 + 3u ≤ 6, also impossible. This argument allows a hole formed jointly by the two components.

For W ≤ 18 the two boxes have combined area at most 2 + 56 = 58, using side sums at least three and the nondecreasing increments of floor(t²/4). K needs 64 cells. With two and W = 19, having both sums at least four gives only 4 + 56 = 60. Hence the only disconnected case at W ≤ 19 is a two-site component and a 62-site component with box side sum 16.

The smaller component must be exactly the marked block H31–H32. The larger has 31 sites of each parity, includes all nine Q and fits in 7 × 9 or 8 × 8. Its H part has half-perimeter at most 19 since the separated pair costs three. The function `large` tests just this larger component, even allowing the two-site part to be ignored completely.

* Choose the one or two missing sites in its rectangle. Use both colour phases by allowing four or five Q on either colour, and keep the lexicographic minimum missing set up to horizontal and vertical reflection. For the 62-site set G put B = 19 − p(G). Each Q candidate z needs d(z) = degree in G minus two to be nonnegative.
* Removing a Q from the current set costs its current degree minus two in half-perimeter. This is nonnegative because its two H arms remain. The total cost is the sum of d over Q minus the number of adjacent Q pairs. Each such pair uses a spare neighbour at both ends, so the sum of d is at most twice the total cost and thus at most 2B. Choose Q in order of nondecreasing d, tracking both budgets. If the next d times the remaining count exceeds the unused part of 2B, no later choice can work.
* Each time a Q has only two neighbours left, reserve both as H arms. A later deletion of a reserved site is impossible. Check the newly chosen Q and all earlier Q whose available neighbours change, rejecting any shortage or double reservation. Finally require at least 18 distinct potential arms and at most 27 interior H. Neither rectangle has any survivor.

This establishes connectivity without needing another certificate. Consequently w + h ≤ p(K) ≤ 22.

## A boundary restriction that also applies without H holes

Assume p(K) ≤ 20 in either target box. By connectivity the filled set B obtained by adding all holes of K has half-perimeter b ≥ w + h = 18. Adding a hole decreases half-perimeter by the hole's own half-perimeter. A finite set of m sites spans r rows and s columns, so its half-perimeter is at least r + s ≥ ceil(2√m). Call this last bound cost(m), with cost(0) = 0.

Thus at most one site is added to K, and it cannot be ordinary P since an entire run would then have to lie inside it. Every ordinary run is exterior. Draw all edges between lattice neighbours of B. Thicken this connected plane graph slightly, using small disks at vertices and narrow strips along edges, and fill its bounded faces to obtain a disk. Exterior lattice sites have paths to infinity avoiding B. Choose the thickening small enough that the exterior lattice edges avoid the disk and each edge from a marked block to an ordinary P crosses the contour once. We call these crossings ports.

There are 13 ports. Each marked block except the last is a chord of the disk between its two ports. The final block has one port. The H31–H32 chord consists of a single internal edge and the two short terminal portions of the bonds leading to ordinary P. A simple chord separates a disk. No other marked block crosses this chord. Moreover no lattice edge of B between retained sites crosses it, because lattice edges can intersect only at common endpoints and the terminal portions are on edges going outside B.

### Why only five smaller sides need testing

Delete H31 and H32. The two deleted sites share an edge and each has an ordinary P neighbour outside the disk, so there are at most four edges from the pair to retained vertices. Deletion increases half-perimeter by at most 1. The two sides have no retained edge between them. Let n be the lesser number of retained **marked** sites on either side. Then

    cost(n) + cost(62 − n) ≤ b + 1.

For b = 18 this requires n ≤ 2. Every remaining block has at least four sites. Thus n = 0 and the two ports are consecutive. In particular this covers the case B differs from K.

For b = 19 or 20 we have B = K. At b = 19 the permitted numbers in 0 through 31 are 0, 1, 2, 3, 4, 6. At b = 20 they are 0 through 9. The remaining whole blocks have lengths 4, 12, 30, 7, 5 and 4. Consequently only n = 4 at b = 19 and n = 4, 5, 7, 8, 9 at b = 20 could allow nonconsecutive ports. The small side may contain both four-site blocks or a four-site block and the five-site block. These alternatives are included.

Write T for the small side, S for the other side, D for the pair, u = p(T) and z = p(S). The bounds are

    u ≥ cost(n),    z ≥ cost(62 − n),    u + z ≤ b + 1.

Both sides are connected. For a set of m sites, if it is disconnected then its perimeter bound in these units is at least 2 + ceil(2√(m−1)), by separating one component from the rest and using concavity. This exceeds the allowed half-perimeter in each row of the table below. Each side has colour imbalance at most one since T is a whole block or two blocks of which at least one is even, and S has the opposite imbalance.

### Enumerating the sides and the two exits

A connected shape meets every row and column of its tight box. Its box side sum lies between cost(area) and its half-perimeter. In the table, each side has at most one extra run beyond one per row and column. The function `pieces` tries all dimensions with these side sums, bounded by the longest side 10. The function `intervals` enumerates rows using the exact vacant area. It takes either an interval in every row or one row with a positive internal gap. It never reopens a closed column. The transpose covers an extra column run. Consecutive rows must overlap. Allowing extra disconnected candidates in this construction is harmless.

Put the pair horizontally at (0,0) and (1,0). Each side touches the pair by connectivity of K. Thus one of the two pair positions is in the set of neighbours of that side. The program tries every such placement, up to reflections of T through the pair's midpoint in either axis. The identities H31 and H32 are still open. S must avoid both T and its neighbours. The number of edges from D to the sides is exactly u + z + 3 − b, and neither endpoint can have more than two such edges. Check the dimensions of the entire set and balance of its two colours. These are the tests in `pairings`.

In `small_choices`, assign every possible set of whole blocks of total length n to T, walking directly through the sites without reuse. An endpoint with an ordinary P neighbour must have a free exit. The phase is the chain parity at (0,0), so H32 is at (phase,0). For H32 to reach H35 it needs two free P positions, and H31 to H26 needs four. The code allows repetitions in these tests. Both endpoints H35 and H26 are in S because their blocks are too long for T. If either has a unique possible site, protect it from use as Q or as a Q arm. These endpoints have role R.

### Enumerating the remaining Q

No Q on either side can have an arm across the cut or on D. For a Q site let d be its degree in K minus two. Summing d over Q and subtracting the number of adjacent Q pairs gives p(H) − p(K). The exact cost in T is known. With budget a remaining for S, the sum of d in S is at most 2a since each Q–Q contact uses spare degree at both ends.

The function `placements` first selects degree-two Q in S. These force both arms. Exclude choices sharing a forced arm or touching a selected degree-two Q. Each further Q has d at least one, so at most 2a of them can still be needed. Group assignments in T by their number of even Q, retaining the greatest remaining budget as an upper bound until the final check. Require exactly four even Q overall.

Each further choice costs d minus its number of already selected Q neighbours. The cost is nonnegative because the two arms must stay available. Check both the running cost and the sum of the original d values. A remaining sum allowance equal to the number still needed requires degree three at every remaining choice. Check the newly chosen Q and affected neighbours for arm availability. Reserve both arms when only two physical options remain after excluding protected sites and selected Q. Existing reservations must be distinct and cannot be used as Q. Recompute the exact cost before pairing each S choice with the compatible choices on T.

The full H and Q masks then enter the same chain tests as before, with no hidden site. We can forget which two sites were H31 and H32 at this point. This enlarges the possible assignments. No complete marked assignment survives.

| b | n | u | z | 8 × 10 side placements | 9 × 9 side placements | H and Q masks tested |
|---:|---:|---:|---:|---:|---:|---:|
| 19 | 4 | 4 | 16 | 156 | 70 | 53,333 |
| 20 | 4 | 4 | 16 | 569 | 250 | 7,261 |
| 20 | 4 | 4 | 17 | 14,279 | 11,554 | 754,446 |
| 20 | 4 | 5 | 16 | 4,394 | 2,420 | 18,339 |
| 20 | 5 | 5 | 16 | 831 | 359 | 112 |
| 20 | 7 | 6 | 15 | 48 | 0 | 0 |
| 20 | 8 | 6 | 15 | 113 | 12 | 992 |
| 20 | 9 | 6 | 15 | 0 | 0 | 0 |

Thus **H31 and H32 have consecutive ports whenever p(K) ≤ 20 in either box** under the target hypothesis. Adjacency in the cyclic order of ports allows intervening portions of the contour that have no port. This statement does not prescribe a shape for the entire external contour.

### A direct test on a partial layout

There is a useful local consequence even before placing the ordinary P sites. The pair must have **two adjacent free sites along a common side**. For example, put H31 and H32 at (0,0) and (1,0). At least one of the pairs {(0,1),(1,1)} and {(0,−1),(1,−1)} must be disjoint from K.

To see this, take the side of the chord without any other ports and orient it upwards. Every remaining block has a port, so no marked vertex is on that side. At either endpoint, the upward direction either is the ordinary P bond or points into that empty side of the chord. An upward edge to another marked vertex would lie on the empty side and could not cross the chord. This rules out both upper neighbours in K. They are also outside B, since a single filled site would have to be surrounded by K. If the left neighbour of H31 is marked then the exit at H31 must point up as well, because a downward exit would put the left neighbour on the empty side. The right neighbour of H32 has the corresponding implication.

In a search one can therefore reject any prospective horizontal pair with at least one marked neighbour above and at least one below, and use the rotated test on vertical pairs. This consequence requires the same hypotheses as the boundary result. It is available for future pruning and is not assumed in the enumeration that proves it.

## Replay totals

The rows below use a Q in the unique hole. The phase is the colour at the origin, and the hole colour is the parity of its Q label. Counts are search records at each stage. The exterior Q column counts selections surviving the arm tests. Such a choice handles all possible hidden sites of the specified colour together. Descendants are branches examined in addition to the initial directional sweeps.

| H box | Phase | Hole colour | Row paths | Tight after symmetry | Exterior Q choices | Entering sweeps | Descendants |
|---|---:|---:|---:|---:|---:|---:|---:|
| 8 × 10 | 0 | 0 | 61,834,264 | 28,507,182 | 22,816,314 | 2,107,046 | 393,824 |
| 8 × 10 | 0 | 1 | 146,160,951 | 67,469,476 | 50,052,878 | 1,306,288 | 585,902 |
| 9 × 9 | 0 | 0 | 99,034,462 | 10,255,907 | 8,539,286 | 732,310 | 115,325 |
| 9 × 9 | 0 | 1 | 232,175,456 | 24,165,610 | 18,661,895 | 448,445 | 175,313 |
| 9 × 9 | 1 | 0 | 98,966,434 | 10,237,955 | 8,613,485 | 686,286 | 131,797 |
| 9 × 9 | 1 | 1 | 232,175,456 | 24,165,610 | 18,661,895 | 401,926 | 160,087 |
| **Total** | | | **870,347,023** | **164,801,740** | **127,345,753** | **5,682,301** | **1,562,248** |

There were zero complete marked assignments. The six additional unused-site roots have 130,508 paths in total before symmetry and the tight-width check, and zero after. The boundary search generates 20,390 placements in 8 × 10 and 14,665 in 9 × 9. It tests 834,483 H and Q masks across both boxes with zero complete assignments. These counts allow repeated shapes and ties. For example the 226 placements for b = 19 include reflected copies.

In `proof.out` a `root` line records width, phase, hole colour, occupancy and path count. On the matching `done` line the first two entries in the first list count tight layouts and exterior choices. The last two entries in the second list count initial and descendant searches. Every root, including the unused cases, must complete. The `split cases` lines give (n,u,z,b), placement counts by width and the mask count. The `split checked` lines break that count down by width and phase after normalising the box.

### Timed replay and cross-checks

The single-file replay passed in **5 minutes 25.69 seconds** wall time. It reported 325.58 CPU seconds and 557,224 KiB peak Python resident memory. It ran on one pinned logical CPU of an AMD Ryzen 7 255, under a 2 GiB virtual memory limit and an external 600-second timeout. Python 3.12.16 and NumPy 2.2.6 ran offline in a Linux sandbox with the program mounted read-only. The SHA-256 digest was checked before and after. These measurements apply only to the partial claims here.

To run the optional checks in the same working directory after the replay, use the following command. The audit imports `proof.py` and reads the fresh `proof.out` to check coverage and counts.

```sh
python3 audit.py
```

* On 4 × 4, 5 × 4 and 5 × 5 grids the sets of row paths match direct enumeration, with 3,238, 876 and 1,152 cases. Separate tests check the plane steps and compare synthetic joins with explicit comparisons of all orientations.
* The known 48-contact walk and four other self-avoiding walks with a singleton Q at index 57, 54, 43 or 86 survive the applicable arm and chain checks. These four examples cover both phases and both Q colours. Direct subset enumeration reproduces the exterior Q choices by colour on all five walks. With the correct marked assignments fixed, each walk triggers the intended stop on a surviving assignment. These examples exercise the filters independently of the perimeter target.
* Direct enumeration of the small sides found 106 connected shapes across the tested dimensions and perimeters. All were generated. For 24 sample side placements a slower routine chose individual pairs of arms in S. All 258 resulting choices of phase and Q sites were in the search.
* For comparison, `cut_orders` uses a separate insertion search over 18,689 noncrossing orders. Of the 971 passing the optional pocket and region filters at ceiling 20, 887 satisfy the new H31–H32 restriction. These figures count cyclic orders, and a given order can correspond to many layouts. Neither proof relies on the optional filters or these figures.

The audit took 6.07 seconds separately and ended with `PASS supplementary checks`. These are development checks by the same author. Independent review is welcome, particularly of the use of overlapping H and Q domains and the boundary separation argument.

## Credits and scope

Prepared with Codex, GPT-6. The 48-contact control comes from [mrcoven94, #472](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472). The layout and walk tests build on [knewberg-1](https://github.com/knewberg/left-to-solve-biology/blob/b80f825b002890450998450d374f65cf207bc36f/notes/hp-2d-square-benchmark-100mers/knewberg-1.md), [knewberg-2](https://github.com/knewberg/left-to-solve-biology/blob/3ade441ce4ca5727e236f223e578cebcdb68e313/notes/hp-2d-square-benchmark-100mers/knewberg-2.md), [knewberg-3](https://github.com/knewberg/left-to-solve-biology/blob/ea665b7d2c7dc119b8317372d5a36663e19e9e4e/notes/hp-2d-square-benchmark-100mers/knewberg-3.md), the row and component work in [Moishepinto, #1344](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1344), [bigdog69-lab, #921](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/921), the [48 to 49 enclosure, #1476](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1476), the [dense-box work, #1482](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1482) and desk notes 20968, 22993, 23176, 23183 and 23204. The full native searches reported by [bigdog69-lab, #775](https://github.com/lefttosolve-bio/left-to-solve-biology/issues/775#issuecomment-7731185533) and [Magicalliuning, #1490](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1490) are prior work outside this replay. No optimality claim, new global interval or independent sign-off is made here.

## Python certificate (`proof.py`)

```python
"""S100a partial proof for 8 x 10 and 9 x 9 at 49 or more contacts.
Exclude singleton holes and prove an order restriction for H31 and H32.
See README.md for the statement and soundness arguments.
Python 3.12 with NumPy 2.2.6. Witness from mrcoven94 (#472).
"""

from functools import lru_cache
from itertools import combinations, product
from collections import Counter
from math import isqrt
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


@lru_cache(maxsize=1)
def tables(w, height):
    F = (1 << w) - 1
    V = np.arange(F + 1, dtype=np.int32)
    pop = pc(V).astype(np.int32)
    ev = pop[V & 0x555]
    size = pop
    x = V[:, None]
    y = V[None, :]
    left = (y << 1) & F
    right = y >> 1
    d = pop[y & ~left] + pop[y & ~x]
    ready = ~y & ((left & right) | ((left | right) & x))
    pend = (y & left & right & x) | (~(y | ready) & (left | right | x))
    # Minimum suffix cost ignoring colours
    best = np.full((height + 1, len(V), 60), 60, np.int16)
    best[0, :, 0] = 0
    m = np.arange(60)[None, :] - size[:, None]
    for r in range(1, height + 1):
        B = best[r - 1, x, m].copy()
        B[m < 0] = 60
        if r == 1:
            B[0] = 60
        best[r] = np.min(d[:, :, None].astype(np.int16) + B[None, :, :], axis=1)

    return V, pop, ev, d, ready, pend, best


def graph(w, height, cap, ncells, ne, a, z, ie, io):
    V, pop, ev, d, ready, pend, best = tables(w, height)
    size = pop

    def code(x, t, m, d, h, b, c, i, j):
        return (
            (
                (
                    ((((x.astype(np.int64) * 512 + t) * 64 + m) * 32 + d) * 32 + h) * 8
                    + b
                )
                * 8
                + c
            )
            * 32
            + i
        ) * 32 + j

    current = np.array([code(np.int64(0), 0, ncells, cap, ne, a, z, ie, io)])
    dag = []
    for r in range(height, 0, -1):
        j = (current & 31).astype(np.int32)
        i = ((current >> 5) & 31).astype(np.int32)
        c = ((current >> 10) & 7).astype(np.int32)
        b = ((current >> 13) & 7).astype(np.int32)
        h = ((current >> 16) & 31).astype(np.int32)
        budget = ((current >> 21) & 31).astype(np.int32)
        m = ((current >> 26) & 63).astype(np.int32)
        t = ((current >> 32) & 511).astype(np.int32)
        x = (current >> 41).astype(np.int32)
        v, u = np.unique(x * 2048 + m * 32 + budget, return_inverse=True)
        a = v >> 11
        z = (v >> 5) & 63
        mm = z[:, None] - size
        e = d[a] + best[r - 1, V, mm]
        ok = (mm >= 0) & (e <= (v & 31)[:, None])
        if r == 1 or r == height:
            ok[:, 0] = False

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
            z = t[f] & y & xx
            e = t[f] & y & ~xx
            I = i[f] - pop[z] + ev[z]
            J = j[f] - ev[z]
            l = ready[xx, y]
            B = np.maximum(0, b[f] - ev[l] - pop[e] + ev[e])
            C = np.maximum(0, c[f] - pop[l] + ev[l] - ev[e])
            tt = pend[xx, y]
            area = (r - 1) * w
            pending = tt & ~y
            ub = area // 2 - (nn - hh) + np.minimum(ev[pending], hh)
            uc = (area + 1) // 2 - hh + np.minimum(pop[pending] - ev[pending], nn - hh)
            ok = np.flatnonzero(
                (
                    (
                        I
                        | J
                        | hh
                        | (nn - hh)
                        | ((area + 1) // 2 - hh)
                        | (area // 2 - (nn - hh))
                        | (ub - B)
                        | (uc - C)
                    )
                    >= 0
                )
            )
            mid = tt & y
            I = np.minimum(I, ev[mid] + 4 * max(0, r - 2))
            J = np.minimum(J, pop[mid] - ev[mid] + 4 * max(0, r - 2))
            ii.append(f[ok])
            jj.append(
                code(y[ok], tt[ok], nn[ok], D[ok], hh[ok], C[ok], B[ok], J[ok], I[ok])
            )
        del x, t, m, budget, h, b, c, i, j, locs, u, off, choices, n, mm, current
        assert sum(map(len, jj)) < 2**31
        zs = np.concatenate(jj)
        if not len(zs):
            return None, np.array([0])
        del jj
        perm = np.argsort(zs, kind="stable").astype(np.int32)
        zs = zs[perm]
        split = np.r_[True, zs[1:] != zs[:-1]]
        current = zs[split]
        child = np.empty(len(perm), np.int32)
        child[perm] = split.cumsum(dtype=np.int32) - 1
        del perm, split, zs
        dag.append((np.concatenate(ii), child, (current >> 41).astype(np.int32)))
        del ii, child
    result = []
    ids = np.where(((current >> 10) & 63) == 0, 0, -1).astype(np.int32)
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


def layouts(w, g, p):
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
    if w == 9:
        j = np.flatnonzero(
            top <= sum((rev[(top >> (w * y)) & F] << (w * y)) for y in range(3))
        )
        ix, a, b, t, top = [v[j] for v in (ix, a, b, t, top)]
    count = np.ones(1, np.int64)
    for o, d, z, r in g[cut:][::-1]:
        count = np.add.reduceat(count[z], o)
    assert count.max() <= 2000000 and len(ix) < 2**31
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
        if w == 9:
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
            if w == 9:
                # all transposed orientations of the top three rows
                top3 = top[i]
                tl = t[i]
                bl = z[k]
                ok = True
                for c0 in (0, 8):
                    u = np.zeros(len(i), np.int64)
                    for s0 in range(3):
                        x = c0 + s0 * (1 if c0 == 0 else -1)
                        line = sum(
                            ((v0 >> (x + w * y)) & U(1)) << (y + off)
                            for v0, m, off in ((tl, cut, h - cut), (bl, h - cut, 0))
                            for y in range(m)
                        )
                        u = (u << w) | line.astype(np.int64)
                    ok &= (top3 <= u) & (
                        top3
                        <= sum((rev[(u >> (w * y)) & F] << (w * y)) for y in range(3))
                    )
                i, k = i[ok], k[ok]
            yield a[i] | c[k], b[i] | d[k]


def dpack(p, a, b, need=(4, 5)):
    h = [a, b]
    Z = [two(b, p ^ 1) & ~a & box[p], two(a, p) & ~b & box[p ^ 1]]
    ok = True
    for c in (0, 1):
        k = p ^ c
        q = Z[c]
        g = h[1 - c]
        t = deg(g, k ^ 1)[0]
        ok = (
            ok
            & (pc(g & nb(q, k)) >= 2 * need[c])
            & (pc(g & nb(q & ~t, k)) + 2 * pc(q & t) >= 2 * need[c])
        )
    ix = np.flatnonzero(ok)
    pack = [v[ix] for v in h + Z]
    # Choose complete Q subsets by deleting surplus candidates in increasing order.
    for c in (0, 1):
        k = p ^ c
        g = pack[1 - c]
        t = deg(g, k ^ 1)[0]
        q = pack[2 + c]
        assert (pc(q) >= need[c]).all()
        n = pc(q) - (need[c])
        kept = np.arange(len(g))
        mask = q
        while n.any():
            active = n != 0
            count = np.where(active, pc(mask) - n + 1, 1).astype(np.int32)
            r, f = expand(count)
            low = np.where(active, mask, U(0))
            deleted = []
            remaining = []
            for j in range(need[c] + 1):
                ch = low & -low
                low = low ^ ch
                deleted.append(ch)
                remaining.append(low)
            q = q[r] ^ np.stack(deleted)[f, r]
            mask = np.stack(remaining)[f, r]
            kept = kept[r]
            n = np.maximum(n[r], 1) - 1
        g = g[kept]
        lo = q & ~t[kept]
        forced = g & nb(lo, k)
        ok = (
            (pc(forced) == 2 * pc(lo))
            & (pc(g & nb(q, k)) >= 2 * need[c])
            & ((q & ~lo & ~two(g & ~forced, 1 - k)) == 0)
        )
        ix = np.flatnonzero(ok)
        pack = [v[kept[ix]] for v in pack]
        pack[2 + c] = q[ix]
    return pack


def dense_roles(p, pack):
    large = []
    a = []
    b = []
    n = []
    e = []
    ok = np.ones(len(pack[0]), bool)
    gap = [box[p ^ c] & ~(pack[c] | pack[c + 2]) for c in (0, 1)]
    for c in (0, 1):
        k = p ^ c
        h = pack[c]
        q = pack[3 - c] & ~pack[1 - c]
        hidden = pack[3 - c] & pack[1 - c]
        reserve = 13 + c + enclosed[c]
        possible = h & nb(q, k ^ 1)
        high = q & deg(h, k)[0]
        f = h & nb(q ^ high, k ^ 1)
        pp = gap[1 - c] & (edge[1 - k] | nb(gap[c], k))
        out = h & (edge[k] | nb(pp, 1 - k))
        # Every H with no exit is U or a Q arm. Degree-two Q consume
        # pinned arms. If the remaining inside demand is tight, each
        # flexible arm must be inside and all U must be inside too.
        count = 10 - 2 * c
        excess = pc(h & ~out).astype(np.int16) + pc(f & out) - count
        ok &= excess <= reserve
        constrained = excess == reserve
        possible &= np.where(constrained, ~out | f, U(2**64 - 1))
        if enclosed[1 - c]:
            extra = 2 * enclosed[1 - c]
            available = h & ~f & np.where(constrained, ~out, U(2**64 - 1))
            hidden = hidden & two(available, k)
            must = h & ~(out | possible)
            nmiss = pc(must)
            ok &= nmiss <= reserve + extra
            hidden &= np.where(
                nmiss >= reserve + extra,
                two(must, k),
                np.where(nmiss >= reserve + extra - 1, nb(must, k), U(2**64 - 1)),
            )
            ok &= pc(hidden) >= enclosed[1 - c]
            pack[3 - c] = q | hidden
            possible |= available & nb(hidden, k ^ 1)
        rest = possible & ~f
        ok &= (pc(possible) >= count) & ((high & ~two(rest, k)) == 0)
        pin = high & ~deg(rest, k)[0]
        forced = rest & nb(pin, k ^ 1)
        ok &= pc(forced) == 2 * pc(pin)
        fixed = np.where(pc(possible) == count, possible, f | forced)
        R = out & ~fixed
        i = h & ~(out | possible)
        ok &= pc(i) <= reserve
        pp2 = gap[c] & (edge[k] | two(gap[1 - c], 1 - k))
        pp1 = gap[1 - c] & (edge[1 - k] | nb(pp2, k))
        longer = edge[k] | nb(pp1, 1 - k)
        large.append(R & longer)
        X = out & possible
        if not c:
            X &= longer
        ok &= pc(large[-1]) >= 3 + c
        a.append(
            np.where(
                pc(i) == reserve,
                i,
                h & ~fixed & np.where(constrained, ~out, U(2**64 - 1)),
            )
        )
        b.append(R)
        n.append(possible)
        e.append(X)
        ok &= (pc(R) >= 5) & (pc(X) >= 2 - c) & (pc(R | X) >= 7 - c)
    return (a, b, n, e, large), ok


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
    assert not (f == 128).any(), "unresolved marked assignment"
    assert depth <= 1
    rows, k = expand(f.astype(np.int32))
    B = take(D, rows)
    A = Z[:, rows]
    best = Z[pick, ii]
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
    a, b, d, e = dirs(z, p)
    a, b, d, e = turn(a & v, b & v, d & v, e & v, 1 - p)
    a, b, d, e = turn(a & w, b & w, d & w, e & w, p)
    return a | b | d | e


def bridge(z, p, v, w):
    return three(z, p, v, w) | (nb(z & edge[p], p) & edge[1 - p])


def initial(p, pack):
    q = 1 - p
    roles, yes = dense_roles(p, pack)
    he, ho, x, y = pack
    (ue, uo), (re, ro), (ne, no), (xe, xo), (re4, ro4) = roles
    stat[66] += len(he)
    # The two R-U-N triples must involve different Q sites.
    nr0 = nb(ro4, q)
    m = ue & nr0 & nb(no, q)
    near = nb(m, p)
    nr = no & near
    arm = x & nb(nr, q)
    v = (
        yes
        & (pc(m) >= 2)
        & (pc(ro4 & near) >= 2)
        & (pc(arm) >= 2)
        & ((arm & nb(xo, q)) != 0)
    )
    k = np.flatnonzero(v)
    stat[67] += len(k)
    if not len(k):
        return None
    he, ho, x, y, ue, uo, re, ro, ne, no, xe, xo, nr, nr0, m = (
        z[k] for z in (he, ho, x, y, ue, uo, re, ro, ne, no, xe, xo, nr, nr0, m)
    )
    re4 = re4[k]
    ro4 = ro4[k]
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
    z18 = x & nb(lo3, q) & nb(nr, q)
    z24 = x & nb(lo3, q) & nb(b, q)
    z86 = x & both(h85, nr, q)
    z54 = x & nb(lo3, q) & nb(no & nb(ne, p), q)
    z7 = y & both(xe, a, p)
    z37 = y & nb(le3, p) & nb(n36, p)
    z43 = y & two(le3, p)
    z57 = y & nb(le3, p) & nb(ne & nb(no, q), p)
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
        if enclosed[0]:
            covered &= pc(e & he) >= enclosed[0]
        if enclosed[1]:
            covered &= pc(o & ho) >= enclosed[1]
        return covered

    # Count Q labels with no support among mandatory exterior sites.
    for c, labels in enumerate(([z18, z24, z86, z54], [z7, z37, z43, z57, z97])):
        if enclosed[c]:
            available = ~(he if c == 0 else ho)
            ok &= (
                sum(((a & available) == 0).astype(np.int8) for a in labels)
                <= enclosed[c]
            )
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
    re4 = re4[kk]
    ro4 = ro4[kk]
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
    for i in range(5, 100):
        if i not in M:
            c = i & 1
            r = min(abs(i - j) for j in M)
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


def main_solve(p, data):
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


enclosed = (0, 0)


def singleton(w, phase, c, occupied):
    """Fill the unique hole of colour c. An occupied hole is a Q."""
    global enclosed
    height = 18 - w
    init(w, height)
    stat[:] = 0
    added = (1 - c, c)
    enclosed = added if occupied else (0, 0)
    need = [4 + j - enclosed[j] for j in (0, 1)]
    cap = [13 + j + added[j] + 2 * enclosed[1 - j] for j in (0, 1)]
    g, n = graph(
        w,
        height,
        20,
        56,
        28 - phase + added[phase],
        need[phase],
        need[1 - phase],
        cap[phase],
        cap[1 - phase],
    )
    log("root", w, phase, c, int(occupied), int(n[0]))
    if not n[0]:
        return
    sides = [
        [
            U(
                sum(
                    1 << ((x + y * S) // 2)
                    for y in range(height)
                    if (x + y + phase) % 2 == j
                )
            )
            for j in (0, 1)
        ]
        for x in (0, w - 1)
    ]
    buf = []
    staged = []
    size = total = 0

    def flush():
        nonlocal size
        if size:
            data = [np.concatenate(x) for x in zip(*buf)]
            for j in range(0, size, 8192):
                main_solve(phase, [a[j : j + 8192] for a in data])
            size = 0
            buf.clear()

    def test():
        nonlocal total, size
        if total:
            data = [np.concatenate(x) for x in zip(*staged)]
            staged.clear()
            for j in range(0, total, 16384):
                stage = initial(phase, [a[j : j + 16384] for a in data])
                if stage and len(stage[0]):
                    buf.append(stage)
                    size += len(stage[0])
                    if size >= 12000:
                        flush()
            total = 0

    for a, b in layouts(w, g, phase):
        keep = np.flatnonzero(
            (((a & sides[0][0]) | (b & sides[0][1])) != 0)
            & (((a & sides[1][0]) | (b & sides[1][1])) != 0)
        )
        if not len(keep):
            continue
        assert occupied, "unused singleton layout to check"
        stat[63] += len(keep)
        pack = dpack(phase, a[keep], b[keep], need)
        stat[64] += len(pack[0])
        if len(pack[0]):
            pack[2 + c] |= pack[c] & deg(pack[1 - c], phase ^ (1 - c))[1]
            staged.append(pack)
            total += len(pack[0])
            if total >= 30000:
                test()
    test()
    flush()
    drain(phase)
    log("done", w, phase, c, int(occupied), stat[63:73].tolist(), stat[:10].tolist())


def drain(phase):
    collect(None, phase, 0)
    while length[1]:
        collect(None, phase, 1)
    assert not any(length) and not any(pending) and stat[8] == stat[72]


def components():
    import functools, itertools

    WORD = "PPPPPPHPHHPPPPPHHHPHHHHHPHHPPPPHHPPHHPHHHHHPHHHHHHHHHHPHHPHHHHHHHPPPPPPPPPPPHHHHHHHPPHPHHHPPPPPPHPHH"
    assert WORD == SEQ
    H = [i for i, c in enumerate(WORD) if c == "H"]
    Q = [i for i in range(1, 99) if WORD[i - 1 : i + 2] == "HPH"]
    M = sorted(H + Q)

    def adjacent(z):
        x, y = z
        return {(x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)}

    assert len(WORD) == 100 and len(H) == 55 and len(Q) == 9
    assert len({q + j for q in Q for j in [-1, 1]}) == 18
    assert [i for i in H if i - 1 not in H and i + 1 not in H] == [6, 85, 96]
    U = [i for i in H if i - 1 in H and (i + 1 in H or i == 99)]
    for a, b in [(H, [28, 27]), (Q, [4, 5]), (U, [13, 14])]:
        assert [sum(i % 2 == j for i in a) for j in range(2)] == b

    def sizes():
        # Count the minimum cost in complete HH runs to cover j Q sites.
        runs = []
        for i in H:
            if i - 1 not in H:
                runs.append([])
            runs[-1].append(i)
        costs = [55] * 10
        for mask in range(1 << len(runs)):
            chosen = {i for j, t in enumerate(runs) if mask >> j & 1 for i in t}
            cover = sum(i - 1 in chosen or i + 1 in chosen for i in Q)
            for j in range(cover + 1):
                costs[j] = min(costs[j], len(chosen))
        assert costs == [0, 1, 2, 3, 4, 5, 7, 9, 12, 15]
        table = []
        left = []

        def grow(ts, n):
            if n == 0:
                a = [x * x // 4 for x in ts]
                b = min(9, sum(a[:-1]))
                if sum(a) + b < 64:
                    return
                table.append(ts)
                if b + ts.count(2) < 4 * (len(ts) - 1) - 3 or costs[
                    max(0, 64 - sum(a))
                ] > sum(a[:-1]):
                    return
                left.append(ts)
                return
            for t in range(ts[-1] if ts else 2, (22 - sum(ts)) // n + 1):
                if t == 2 and ts.count(2) == 3:
                    continue
                grow(ts + (t,), n - 1)

        for k in range(3, 12):
            grow((), k)
        assert len(table) == 17 and left == [
            (2, 4, 15),
            (2, 4, 16),
            (2, 5, 15),
            (2, 6, 14),
            (3, 4, 15),
        ]
        return costs, table

    P = int.bit_count
    s = 32

    def nbr(x):
        return (x << 1) | (x >> 1) | (x << s) | (x >> s)

    def bits(x):
        while x:
            yield x & -x
            x &= x - 1

    def two(x):
        a, b, c, d = x << 1, x >> 1, x << s, x >> s
        return (a & b) | (c & d) | ((a | b) & (c | d))

    def inn(x):
        return x & (x << 1) & (x >> 1) & (x << s) & (x >> s)

    def generate(w, h, n, p):
        # rows all occupied, extremal columns used, consecutive rows overlap
        F = (1 << w) - 1
        e = p - w - h
        pop = [P(m) for m in range(F + 1)]
        rows = [y for y in range(1, F + 1) if P(y & ~(2 * y)) <= 1 + e]

        @functools.lru_cache(None)
        def valid(x, forbid, k):
            v = []
            for y in rows:
                if x and not x & y:
                    continue
                # Each reopened column or additional row run costs one.
                a = k + 1 - P(y & ~(2 * y)) - P(y & forbid)
                if a < 0:
                    continue
                v.append((y, (forbid | x) & ~y, a, pop[y]))
            return v

        def rec(x, f, k, r, m, H):
            if not r:
                if m == k == 0 and ((x | f) & (1 | (1 << (w - 1)))) == (
                    1 | (1 << (w - 1))
                ):
                    yield H
                return
            for y, ff, a, c in valid(x, f, k):
                # Previously used columns absent here must pay to reopen.
                if m - c < r - 1 or m - c > (w - max(0, pop[ff] - a)) * (r - 1):
                    continue

                yield from rec(y, ff, a, r - 1, m - c, (H << s) | y)

        yield from rec(0, 0, e, h, n, 0)

    def shape(n, p, t=None):
        if t is None:
            t = p
        for w in range(1, t // 2 + 1):
            if w * (t - w) < n:
                continue
            yield from generate(w, t - w, n, p)

    def orientations(z):
        L = [divmod(i.bit_length() - 1, s) for i in bits(z)]
        a = max(x for x, y in L)
        b = max(y for x, y in L)
        for j in range(8):
            U = [(x if j & 1 else a - x, y if j & 2 else b - y) for x, y in L]
            yield tuple(sorted((x * s + y if j & 4 else y * s + x) for x, y in U))

    def brow(n, p):
        return {r for z in shape(n, p) for r in orientations(z)}

    def attach(A, Bforms, k):
        zone = nbr(A) | A
        reach = nbr(zone) & ~zone
        for form in Bforms:
            # Bits represent translations of this oriented B.
            # layer[j] demands at least j B cells at distance two.
            start = ~0
            layer = [~0] + [0] * k
            for i in form:
                start &= ~(zone >> i)
                u = reach >> i
                for j in range(k, 0, -1):
                    layer[j] |= layer[j - 1] & u
            mask = sum(1 << i for i in form)
            for j in bits(start & layer[k]):
                yield mask * j

    def pairs():
        for small, pB, pA in [(1, 4, 16), (1, 5, 15), (1, 6, 14), (2, 4, 15)]:
            for nB in range(pB - 1, pB * pB // 4 + 1):
                nA = 55 - small - nB
                forms = brow(nB, pB)
                for t in [15, 16] if pA == 16 else [pA]:
                    for a in shape(nA, pA, t):
                        A = a << (10 * s + 10)
                        if P(inn(A)) > 27:
                            continue
                        for B in attach(A, forms, 3):
                            h = A | B
                            if P(inn(h)) > 27:
                                continue
                            Q = two(h) & ~h
                            if P(Q) < 9 - small:
                                continue
                            if P(Q & nbr(A) & nbr(B)) < 3:
                                continue
                            yield small, pB, A, B

    color = sum(1 << i for i in range(s * 48) if (i % s + i // s) % 2 == 0)

    def singles(count):
        for small, pB, A, B in pairs():
            count[small, pB, P(B)] += 1
            assert small == 1, "domino case needs further checking"
            h = A | B
            layer = h | nbr(h)
            for x in bits(nbr(layer) & ~layer):
                H = h | x
                n = P(H & color)
                if n not in (27, 28):
                    continue
                q = two(H) & ~H
                e = color if n == 28 else ~color
                if (
                    P(q & e) < 4
                    or P(q & ~e) < 5
                    or P(inn(H) & e) > 13
                    or P(inn(H) & ~e) > 14
                ):
                    continue
                yield H, n

    def norm(h, n):
        # Normalize by translation, axis exchange and reflections. Keep
        # p, the checkerboard phase for even sequence indices.
        pts = [divmod(i.bit_length() - 1, s) for i in bits(h)]
        a, b = [min(t) for t in zip(*pts)]
        w, v = [max(t) + 1 - min(t) for t in zip(*pts)]
        p = (a + b + (n == 27)) % 2
        z = [(x - a, y - b) for x, y in pts]
        if w > v:
            z = [(y, x) for x, y in z]
            w, v = v, w
        return min(
            (
                w,
                v,
                p ^ (i * (w - 1) % 2) ^ (j * (v - 1) % 2),
                sum(
                    1 << ((w - 1 - x if i else x) + w * (v - 1 - y if j else y))
                    for x, y in z
                ),
            )
            for i, j in itertools.product((0, 1), repeat=2)
        )

    def getq(H, e):
        Q = two(H) & ~H
        hi = ((H << 1) & (H >> 1) & ((H << s) | (H >> s))) | (
            (H << s) & (H >> s) & ((H << 1) | (H >> 1))
        )

        # Degree-two Q reserve both neighbours. Others need two free arms.
        def take(X, n):
            for group in itertools.combinations(bits(X), n):
                q = sum(group)
                lo = q & ~hi
                f = H & nbr(lo)
                if (
                    P(f) == 2 * P(lo)
                    and P(H & nbr(q)) >= 2 * n
                    and not (q & hi & ~two(H & ~f))
                ):
                    yield q

        for a, b in itertools.product(take(Q & e, 4), take(Q & ~e, 5)):
            yield a | b

    def chain(h, q, e):
        def coords(z):
            return {divmod(i.bit_length() - 1, s) for i in bits(z)}

        sites = coords(h | q)
        live = {}
        for i in M:
            base = q if i in Q else h
            even = e if i % 2 == 0 else ~e
            base &= even
            if i in H:
                if i - 1 in Q or i + 1 in Q:
                    base &= nbr(q)
                if i - 1 not in M or (i < 99 and i + 1 not in M):
                    base &= nbr(~(h | q))
                if i - 1 in H and (i + 1 in H or i == 99) and P(inn(h)) == 27:
                    base &= inn(h)
            live[i] = coords(base)

        # Relax to non-reversing walks. Ordinary P may revisit free
        # sites but cannot cross H or Q. Ignore the prefix before H6.
        def passit(D):
            for _ in range(6):
                for seq in [M, M[::-1]]:
                    start, end = seq[0], seq[-1]
                    d = 1 if start < end else -1
                    ways = {(None, x) for x in D[start]}
                    for i in range(start + d, end + d, d):
                        ways = {
                            (x, y)
                            for old, x in ways
                            for y in adjacent(x)
                            if y != old and (y in D[i] if i in D else y not in sites)
                        }
                        if not ways:
                            return 0
                        if i in D:
                            D[i] = {x for old, x in ways}
                if sites != set().union(*D.values()):
                    return 1
                fixed = set()
                for a in M:
                    if len(D[a]) == 1:
                        if fixed & D[a]:
                            return 2
                        fixed |= D[a]
                for a in M:
                    if len(D[a]) > 1:
                        D[a] -= fixed
                        if not D[a]:
                            return 3
            return 4

        return passit(live)

    def main():
        costs, table = sizes()
        print("HH costs", costs)
        print("component side sums", table)
        pairs = Counter()
        layouts = sorted(set(norm(*a) for a in singles(pairs)))
        print("A,B by size of S, half-perimeter of B, size of B", sorted(pairs.items()))
        print("H layouts", len(layouts))
        outcomes = Counter()
        for w, h, p, z in layouts:
            assert 2 + w + 1 < s and 2 + h + 1 < 48
            Hmask = sum(
                1 << ((i // w + 2) * s + (i % w) + 2)
                for i in range(w * h)
                if (z >> i) & 1
            )
            e = color if not p else ~color
            assert P(Hmask) == 55 and P(Hmask & e) == 28
            for q in getq(Hmask, e):
                assert P(q) == 9 and P(q & e) == 4
                result = chain(Hmask, q, e)
                assert result != 4, ("unresolved", w, h, p, z, q)
                outcomes[result] += 1
        print("rejection reasons", sorted(outcomes.items()))
        assert sum(pairs.values()) == 18076 and len(layouts) == 26708
        assert outcomes == {0: 194, 1: 134}
        print("Component enumeration complete")

    main()


def adjacent(t):
    x, y = t
    return {(x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)}


def large(w, h):
    tally = Counter()
    board = set(product(range(w), range(h)))
    edges = {z: adjacent(z) & board for z in board}
    for vac in combinations(sorted(board), w * h - 62):
        images = [
            sorted((x if a else w - 1 - x, y if b else h - 1 - y) for x, y in vac)
            for a, b in product((0, 1), repeat=2)
        ]
        if list(vac) != min(images):
            continue
        K = board - set(vac)
        if sum((a + b) % 2 for a, b in K) != 31:
            continue
        budget = 19 - sum(len(adjacent(z) - K) for z in K) // 2
        if budget < 0:
            continue
        neigh = {z: edges[z] & K for z in K}
        q = sorted((len(neigh[z]) - 2, z) for z in K if len(neigh[z]) >= 2)
        tally["K"] += 1

        def visit(start, Q, b, cap, e, used):
            if len(Q) == 9:
                tally["Q"] += 1
                arms = [neigh[z] - Q for z in Q]
                if len(set.union(*arms)) < 18:
                    return
                tally["pairs"] += 1
                H = K - Q
                if sum(adjacent(z) <= H for z in H) > 27:
                    return
                raise AssertionError(("unresolved split", K, Q))
            rest = 9 - len(Q)
            for k in range(start, len(q) - rest + 1):
                d, z = q[k]
                if d * rest > cap:
                    break
                if z in used:
                    continue
                m = d - len(neigh[z] & Q)
                if not 0 <= m <= b:
                    continue
                ev = e + int(sum(z) % 2 == 0)
                if ev > 5 or ev + rest - 1 < 4:
                    continue
                extra = set()
                for t in (neigh[z] & Q) | {z}:
                    free = neigh[t] - (Q | {z})
                    if len(free) < 2 or len(free) == 2 and free & (used | extra):
                        break
                    if len(free) == 2:
                        extra |= free
                else:
                    visit(k + 1, Q | {z}, b - m, cap - d, ev, used | extra)

        visit(0, set(), budget, 2 * budget, 0, set())
    return tally


def near(g):
    return set().union(*(adjacent(x) for x in g)) - g


def shape(g):
    return tuple(max(t) - min(t) + 1 for t in zip(*g))


def cost(m):
    return 1 + isqrt(4 * m - 1)


def intervals(w, h, n, gap):
    # Extra horizontal run, when present, is in exactly one row.
    def visit(y, b, closed, last, g, j):
        if y == h:
            if b == 0 and not j and len(closed | last) == w:
                yield g
            return
        if b < j:
            return
        for l in range(min(b, w - 1) + 1):
            for r in range(min(b - l, w - l - 1) + 1):
                cells = set(range(l, w - r))
                choices = [(cells, j)]
                if j:
                    for a in range(l + 1, w - r - 1):
                        for d in range(1, min(w - r - 1 - a, b - l - r) + 1):
                            choices.append((cells - set(range(a, a + d)), 0))
                for sites, left in choices:
                    if sites & closed or y and not last & sites:
                        continue
                    yield from visit(
                        y + 1,
                        b - w + len(sites),
                        closed | (last - sites),
                        sites,
                        g | {(x, y) for x in sites},
                        left,
                    )

    yield from visit(0, w * h - n, set(), set(), set(), gap)


def pieces(n, p):
    for g in range(p - cost(n) + 1):
        for w in range(1, 11):
            h = p - g - w
            if h > 10 or w * h < n:
                continue
            for a in intervals(w, h, n, g):
                if abs(sum(1 - 2 * ((x + y) % 2) for x, y in a)) > 1:
                    continue
                yield a
                if g:
                    yield {(y, x) for x, y in a}


RPAIR = {(0, 0), (1, 0)}
links = tuple(adjacent(q) - RPAIR for q in sorted(RPAIR))


def pairings(n, u, z, p):
    # n sites on the smaller side, p(K)=p, side costs u,z.
    small = {}
    seen = set()
    for a in pieces(n, u):
        border = near(a)
        for x, y in border | {(x - 1, y) for x, y in border}:
            if (x, y) in a or (x + 1, y) in a:
                continue
            t = frozenset((i - x, j - y) for i, j in a)
            if t in seen:
                continue
            seen.update(
                frozenset((1 - x if i else x, -y if j else y) for x, y in t)
                for i, j in product(range(2), repeat=2)
            )
            m = [len(edge & t) for edge in links]
            for l, r in product(range(3 - m[0]), range(3 - m[1])):
                if l + r and sum(m) + l + r == u + z + 3 - p:
                    small.setdefault((l, r), []).append((t, t | near(t)))
    for a in pieces(62 - n, z):
        lo, hi = shape(a)
        border = near(a)
        for x, y in border | {(x - 1, y) for x, y in border}:
            if (x, y) in a or (x + 1, y) in a:
                continue
            l = ((x - 1, y) in a) + ((x, y - 1) in a) + ((x, y + 1) in a)
            r = ((x + 2, y) in a) + ((x + 1, y - 1) in a) + ((x + 1, y + 1) in a)
            for t, bad in small.get((l, r), ()):
                if any((j + x, k + y) in a for j, k in bad):
                    continue
                if (
                    n % 2
                    and sum(1 - 2 * ((j + k + x + y) % 2) for j, k in t)
                    + sum(1 - 2 * ((j + k) % 2) for j, k in a)
                    != 0
                ):
                    continue
                dim = (
                    max(hi - 1, y, max(k + y for j, k in t))
                    - min(0, y, min(k + y for j, k in t))
                    + 1,
                    max(lo - 1, x + 1, max(j + x for j, k in t))
                    - min(0, x, min(j + x for j, k in t))
                    + 1,
                )
                if sorted(dim) not in ([8, 10], [9, 9]):
                    continue
                yield {(j - x, k - y) for j, k in a}, t


def scenarios():
    for p in (19, 20):
        for n in [4, 5, 7, 8, 9]:
            for u in range(cost(n), 7):
                for z in range(cost(62 - n), 18):
                    if u + z <= p + 1:
                        yield n, u, z, p


@lru_cache(None)
def small_choices(t):
    k = t | RPAIR

    def visit(blocks, free, phase, q):
        if not blocks:
            assert not free
            yield phase, q
            return
        i, j = blocks[0]

        def inner(m, z, f, q):
            if (i == m or (m == j and j != 99)) and adjacent(z) <= k:
                return
            if m in Q:
                q = q | {z}
            if m == j:
                yield from visit(blocks[1:], f, phase, q)
            else:
                for y in adjacent(z) & f:
                    yield from inner(m + 1, y, f - {y}, q)

        for z in free:
            if (sum(z) + i) % 2 == phase:
                yield from inner(i, z, free - {z}, q)

    choices = set()
    for m in range(1, 1 << 4):
        blocks = [
            block
            for i, block in enumerate(((6, 9), (76, 82), (85, 89), (96, 99)))
            if (m >> i) & 1
        ]
        if sum(b - a + 1 for a, b in blocks) != len(t):
            continue
        for phase in (0, 1):
            choices.update(visit(blocks, t, phase, frozenset()))
    return [
        (
            p,
            q,
            sum(len(adjacent(z) & k) - 2 for z in q)
            - sum(len(adjacent(z) & q) for z in q) // 2,
        )
        for p, q in sorted(choices, key=lambda z: (z[0], sorted(z[1])))
    ]


def exits(s, t, phase):
    k = s | RPAIR | t

    def reach(z, r):
        front = {z}
        for _ in range(r):
            front = set().union(*(adjacent(a) for a in front)) - k
        return set().union(*(adjacent(z) for z in front)) & s

    return reach((phase, 0), 2), reach((1 - phase, 0), 4)


def groups(s, t, p):
    for phase in (0, 1):
        qopts = [
            (q, 22 - p - d)
            for c, q, d in small_choices(t)
            if c == phase and d <= 22 - p
        ]
        if not qopts:
            continue
        a, b = exits(s, t, phase)
        if not (a and b and len(a | b) >= 2):
            continue
        # H35 and H26 have role R and must occupy distinct sites in the large part.
        yield phase, qopts, a, b


def placements(s, t, p):
    sites = sorted(s)
    bit = {u: 1 << i for i, u in enumerate(sites)}

    def mk(g):
        return sum(bit[u] for u in g)

    mask = (1 << len(s)) - 1
    black = mk(u for u in s if sum(u) % 2 == 0)
    arm = [mk(adjacent(u) & s) for u in sites]
    d = [len(adjacent(u) & (RPAIR | s)) - 2 for u in sites]
    for phase, opts, a, b in groups(s, t, p):
        protect = mk((a if len(a) == 1 else set()) | (b if len(b) == 1 else set()))
        even = mask ^ black if phase else black
        low = high = 0
        for i, am in enumerate(arm):
            if (1 << i) & protect or (am & ~protect).bit_count() < 2:
                continue
            if not d[i]:
                low |= 1 << i
            else:
                high |= 1 << i
        bottom = len(opts[0][0])
        assert all(len(q) == bottom for q, fee in opts)
        want = 9 - bottom
        cap = max(num for q, num in opts)
        if low.bit_count() < want - 2 * cap:
            continue
        twohop = [sum(1 << j for j, y in enumerate(arm) if y & x) for x in arm]
        light = sum(1 << j for j, v in enumerate(d) if v == 1)

        # First choose the degree-two sites. Then each extra choice uses >=1 spare side.
        @lru_cache(None)
        def select_target(qe):
            return [
                (qt, fee)
                for qt, fee in opts
                if sum((sum(z) + phase) % 2 == 0 for z in qt) == qe
            ]

        def more(bits, n, e, Q, used, budget, twice):
            if n == 0:
                yield Q
                return
            if n > twice or e < 0 or e > n:
                return
            if n == twice:
                bits &= light
            if (bits & even).bit_count() < e or (bits & ~even).bit_count() < n - e:
                return
            if not e:
                bits &= ~even
            if e == n:
                bits &= even
            while bits.bit_count() >= n:
                t0 = bits & -bits
                bits -= t0
                i = t0.bit_length() - 1
                nearq = arm[i] & Q
                fee = d[i] - nearq.bit_count()
                if fee > budget or fee < 0:
                    continue
                assert not t0 & used
                if (arm[i] & ~(used | Q)).bit_count() < 2:
                    continue
                reserved = 0
                updates = t0 | nearq
                while updates:
                    bit1 = updates & -updates
                    updates -= bit1
                    avail = arm[bit1.bit_length() - 1] & ~(Q | t0 | used)
                    if avail.bit_count() < 2:
                        break
                    # Only reserve physically forced arms. Earlier reservations may not be counted twice.
                    avail = arm[bit1.bit_length() - 1] & ~(Q | t0 | protect)
                    if avail.bit_count() == 2:
                        if avail & (used | reserved):
                            break
                        reserved |= avail
                else:
                    yield from more(
                        bits & ~reserved,
                        n - 1,
                        e - int(bool(t0 & even)),
                        Q | t0,
                        used | reserved,
                        budget - fee,
                        twice - d[i],
                    )

        def choose(bits, n, e, Q, used):
            if bits.bit_count() + 2 * cap < n:
                return
            if n <= 2 * cap:
                for qe in range(bottom + 1):
                    if e < qe or e - qe > n:
                        continue
                    targets = select_target(qe)
                    if not targets:
                        continue
                    fees = max(c for t, c in targets)
                    if n > 2 * fees:
                        continue
                    for q in more(high & ~used, n, e - qe, Q, used, fees, 2 * fees):
                        cost = 0
                        extra = q & high
                        while extra:
                            hit = extra & -extra
                            extra -= hit
                            i = hit.bit_length() - 1
                            cost += d[i] - (arm[i] & extra).bit_count()
                        for qt, remain in targets:
                            if cost <= remain:
                                yield (phase, qt, q)
            if n == 0:
                return
            while bits and bits.bit_count() + 2 * cap >= n:
                site = bits & -bits
                bits -= site
                i = site.bit_length() - 1
                if site & used or arm[i] & (Q | used):
                    continue
                ne = e - int(bool(site & even))
                if ne < 0 or ne > n - 1 + bottom:
                    continue
                yield from choose(
                    bits & ~(arm[i] | twohop[i]), n - 1, ne, Q | site, used | arm[i]
                )

        for phase, qt, q in choose(low, want, 4, 0, protect):
            yield phase, qt | {z for z in s if bit[z] & q}


def separate():
    global enclosed
    enclosed = (0, 0)
    for args in scenarios():
        n, u, z, p = args
        tally = Counter()
        records = {}
        for s, t in pairings(*args):
            k = s | RPAIR | t
            w, h = shape(k)
            transpose = w > h
            if transpose:
                w, h = h, w
            tally[w] += 1
            x0 = min(x for x, y in k)
            y0 = min(y for x, y in k)
            stride = 13 if h <= 9 else 11
            bits = {
                (x, y): 1
                << (
                    (
                        (y - y0) + (x - x0) * stride
                        if transpose
                        else (x - x0) + (y - y0) * stride
                    )
                    // 2
                )
                for x, y in k
            }
            even = {z for z in k if sum(z) % 2 == 0}
            total = [sum(bits[z] for z in row) for row in (even, k - even)]
            for phase, q in placements(s, t, p):
                e, o = [sum(bits[z] for z in A) for A in (q & even, q - even)]
                j = (x0 + y0 + phase) % 2
                record = (total[0] ^ e, total[1] ^ o, e, o)
                records.setdefault((w, j), []).append(
                    record
                    if phase == 0
                    else (record[1], record[0], record[3], record[2])
                )
        log("split cases", args, sorted(tally.items()), sum(map(len, records.values())))
        for (w, j), rows in sorted(records.items()):
            init(w, 18 - w)
            stat[:] = 0
            data = np.array(rows, dtype=U).T.copy()
            for lo in range(0, len(rows), 8192):
                pack = [x[lo : lo + 8192] for x in data]
                stage = initial(j, pack)
                if stage and len(stage[0]):
                    main_solve(j, stage)
            drain(j)
            print(
                "split checked",
                w,
                j,
                len(rows),
                stat[66:73].tolist(),
                stat[:10].tolist(),
                flush=True,
            )


if __name__ == "__main__":
    controls()
    for w, p in [(8, 0), (9, 0), (9, 1)]:
        for c in (1, 0):
            for occupied in (False, True):
                singleton(w, p, c, occupied)
    log("All singleton cases complete")
    components()
    for w, h in [(7, 9), (8, 8)]:
        log("disconnected", w, h, sorted(large(w, h).items()))
    separate()
    log("PASS partial S100a, singleton exclusions and H31-H32 restriction")
```

## Optional audit (`audit.py`)

```python
"""Development checks for proof.py. Independent tiny geometry and path tests."""

from collections import Counter
from itertools import product, combinations
from pathlib import Path
import ast, re
import proof as v
import numpy as np


def adjacent(z):
    x, y = z
    return {(x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)}


def steps_on_plane(w, h):
    v.init(w, h)

    def bit(t):
        x, y = t
        return 1 << (((x + v.S * y) // 2) % 64)

    def inside(t):
        return 0 <= t[0] < w and 0 <= t[1] < h

    n = 0
    for t in product(range(w), range(h)):
        x, y = t
        c = sum(t) % 2
        z = np.array([bit(t)], v.U)
        actual = v.dirs(z, c)
        assert len(actual) == 4
        for x1, y1 in product(range(-1, 2), repeat=2):
            if abs(x1) + abs(y1) != 1:
                continue
            a = (x + x1, y + y1)
            k = [(-1, 0), (1, 0), (0, -1), (0, 1)].index((x1, y1))
            assert int(actual[k][0]) & int(v.box[1 - c]) == (bit(a) if inside(a) else 0)
            n += 1
        assert int(v.nb(z, c)[0]) & int(v.box[1 - c]) == sum(
            bit(a) for a in adjacent(t) if inside(a)
        )
    # Test every length-six sequence of nonreversing steps from two locations.
    paths = [[(0, 0)]]
    for _ in range(6):
        paths = [r + [z] for r in paths for z in adjacent(r[-1]) - set(r[-2:])]
    npaths = 0
    for x, y in ((0, 0), (w - 1, h - 1), (w // 2, h // 2), (0, h - 1)):
        for start in (5, 15):
            pp = [[(a + x, b + y) for a, b in r] for r in paths]
            # Marked sites, unlike P, must stay inside.
            pp = [
                r
                for r in pp
                if all(inside(z) for i, z in enumerate(r, start) if i in v.M)
            ]
            D = [None] * start + [
                np.array([bit(r[i]) for r in pp], v.U) for i in range(7)
            ]
            ok = np.ones(len(pp), bool)
            ph = (x + y + start) % 2
            v.sweep(D, ph, start, start + 6, ok)
            v.sweep(D, ph, start + 6, start, ok)
            assert ok.all()
            npaths += len(pp)
    return n, npaths


def rowtest(w, h, area, ev, cap, req, maxi):
    # Complete set comparison on smaller grids with the same DP rules.
    A = set(product(range(w), range(h)))
    parts = lambda Z: [sum(sum(t) % 2 == c for t in Z) for c in (0, 1)]
    want = set()
    for F in combinations(sorted(A), area):
        F = set(F)
        if parts(F)[0] != ev or {0, h - 1} - {y for x, y in F}:
            continue
        if sum(len(adjacent(z) - F) for z in F) > 2 * cap:
            continue
        Z = parts({z for z in A - F if len(adjacent(z) & F) >= 2})
        I = parts({z for z in F if adjacent(z) <= F})
        if any(I[c] > maxi[c] or Z[c] < req[c] for c in (0, 1)):
            continue
        want.add(tuple(sum(1 << x for x, j in F if y == j) for y in range(h)))
    g, n = v.graph(w, h, cap, area, ev, *req, *maxi)
    got = set()

    def walk(rows, i):
        if len(rows) == h:
            got.add(tuple(rows))
            return
        off, deg, dest, code = g[len(rows)]
        for j in range(off[i], off[i] + deg[i]):
            walk(rows + [int(code[j])], dest[j])

    if n[0]:
        walk([], 0)
    assert want == got and len(want) == n[0] and want
    return len(got)


def joins(w, h, p):
    from random import Random

    rng = Random(42)
    v.init(w, h)
    g = []
    for i in range(h):
        degree = np.full(2 if i else 1, 3 if i < 3 else 2, np.int32)
        n = sum(degree)
        child = np.array(
            [rng.randrange(2) if i + 1 < h else 0 for j in range(n)], np.int32
        )
        rows = np.array(
            [
                1
                if j == 1 and i == 0
                else (rng.randrange(1 << w) if j else (1 << w) - 1)
                for j in range(n)
            ],
            np.int32,
        )
        g.append((degree.cumsum(dtype=np.int32) - degree, degree, child, rows))
    want = Counter()

    def score(Z):
        return tuple(sum(1 << x for x, y in Z if y == r) for r in range(3))

    def walk(t, j):
        if len(t) == h:
            cells = {(x, y) for x, y in product(range(w), range(h)) if t[y] >> x & 1}
            images = [{(w - 1 - x, h - 1 - y) for x, y in cells}]
            if w == h:
                for a, b in product(range(2), repeat=2):
                    z = {
                        (w - 1 - x if a else x, h - 1 - y if b else y) for x, y in cells
                    }
                    images += [z, {(y, x) for x, y in z}]
            if score(cells) <= min(map(score, images)):
                want[
                    tuple(
                        sum(
                            1 << ((x + v.S * y) // 2)
                            for x, y in cells
                            if (x + y + p) % 2 == c
                        )
                        for c in (0, 1)
                    )
                ] += 1
            return
        off, d, z, r = g[len(t)]
        for i in range(off[j], off[j] + d[j]):
            walk(t + [int(r[i])], z[i])

    walk([], 0)
    found = Counter(
        (int(a), int(b)) for masks in v.layouts(w, g, p) for a, b in zip(*masks)
    )
    assert found == want and want
    return sum(found.values())


def orders_by_insertion(n):
    # Extend the open chain one terminal at a time, inserting the new
    # terminal into every slot that avoids a same-side crossing.
    def rec(ports):
        m = len(ports)
        if m == n:
            z = tuple(ports.index(k) for k in range(m))
            if z[1] < z[-1]:
                yield z
            return
        j = ports.index(m - 1)
        gaps = set(range(1, m + 1))
        for k in range((m - 1) % 2, m - 1, 2):
            a, b = sorted([ports.index(k), ports.index(k + 1)])
            gaps = {g for g in gaps if (a < g <= b) == (a < j < b)}
        for g in gaps:
            yield from rec(ports[:g] + [m] + ports[g:])

    yield from rec([0])


def direct_cost(n):
    return min(i + (n + i - 1) // i for i in range(1, n + 1)) if n else 0


def pockets(pos, runs):
    # For each location of infinity, test all disjoint sets of pockets.
    best = 99
    n = len(pos)
    for root in range(n):
        z = [(i - root) % n for i in pos]
        intervals = []
        for j in range(len(runs)):
            a, b = sorted(z[2 * j + 1 : 2 * j + 3])
            need = 6 * int(a < z[0] < b) + sum(
                t for k, t in enumerate(runs) if a < z[2 * k + 1] < b
            )
            extra = direct_cost(need) + 1 - runs[j]
            if extra > 0:
                intervals.append((a, b, extra))
        value = 0
        for count in range(1, len(intervals) + 1):
            for pick in combinations(intervals, count):
                if all(
                    y < u or v < x for (x, y, _), (u, v, _) in combinations(pick, 2)
                ):
                    value = max(value, sum(t for _, _, t in pick))
        best = min(best, value)
    return best


def regions(pos, sz):
    # Group the remaining intervals by which side of each cut they lie on.
    lower = 0
    for k in range(1, len(sz)):
        for which in combinations(range(len(sz) - 1), k):
            bounds = [sorted(pos[2 * i : 2 * i + 2]) for i in which]
            pieces = Counter()
            for j, size in enumerate(sz):
                if j in which:
                    continue
                sides = tuple(a < pos[2 * j] < b for a, b in bounds)
                if j + 1 < len(sz):
                    assert sides == tuple(a < pos[2 * j + 1] < b for a, b in bounds)
                pieces[sides] += size
            lower = max(
                lower,
                sum(direct_cost(x) for x in pieces.values())
                - sum(sz[i] - 1 for i in which),
            )
    return lower


def augmented_check(pos, runs, seq):
    """Explicit sets of boundary ports swallowed by each possible pocket."""
    n = len(pos)
    # Construct both orientations of the two sides of each chord.
    options = []
    for j, length in enumerate(runs):
        i = 2 * j + 1
        for a, b in [pos[i : i + 2], pos[i : i + 2][::-1]]:
            interval = {(a + d) % n for d in range((b - a) % n + 1)}
            removed = {idx for idx, x in enumerate(pos) if x in interval}
            if len(removed) == 2:
                continue
            extra = 6 * (0 in removed)
            for l, m in enumerate(runs):
                assert (2 * l + 1 in removed) == (2 * l + 2 in removed)
                if l != j and 2 * l + 1 in removed:
                    extra += m
            options.append((removed, interval - {a}, direct_cost(extra) + 1 - length))
    threshold = [18] * n
    bound = {}
    for count in range(1, min(len(options), n // 3) + 1):
        for selection in combinations(options, count):
            lost = frozenset().union(*(p[0] for p in selection))
            if len(lost) != sum(len(p[0]) for p in selection):
                continue
            if lost not in bound:
                # Determine new block sizes and remaining terminals in chain order.
                lengths = sum(([m, r] for m, r in zip(seq, runs)), []) + [seq[-1]]
                chain = [6] + lengths
                attached = []
                sizes = []
                first = 0 if 0 in lost else 1
                for last in range(1, n + 1, 2):
                    if last == n or last not in lost:
                        ports = [
                            pos[x]
                            for x in (first - 1, last)
                            if 0 <= x < n and x not in lost
                        ]
                        attached.append(ports)
                        sizes.append(sum(chain[first : last + 1]))
                        first = last + 2
                double = [k for k, vv in enumerate(attached) if len(vv) == 2]
                value = max(18, direct_cost(sum(sizes)))
                for m in range(1, len(double) + 1):
                    for cuts in combinations(double, m):
                        regions = [set(range(len(sizes))) - set(cuts)]
                        for k in cuts:
                            a, b = sorted(attached[k])
                            side = {
                                i
                                for i, pr in enumerate(attached)
                                if pr and a < pr[-1] < b
                            }
                            assert all(
                                (i in side) == (a < pr[0] < b)
                                for i, pr in enumerate(attached)
                            )
                            regions = [
                                sub
                                for orig in regions
                                for sub in [orig - side, orig & side]
                                if sub
                            ]
                        price = sum(
                            direct_cost(sum(sizes[i] for i in t)) for t in regions
                        )
                        value = max(value, price + m - sum(sizes[i] for i in cuts))
                bound[lost] = value
            fee = bound[lost] + sum(x[2] for x in selection)
            bad = set().union(*(x[1] for x in selection))
            for gap in set(range(n)) - bad:
                threshold[gap] = max(threshold[gap], fee)
    return min(threshold)


# These controls are self-avoiding walks on a 10 x 10 board obtained by
# reconnecting one end of a serpentine walk and reversing its old prefix.
EXAMPLES = [
    "RRRRRRRRDLLLLLLLLDRRRRRRRRDLLLLLLLLLUUUURRRRRRRRRULLLLLLLLLURRRRRRRRRULLLLLLLLLUURRRRRRRRRDLLLLLLLL",
    "LLLLLDRRRRRRUUULDLLLLURULLLDRDLDDDDDDDRRRRRRRRRULLLLLLLLURRRRRRRRULLLLLLLLURRRRRRRRULURULURULLLLLDR",
    "LLURULLLDRDLDDDDDDDRRRRRRRRRULLLLLLLLURRRRRRRRULLLLLLLLURRRRRRRRULURULURULLLLLDRDRURDDDLLLLLLURRRRR",
    "UULLLLLLLLDRRRRRRRDLLLLLLLDRRRRRRRRDLLLLLLLLLUUUUUUURULURRRDLDRRRULURRRRRDLDRDDLLLLLLLLURRRRRUURDDR",
]


def positives():
    for steps in [v.WALK48] + EXAMPLES:
        z = [0j]
        for a in steps:
            z.append(z[-1] + v.STEP[a])
        assert len(z) == len(set(z)) == 100
        z = [
            u - min(z[i].real for i in v.H) - 1j * min(z[i].imag for i in v.H)
            for u in z
        ]
        w, h = (12, 9) if steps == v.WALK48 else (10, 10)
        p = int(z[0].real + z[0].imag) % 2
        f = {i: (int(u.real), int(u.imag)) for i, u in enumerate(z)}
        hs = {f[i] for i in v.H}
        assert all(0 <= x < w and 0 <= y < h for x, y in hs)
        inside = [i for i in v.Q if adjacent(f[i]) <= hs]
        rem = set(product(range(w), range(h))) - hs
        front = {t for t in rem if adjacent(t) - hs - rem}
        while front:
            rem -= front
            front = {j for k in front for j in adjacent(k)} & rem
        if steps != v.WALK48:
            assert len(inside) == len(rem) == 1
        v.init(w, h)

        def group(t):
            return np.array([sum(1 << (((x + v.S * y) // 2) % 64) for x, y in t)], v.U)

        parts = []
        for piece in [hs | rem, {f[i] for i in v.Q} - rem]:
            parts.extend(
                group(s for s in piece if (sum(s) + p) % 2 == c) for c in (0, 1)
            )
        # Compare the actual exterior selectors against direct subset
        # enumeration. The two colours do not share any arm positions.
        filled = hs | rem
        direct = [set(), set()]
        outside = {f[i] for i in v.Q} - rem
        for c in (0, 1):
            required = {q for q in outside if (sum(q) + p) % 2 == c}
            n = len(required)
            candidates = {
                z: adjacent(z) & filled for z in set(product(range(w), range(h))) - filled
                if (sum(z) + p) % 2 == c and len(adjacent(z) & filled) >= 2
            }
            for subset in combinations(candidates, n):
                sets = [candidates[q] for q in subset]
                low = [a for a in sets if len(a) == 2]
                forced = set().union(*low)
                if (len(forced) == 2 * len(low)
                        and len(set().union(*sets)) >= 2 * n
                        and all(len(a - forced) >= 2 for a in sets if len(a) > 2)):
                    direct[c].add(int(group(subset)[0]))
            want = [0, 0]
            want[c] = n
            actual = v.dpack(p, parts[0], parts[1], want)[2 + c]
            assert len(actual) == len(direct[c])
            assert set(map(int, actual)) == direct[c] and int(group(required)[0]) in direct[c]
        print("Exterior choices by colour", *map(len, direct))
        v.enclosed = tuple(sum(i % 2 == c for i in inside) for c in (0, 1))
        if inside:
            c = inside[0] % 2
            parts[2 + c] |= parts[c] & v.deg(parts[1 - c], p ^ (1 - c))[1]
        result = v.initial(p, parts)
        assert result is not None and len(result[0])
        D = v.starting(p, result)
        assert v.fast(D, p)
        for _ in range(3):
            ok = np.ones(1, bool)
            v.sweep(D, p, 5, 99, ok)
            v.sweep(D, p, 99, 5, ok)
            v.check(D, p, v.ids, ok)
            assert ok.all()
            assert all((group([f[i]])[0] & D[i][0]) for i in range(5, 100))
        for i in v.M:
            D[i] = group([f[i]])
        try:
            v.solve(D, p, v.ids)
        except AssertionError as error:
            assert str(error) == "unresolved marked assignment"
        else:
            raise AssertionError("known assignment lost")
        print("Control survived", p, inside)
    v.enclosed = (0, 0)


def cut_orders():
    counts = Counter()
    parts = [(6, 9), (15, 26), (31, 32), (35, 64), (76, 82), (85, 89), (96, 99)]
    seq = [b - a + 1 for a, b in parts]
    gaps = [a - b - 1 for (_, b), (a, _) in zip(parts, parts[1:])]
    for pos in orders_by_insertion(13):
        counts["all"] += 1
        if (
            pockets(pos, gaps) > 2
            or regions(pos, seq) > 20
            or augmented_check(pos, gaps, seq) > 20
        ):
            continue
        d = abs(pos[4] - pos[5])
        counts[min(d, 13 - d)] += 1
    print("Orders after pocket tests by H31-H32 spacing", counts)
    assert counts["all"] == 18689 and sum(counts.values()) - counts["all"] == 971


def geometry():
    total = 0
    for n in (4, 5, 7, 8, 9):
        for p in range(v.cost(n), min(v.cost(n) + 1, 6) + 1):
            direct = set()
            for w in range(1, p):
                for h in range(1, p + 1 - w):
                    if w * h < n:
                        continue
                    for sites in combinations(product(range(w), range(h)), n):
                        g = frozenset(sites)
                        if {x for x, y in g} != set(range(w)) or {
                            y for x, y in g
                        } != set(range(h)):
                            continue
                        if (
                            sum(len(adjacent(z) - g) for z in g) != 2 * p
                            or abs(sum(1 - 2 * (sum(z) % 2) for z in g)) > 1
                        ):
                            continue
                        reached = {sites[0]}
                        for _ in range(n):
                            reached |= {
                                x for y in reached for x in adjacent(y) if x in g
                            }
                        if reached == g:
                            direct.add(g)
            got = set(map(frozenset, v.pieces(n, p)))
            assert direct <= got
            total += len(direct)
    print("Connected side shapes", total)


def explicit_arms(s, t, p):
    """Slow coordinate search. Choose each individual pair of arms, even for degree three or four."""
    for phase, opts, a, b in v.groups(s, t, p):
        blocked = (a if len(a) == 1 else set()) | (b if len(b) == 1 else set())
        rows = []
        for x in sorted(s - blocked):
            possible = (adjacent(x) & s) - blocked
            if len(possible) >= 2:
                rows.append((len(adjacent(x) & (s | v.RPAIR)) - 2, x, possible))
        rows.sort()
        for qt, slack in opts:

            def rec(start, need, remaining, degree, q, taken, even):
                if not need:
                    if even == 4:
                        yield phase, frozenset(q | qt)
                    return
                if even > 4 or even + need < 4:
                    return
                for j in range(start, len(rows) - need + 1):
                    d, x, near = rows[j]
                    if d * need > degree:
                        break
                    if x in taken:
                        continue
                    cost = d - len(near & q)
                    if cost > remaining:
                        continue
                    for u, z in combinations(near - (q | taken), 2):
                        yield from rec(
                            j + 1,
                            need - 1,
                            remaining - cost,
                            degree - d,
                            q | {x},
                            taken | {u, z},
                            even + int(sum(x) % 2 == phase),
                        )

            yield from rec(
                0,
                9 - len(qt),
                slack,
                2 * slack,
                set(),
                set(),
                sum(sum(x) % 2 == phase for x in qt),
            )


def arm_samples():
    cases = choices = 0
    for args in v.scenarios():
        n, u, z, p = args
        passed = 0
        for index, (s, t) in enumerate(v.pairings(*args)):
            if index > 400:
                break
            got = {(j, frozenset(q)) for j, q in v.placements(s, t, p)}
            if not got:
                continue
            ref = set(explicit_arms(s, t, p))
            assert ref <= got
            cases += 1
            choices += len(ref)
            passed += 1
            if passed >= 4:
                break
    assert choices
    print("Arm samples", cases, choices)


def check_counts():
    rows = Path("proof.out").read_text().splitlines()
    assert rows[-1].startswith("PASS partial S100a")
    roots = {}
    visited = {}
    cuts = {}
    for line in rows:
        if line.startswith("root "):
            vals = list(map(int, line.split()[1:6]))
            key = tuple(vals[:4])
            assert key not in roots
            roots[key] = vals[4]
        if line.startswith("done "):
            key = tuple(map(int, line.split()[1:5]))
            assert key not in visited and key in roots
            a, b = [ast.literal_eval(t) for t in re.findall(r"\[[^]]*\]", line)]
            assert a[1] == a[3] and a[9] == b[8]
            assert key[-1] or not any(a + b)
            visited[key] = [roots[key], a[0], a[1], b[8], b[9]]
        if line.startswith("split cases"):
            key = ast.literal_eval(re.search(r"\([^)]*\)", line)[0])
            assert key not in cuts
            cuts[key] = int(line.split(" CPU ")[0].split()[-1])
    expected = {
        (w, p, c, d)
        for w, p in [(8, 0), (9, 0), (9, 1)]
        for c, d in product(range(2), repeat=2)
    }
    assert set(visited) == set(roots) == expected
    assert set(cuts) == set(v.scenarios())
    for d in (0, 1):
        print(
            "Singleton totals",
            d,
            [sum(z) for z in zip(*(a for k, a in visited.items() if k[-1] == d))],
        )
    print("Split masks", sum(cuts.values()))


if __name__ == "__main__":
    for t in [
        (4, 4, 9, 5, 12, [1, 1], [2, 1]),
        (5, 4, 15, 8, 11, [1, 2], [3, 4]),
        (5, 5, 21, 10, 13, [1, 1], [4, 5]),
    ]:
        print("Row DP", t[:2], rowtest(*t))
    for w, h, p in [(8, 10, 0), (9, 9, 0), (9, 9, 1)]:
        print("Box", w, h, p, "steps", steps_on_plane(w, h), "joins", joins(w, h, p))
    positives()
    geometry()
    arm_samples()
    cut_orders()
    check_counts()
    print("PASS supplementary checks")
```
