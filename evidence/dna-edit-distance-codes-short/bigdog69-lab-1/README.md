# A Python verification of 30 ≤ E₄(6,4) ≤ 31

The upper bound answers the first question in `dna-edit-distance-codes-short`. Any code of size at least 32 contains 32 words, so it suffices to exclude a set of exactly 32. Whether 31 is possible remains open in this computation.

The endpoint method builds on [evnsnclr’s PR #237](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/237), which reports the stronger value 30. This program independently searches for the threshold 32. It also checks the 30-word example by [Abraham Yeung](https://abrahamyeung.com/edit-codes/), transcribed from that PR. The accompanying note describes a separate C++ implementation. The Python computation uses only the embedded lower witness, Python's standard library and NumPy. It needs no input files, network, compiler or external solver.

## Replay

Run from the repository root with the project runner.

```sh
bash tools/biology_run.sh evidence/dna-edit-distance-codes-short/bigdog69-lab-1 problems/dna-edit-distance-codes-short.json
```

To run just the computation in the pinned environment, use 64-bit little-endian Python 3.12 with assertions enabled and NumPy 2.2.6.

```sh
python3 -I evidence/dna-edit-distance-codes-short/bigdog69-lab-1/run.py
```

Success requires normal exit and the final line `{"interval":["30","31"]}`. With the base problem supplied, the project comparator requests maintainer review after checking the interval because that problem has no machine-readable target. A time limit or a failed invariant is never treated as proof.

## Graph and general search rules

Use digits 0 through 3 and retain leading zeros. A word has index 1024r + 4m + c, where r and c are the first and last digits and m encodes the four middle digits. The cell (r,c) is the set of chosen words with these endpoints. A line is a row or column of this 4 by 4 table.

1. `adj_bool` computes the unit-cost Levenshtein recurrence on all prefix pairs. The boundaries are the prefix lengths. Each step minimizes the two gap costs plus one and the diagonal cost plus the mismatch indicator. The resulting graph joins words at distance at least four. It has 4,096 vertices and 6,391,824 undirected edges. The program checks symmetry, absence of loops and all 435 pairs of the lower witness.
2. A valid code is a clique. Within a cell, two chosen words must differ at all four middle positions since edit distance is bounded above by Hamming distance. In particular the first middle digits are distinct and a cell has size at most four.
3. Reversal and simultaneous alphabet permutations preserve the whole graph. Within a line a common endpoint cancels from edit distance, so line completions can be tabulated in a normalized alphabet. When combining different lines, the program maps them back to a common alphabet and tests all needed cross edges. No symmetry of the code is assumed.
4. Several searches for k mutually adjacent vertices remove k − 1 independent sets from a working copy of the candidate pool. Each independent set can contain at most one member of a clique. A k-clique therefore contains a remaining vertex. Branch on its first such vertex, keeping its neighbors in the original pool except earlier branch choices. This keeps the vertices covered by independent sets available to deeper levels. An empty remainder proves impossibility. For a line with a known quota, the same reasoning applies to that line before searching the other lines.
5. Other searches form short cliques by joining edges or triples. Intersecting the neighbor sets of every word in one list gives all compatible choices in the other list. Bit sets encode these intersections exactly. Order estimates affect which necessary condition or branch is tried first.

## A. Unequal line sizes

If the margins are not all eight, some line contains at least nine words. Reversal lets us orient a chosen line either way. In `nine2`, `get9` enumerates nine-word lines up to relabeling. Some ending occurs three or four times. Rename it zero, keep a least image of that group under the permutations fixing zero, then enumerate all five or six remaining words in the other groups. This produces 138,381 lists, allowing repetitions. For a five- or six-word tail on three endings, either one group contains at least three or the sizes are 2,2,1 or 2,2,2 respectively. The code uses triples in the first case and joins pairs in the other cases.

- `wide` extends the lists and checks that no ten-set in a line has an adjacent pair of additional common neighbors. This excludes twelve or more. A row with eleven words forces another row with at least seven. A row with ten forces another with at least eight. Restore all labelings of the suffixes and take the two initial digits to be 0 and 1. Enumerate these 18-word starts and test for 14 further words.
- If the largest line has nine words and both directions have such a line, `bound99` joins a row and a column on their shared set of m words for every m from zero to four. Their union needs 14 + m further words. The crossing has equal or distinct endpoints, represented by (0,0) and (0,1). The search reduces the common set by symmetries preserving the crossing.
- Otherwise orient a nine-word line as a column. All rows have size eight. In `imbalance`, choose a largest cell of that column. Among ties at size three, a cell with the fewest compatible outside-column suffixes in its row suffices. This score is invariant under relabeling and ties are retained. Complete the row and test the remaining row quotas.

## B. A four-word cell with all margins eight

In `cell4`, normalize the endpoints as above and enumerate four-word sets up to the symmetries of the crossing. Complete the row and column with four additional words each. For each compatible union of twelve words, search the remaining three rows using their exact quotas.

## C. Two triples on one line

Now every cell has at most three words. If some line has two triples, orient it as a row. Its sizes are 3,3,2,0 or 3,3,1,1 up to order. In `double_triple`, name the two heavy endings 0 and 1. The initial digit can equal one of these or differ from both. Both cases are searched. The two columns through the triples must each have profile 3,2,2,1 or one of the two profiles with two triples. Tabulate every possible set of five additions to each column, retaining compatibility with the chosen row. Iterate the shorter list and intersect masks on the longer list. Each compatible union has 18 words. Test the remaining three rows for a completion.

## D. At most one triple per line, and at least one triple

Each line now has profile 3,2,2,1 or 2,2,2,2. Choose a triple T. In `singles`, the 6,500 representatives of T allow for both endpoint types, alphabet permutations and reversal. Each of its two lines needs five more words in groups of 2,2,1. Construct both lists and join them using all cross edges. This gives 494,610,815 compatible 13-word starts. For each start, the unfilled cells form a 3 by 3 square.

**Why two cells suffice for the first test.** In each direction one remaining line already contains a singleton. It needs seven more words, and the one-triple rule forces 3,2,2 in its remaining cells. Each of the other two lines already contains a pair and needs six more words. Intersect the two rows and two columns that already contain pairs. In this 2 by 2 square, choose one cell from each diagonal. The two choices always share a line. The third unfilled cell on that line can contribute at most three of the six required words. Thus at least one of the two chosen cells must contribute a pair. The score in `dense3221` can make either choice on each diagonal without affecting this conclusion.

**Testing a pair.** In each chosen cell X, `ph` enumerates compatible pairs from the common neighbors of the 13 words. Upper triangular adjacency suffices, and the two first middle digits must differ. For each pair do the following.

1. Consider the row and column of X. In each direction the adjacent cell in the 2 by 2 square needs at least one word. The cell on the line that started with a singleton needs at least two. After fixing the pair in X, each direction needs four more candidates in total, possibly including a third word in X. Reject only if some necessary count fails.
2. Choose either direction. Enumerate a compatible pair in the cell that needs at least two, then a compatible fifth word in the adjacent cell of the 2 by 2 square. A sixth word compatible with all five must exist in one of the three cells. All pools also enforce compatibility with the original 13 words.
3. If any choice survives, `close3221` returns to the original 13 words, discards all provisional choices and exhaustively tests the three remaining rows with quotas 7,6,6 in the appropriate order. Repeated survivors for the same start require only one search. Consequently the local test need only be necessary.

## E. Every cell has two words

Without triples the margins force two words in every cell. In `uniform` the 7,476 possible middle pairs in one cell give 2,582 orbits of full pairs across all cells under simultaneous relabeling and reversal. The fixed order was chosen for speed. The program checks it is a permutation. In any completion pick a pair in the earliest orbit used, move it to the representative and forbid strictly earlier orbits in all other cells. Ties remain allowed.

For the anchor row and column, enumerate triangles of compatible pairs in the three other cells and join the two lists on all cross edges. Recursively select an unfilled cell, try every admissible pair there and intersect the other pools with both neighbor sets. A pool supported on a single first middle digit cannot supply a pair. The search checks 158,504,513 compatible row and column starts.

The five cases exhaust every 32-word code. Finding one aborts the computation. The printed counts are reproducibility checks on the enumeration, and the interval is emitted only after all searches finish.

## Exactness and integer ranges

There is no numerical tolerance. Distances are at most six and intermediate edit costs at most seven, so each fits in a byte. A word index is at most 4,095. Even a key packing four ten-bit suffixes fits in 40 bits. The search uses Boolean arrays, arbitrary-precision Python masks and fixed-width unsigned blocks. The code checks that the platform has the byte order and index width expected by the packed views.

The byte-sum trick in D counts bits in four 64-bit blocks by summing their four individual byte counts into the high byte of a 32-bit product. The discarded higher bits are intentional. The pair-conditioned masks are checked to exclude a full 256-element pool, and taking intersections only decreases that count. E checks the corresponding condition after fixing its anchor. The packed position extractors bound the number of 64-bit blocks by 2²⁵ where signed 32-bit offsets are used, so the largest offset is at most 2³¹ − 1. Coarse population estimates in the diagonal selection can collide. Neither choice can eliminate a feasible solution because both selected cells are tested. Floating-point timings have no effect on any mathematical decision.

## Local search log

The following is the full stdout from a local replay using the base branch's `tools/biology_run.sh` in `unshare` mode. The run used one logical CPU (Xeon Platinum 8573C), a 2,000,000,000-byte address-space cap and the 600-second timeout. The runner reported 509 seconds, exit 0 for the computation and an exact interval match. The overall script returned 3 for maintainer review. Peak resident memory was 1,164,012 KiB. Hosted timing may differ.

The fields on `single triples totals` count anchor representatives, row additions, column additions, compatible joins and joins passed to the full remaining-row search, followed by CPU seconds for that case. The intermediate `single triples` lines report the anchor index, joins so far, survivors so far and elapsed CPU seconds. Lines marked `cumulative wall seconds` measure the total search time since the start of the program.

SHA-256 of `run.py` is `e4bee8a460a944a207f40bdee089d7696ed7b65bb650f97621f3c0245dc338c9`.

```text
Python 3.12.16 NumPy 2.2.6
4096 vertices, 6391824 edges, lower witness 435 pairs OK
seeds [(3199, 137135), (291, 138381)]
wide rows 7 3 24 0
wide rows 8 270 2928 520
9x9 0 0 1 1176
9x9 0 1 1 48
9x9 1 0 31 761
9x9 1 1 76 1167
9x9 2 0 660 13015
9x9 2 1 1922 23734
9x9 3 0 1551 13462
9x9 3 1 4493 35178
9x9 4 0 72 1159
9x9 4 1 180 1564
9x8 473778 5189330
cell4 0 169 23989 22068 502315
cell4 1 447 62534 55153 997071
A and B complete, cumulative wall seconds 63.723
double base 18976 1920528 8.893
double first 1920528 117606945 30.671
double both 561098 65.19
C complete, cumulative wall seconds 129.483
single triples 0 0 0 0.5
single triples 500 52369433 5212 31.26
single triples 1000 91350899 10886 55.12
single triples 1500 128646737 16557 78.68
single triples 2000 174499419 24734 105.31
single triples 2500 243331504 32054 142.61
single triples 3000 288765681 39193 168.63
single triples 3500 324437593 43333 190.17
single triples 4000 359982418 48330 210.68
single triples 4500 393502755 54594 230.1
single triples 5000 425104365 58817 248.39
single triples 5500 444939795 62102 260.86
single triples 6000 480726324 68094 283.08
single triples totals 6500 15942759 20443551 494610815 71829 292.405
D complete, cumulative wall seconds 424.672
uniform orbits 2582
uniform rows columns joins 11247253 25941379 158504513
E complete, cumulative wall seconds 508.416
PASS no 32-clique
{"interval":["30","31"]}
```
