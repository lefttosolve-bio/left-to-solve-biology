# S100b on the square lattice | mrcoven94-2

The primary interval in `claim.json` is **[50, 51]** for the maximum number
of nonconsecutive H-H contacts of S100b. This rules out 52 and leaves
51 open. The corresponding minimum-energy interval is [-51, -50].

| Benchmark | Verified contacts | Upper bound | Source of upper bound |
|---|---:|---:|---|
| S100b | 50 | 51 | This replay |
| S100a | 48 | 50 | PR #472 |

Run `python3 -I run.py` in the supplied Python 3.12 image with NumPy 2.
Optimized mode is rejected. The verifier rebuilds its search from the
input strings using integer operations. It reads no external tables,
certificates or code. Both witnesses are checked. Only S100b is searched
for the new upper bound. The last output line gives the primary interval
with decimal string endpoints.

The inputs are the expanded strings of the
[100-mer problem](https://lefttosolve.com/biology/p/hp-2d-square-benchmark-100mers).
Credit goes to Lesh, Mitzenmacher and Whitesides (2003) for prior work on
the benchmark, to PR #472 (mrcoven94-1) for the witnesses, perimeter and
row-search method used here, and to PR #473 (147as001-1) for related work
on the same problem. This calculation uses no assumed optimum.

## Objective and geometry

A fold is an injective unit-step walk of 100 lattice sites. Consecutive
indices are bonded. Each unordered pair of nonconsecutive H indices at
Manhattan distance one counts one contact. The witness check starts at
(0,0), uses R and U for positive x and y, tests all steps and injectivity,
then counts earlier H neighbors excluding the predecessor. It obtains
48 for S100a and 50 for S100b.

For a finite cell set S write p(S) for half the number of sides facing its
complement. Counting directed sides gives p(S) = 2|S| - e(S), where e is
the number of unordered internal edges. For H sites these consist of the
39 consecutive HH bonds, counted with overlap, and the contacts C. Thus
p(H) equals 71 - C for S100a and 73 - C for S100b. Excluding p(H) at
most 21 proves C at most 51 for S100b. The next layer, p(H) = 22,
is required to decide if 51 is possible.

A singleton P inside HPH is marked Q. Each Q needs two distinct H neighbors.
Write X for every non-H cell with at least two H neighbors and K for H
together with the actual Q sites. The Q cells must form a subset of X.
Counting internal edges exactly gives

    p(K) = p(H) - sum over q in Q of (degree_H(q) - 2) - e(Q).

All subtractions are nonnegative. This calculation applies component by
component for side-connected components of K, since all H neighbors of
any Q and all adjacent Q cells are in its own K component.

Odd and even positions are one-based. The H counts by number of bonded
H neighbors follow directly by inspecting the adjacent letters, with
no wrap at the ends.

| String | Odd H with 0, 1, 2 | Even H with 0, 1, 2 | Q odd, even | H touching a chain P, odd, even |
|---|---|---|---|---|
| S100a | 2, 13, 13 | 1, 13, 13 | 4, 5 | 15, 13 |
| S100b | 2, 13, 13 | 1, 15, 12 | 4, 4 | 15, 15 |

The final H at index 100 has one bonded H neighbor and no P neighbor
in both sequences. Each other H has two chain neighbors. A site carrying
an H with j bonded H neighbors must have H degree at least j and at
most four minus its number of bonded P neighbors. For S100b at most
13 of each color can therefore occupy degree-four sites. Conversely
each such site must use one of these 13 indices. The partial placement
search tracks how many of these indices may be spent on boundary cells.

The maximal H lengths in order are

    a   1 2 3 5 2 2 2 5 10 2 7 7 1 3 1 2
    b   2 4 3 2 2 4 6 6 1 2 11 3 2 1 1 3 3

A connected H component contains whole runs. Its population is a subset
sum of their lengths, and there are at most 16 and 17 components,
respectively. The HQ block lengths after marking singleton P sites are

    a   4 12 2 30 7 5 4
    b   2 4 14 6 6 16 8 5 3

Both total 64. Each K component contains whole blocks. The longest
P runs have lengths 11 and 9, so consecutive H runs can only be joined
across distances at most 12 and 10. There are two internal HPPH gaps
for a and five for b. Neither string has an HPPPH gap. Each HPPH
requires two distinct adjacent sites of opposite colors outside K
and a path between the flanking H sites. A complete realization of
H and Q respects all H runs, including their ordering and adjacency.

A run of ordinary P can only use one connected component of the
complement of K. In particular it cannot use a cavity smaller than
its own length. The same argument for the complement of H applies
to every P run, including Q. An isolated non-H cell can host only
a singleton P here, and a two-cell cavity can host at most a pair
of singleton P sites or one length-two run. No shorter terminal
run invalidates this reasoning. Empty cavities are allowed. Searching
the individual runs independently relaxes mutual avoidance across
different runs and cannot exclude an actual fold.

## Reduction to a strip

For a connected set with bounding box width w and height h, each
of its w columns and h rows has a run. Counting both ends of every
run in each direction gives w+h at most p. The area is at most
floor(p squared / 4). Half-perimeters add over components, and the
same area inequality follows for unions by summing squares. Every
extreme row and column of a K component contains H, since a Q alone
there would have at most one H neighbor. An interior H-free row has
a Q with H immediately above and below, ruling out two consecutive
empty H rows. The same holds for columns.

If K is disconnected let d be the least component half-perimeter.
Then 3 <= d <= 10 by the block lengths and the total budget.
Write a = floor(d squared / 4). If a + floor((21-d) squared / 4)
is below 64 the split is impossible. Otherwise remove such a component.
At most a sites were lost. Remaining H have half-perimeter at most
21-d by the component identity. At least 37-a required boundary H
and Q sites remain in total, and there are between 55-a and 56 H.
Translate the remaining component boxes so their x intervals are
consecutive and disjoint and their y intervals likewise, in the same
order. Diagonally consecutive boxes create no new side contacts.
H boundaries and all actual Q sites persist. Extra X sites can only
help. This step drops all color and chain tests. Swapping axes gives
width at most floor((21-d)/2). The small uncolored bitset DP excludes
all these possibilities for d = 3, 4, 5, 6 and Q thresholds 0 to 9.

Connected K fits, after a possible axis exchange, in a strip of width
10, with actual width at most height. The H box equals the K box and
contains all of X. The connected search also admits extraneous layouts.
No check assumes H itself is connected.

## Dynamic program

The transition from H row x to y costs the number of runs in y plus
the number of cells in y absent from x. This counts each horizontal
run and each start of a vertical run exactly once. The initial x is
zero. The last H row is nonempty. An intermediate zero row is allowed,
but consecutive zeros are forbidden. After a row of k H, j more nonempty
rows require at least j horizontal runs. With remaining budget d, each
has at most min(width, k+d-j) H. Maximizing j times this bound over
0 through d gives the area test, still valid with isolated zero rows.

Two pending masks for the current row distinguish sites whose status
depends on the next row. The first contains H with H above and on both
sides. The second contains non-H with exactly one H among those three
directions. Intersecting them with the next H row completes the interior
H and late candidate counts. Non-H cells with at least two known H
neighbors count as ready immediately. No cell scores twice. The absent
row below the last H contributes nothing. The small DP encodes exact
interior counts i and candidate thresholds q at bit 64q+i. At most 56
interiors occur. The downward closure by shifts of 1, 2, 4 and 8 fields
allows any threshold up to the achieved count since a transition can
add at most ten candidates. The sorted loop breaks are valid because the
area bound is nondecreasing in both its arguments.

The large DP packs the pending masks into their union t since its H
and non-H parts separate them. Reflecting x and t together preserves
all uncolored suffixes. The state records this canonical pair, the
population placed and the remaining budget. The forward pass keeps
the greatest reachable budget for each population and pair, then
includes all smaller budgets passing the area check. This is a
superset. The backward pass minimizes additional interiors for each
candidate threshold 0 to 8. Terminal costs are zero for threshold zero
and infeasible otherwise. The transition adds completed interiors and
subtracts ready and late candidates from the requested threshold,
clamping at zero. A cost at least 63 can never be feasible. Even 63
plus 56 fits an unsigned byte. A second forward pass retains every
edge capable of joining some prefix and suffix with at most 26
interiors and at least eight candidates.

Unit steps alternate checkerboard color. The colored graph counts H,
candidate thresholds capped at four, and interior totals by color.
The first color is even columns on the incoming row, so late scores
on the preceding row use the opposite parity. Moving down swaps the
two phases. A horizontal reflection in the ten-column strip swaps
them again. Both quotas are symmetric. At the end 56 H, neither
color exceeding 28, gives 28 each. The suffix test at the last edge
requires all eight candidate credits, hence four each. Each path
keeps the actual row and the reflection flag. Dead suffixes drop
out by counting paths to the common terminal. If an edge ends at a
nonterminal vertex with no possible continuation, that edge can only
add a spurious prefix. Any such extra paths would be harmless. For this
input all accepted paths have the required H population.

The empty-row layer follows the nonempty-row layer at each intermediate
population. This gives a topological order since two empty rows may not
be consecutive. The initial zero mask has no pending sites. There is no
final empty-row transition. The uncolored transition lists are grouped by
source and sorted by the minimum budget needed for that row and the area
after it. Sorting and deduplication share states while retaining every
eligible incoming and outgoing edge.

## Recombination and chain

For each live vertex count paths from the root and to the terminal.
Along an edge the first count cannot decrease and the second cannot
increase. Thus each root-terminal path crosses exactly one edge
where the first changes from at most the second to greater. Enumerate
both sets of half-paths and combine all pairs across each crossing
edge. A reflection on an edge maps the entire prefix into the child's
coordinates, or the suffix back into the parent's coordinates. The
crossing row belongs to the lower piece. The row immediately above
it is fixed by the source vertex, independent of the prefix. This
allows each piece to compute its X exactly using one neighboring row.

For the symmetry test, the XOR of all prefix reflection flags maps
the upper piece to its original horizontal orientation. XOR with the
crossing flag does the same for the lower piece. This distinction matters
because the halves are stored in different coordinate systems. The
local geometric tests can instead reflect the entire upper piece into
the lower frame, including the crossing row in that frame.

Translate to touch column zero. Among the four horizontal and vertical
reflections in the actual box, retain a representative whose row list is
lexicographically least. The lookup test compares the top row with both
extremes and their mirrors, relaxing the bottom comparison when a suffix
is empty. When at least three rows are available on each side it compares
three-row prefixes as well. Using only these prefixes can leave extra
ties. A width-w mirror is a ten-column reversal shifted right by 10-w.
This works on concatenated ten-bit fields too, since the unused low
bits of each reversed row vanish. Axis exchange permits restricting
width to be at most height. The local tests are translation invariant.

For S100b define N to be H adjacent to X and D to be N adjacent to
another N. The sequence has QHHQ at 17..20, 20..23, 60..63 and
80..83. All eight intervening H must be in D. At least seven
different X must touch D, and the center at 20 must have two D
neighbors. On the cut the half test permits every opposite H
to be in N and D and every opposite non-H to be in X. This can
only increase those three scores. An X with exactly two H neighbors
would force both if selected. Since there is no QHQ, every H
touching two or more such forced candidates requires at least one
omission. Each omitted forced candidate can resolve at most two
conflicts. Thus twice the X count minus the conflict count must
be at least 16. Ignoring conflicts across the cut is safe. The
four fields are capped per half at 16, 7, 8, 1. Adding the
two signatures and biases 16, 9, 8, 1 makes the threshold bits
32, 16, 16, 2 exactly. The maxima 48, 23, 24, 3 fit their fields.

The array search begins at H84. It places segments 74..91, 59..64
and 4..27. The first two P of the bridge from H84 to H87 are P85
and P86. If one color has exactly four X, all four must be Q and
ordinary P cannot use them. The code propagates possible positions
back from H87 through two free sites to H84. All ordinary P placed in
this array search occur in HPPH gaps. Each must touch a flanking H,
so one exterior layer suffices. The padded positions use stride 16
with original columns 2 through 11, allowing columns 1 through 12.

The domains indexed 0 through 8 are H, X, interior H, boundary H,
N, D, N of H degree at most two, X touching D, and X touching at
least two D. An ordinary P uses the free mask. H59, H84 and H87
need both a Q and an ordinary P neighbor. The two H between each
linked pair of centers need D. Positions 17, 23, 60, 63, 80 and 83
need X touching D, and position 20 needs two such neighbors. All
other roles are relaxed to their corresponding domain. A new segment
tries every allowed start of the proper parity, and each continuation
tries four steps. It suffices to test collisions with indices of the
same parity. A plain H placed on the boundary spends one unit of
the corresponding color's unused interior allowance. If a batch grows
beyond the working limit, every board still present is sent directly
to the scalar check. This limit never excludes a board.

The scalar check places all 64 H and Q indices without reuse, with
their colors and a previously placed chain neighbor when available.
Across each ordinary P gap it first tests reachability through non-H
cells. At completion it checks each run by self-avoiding search
outside the chosen core. Partial checks may accept spurious boards.
Any surviving board aborts the proposed bound. The scalar
predicate must accept both verified walks with all H and Q positions
pinned. The S100b-specific cut tests are checked at every split of its
witness. The array search must also accept the S100b witness board.
No pins are used for exclusion. A bit stride of 39 and origin offset
14 in each direction accommodate the ten-column board, at most 20
rows and every gap traversal, including the shorter terminal tails.

## Integer ranges and conclusion

The width-ten masks have 1,024 values. Checkerboard state fields use
five bits for one H count (at most 28), three each for the two X
thresholds (at most four), and four each for the interior counts
(at most 13). The low 20 bits hold these fields. The uncolored
state identifier above them is carried in a signed 64-bit word.
All masks, shifts, budget indices and path multiplicities are
integer operations. At most 42 edges leave H, so |X| is at most
21. The byte counts in the full-board filter cannot wrap. Each
infeasible DP cost starts at 63 and can accumulate at most 56.
Path counts use signed 64-bit accumulation with fewer than 2^31
edges and per-layer checks below 2^31. Prefix counts cannot exceed
the number of complete paths on the live graph. The cut sum of
prefix times suffix counts must equal the root count. Extent and
index checks abort on an unsupported size.

The search rebuilds 2,049,261,379 paths before symmetry reduction.
They include translated and reflected layouts and relaxed cases.
Exhaustion excludes every realization with p(H) <= 21 for S100b.
Integrality gives p(H) >= 22, hence C <= 73 - 22 = 51. Together
with the checked 50-contact walk this proves the primary interval.
Neither benchmark is claimed solved exactly.
