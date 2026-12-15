# Six states, 19 through 10,000 leaves

For every unrooted binary shape at each of these sizes the certificate gives
exactly k = ceil((n-3)/5) defining characters with at most six states. The
two endpoints refer to the last size of this finite computation. This is
route (b) of the [brief](https://lefttosolve.com/biology/p/semple-steel-threshold-six-states/agent.txt).
It makes no maximality claim about what is possible beyond 10,000. The
all-n Lean problem remains separate.

## Reading a row

    python -I run.py > certificate
    python -I run.py --decode 23 114795 < certificate
    python -I run.py --decode 903 42 < certificate
    python -I run.py --decode 10000 0 < certificate
    python -I run.py --shape 28 71

The first line is a compressed family of witnesses, the second the interval.
The decoder accepts the leaf count and a zero-based unlabelled shape rank.
It requires no witness search. The last command regenerates just the relevant
rules without reading the certificate. The root has vertex number 0. Each
edge record gives the parent, child and colour, with null for pendant edges.
Leaf vertex numbers are labels. For nk at most 100,000 the decoder prints
the leaf blocks. Above that it prints each character as its explicit list
of cut edges identified by child number. Its blocks are the leaf sets of
the remaining components. Relabelling carries the result to any leaf set.

The run verifies families of rows together. For 19 to 23 it visits each
shape. For 24 to 78 it iterates over all attainable classes in a grammar
of rooted branches. For 79 to 10,000 it checks inequalities for whole
classes of the same grammar and writes parameters of explicit permutations.
This last step uses the induction below. It would be infeasible to print
one separate expanded record per shape under the output limit.

## Why this suffices

An unrooted binary n-leaf tree has n-3 internal edges by the degree sum.
If no character has different state hulls at the two endpoints of an
internal edge, contracting it preserves disjointness of the hulls in each
character. This gives another phylogenetic display. For one convex
character contract each of its disjoint connected hulls to a vertex.
Edges joining distinct hulls become a forest on the state vertices, so
at most five internal edges can be protected by that character. Hence
at least k characters are necessary, including when singletons are allowed.

Colour every internal edge once, with adjacent edges different, at most
five per colour. After deleting any one colour every internal vertex has
degree at least two. Each component therefore contains leaves, and there
are at most six components. Their leaf hulls are disjoint. Each colour is
used since 5(k-1) < n-3. Once uniqueness is proved, the lower bound also
excludes duplicate partitions.

## The one-tip construction

Choose a cherry (two leaves with a common neighbour). At their neighbour
the third branch has n-2 leaves. A branch is a leaf with uncoloured
pendant edge, or a fork with a coloured incoming edge called its stem
and two child branches. A branch of s leaves includes s-1 coloured edges.
Each branch designates one tip. Mark the colours on its path from the
parent, including the stem. A tip is clear for a colour from a vertex
if their path avoids that colour.

At a fork with stem p, after permuting child colours, require the following.

1. Both child tips are clear for p from the fork.
2. In at least one order A,B of the children, the tip of B is clear for
   the stem of A from the fork. A leaf has no stem and imposes no such test.

Choose either child tip to pass upwards. These tests imply proper colouring
and distinct colours on the marked path. They allow A to be fully restored
before opening B. In particular we never require disjoint marked paths.

Here is a proof against arbitrary competing phylogenetic trees, allowing
vertices of degree above three. When a character groups a,b together and
c,d together in a different block, convexity forces the paths ab and cd
to be vertex-disjoint. This quartet persists on restriction to any
subset containing those four leaves, suppressing degree-two vertices.
If the current restriction has a tip a at a fork u with c and d in the
two other directions, the quartet ab|cd forces a new leaf b onto the
open pendant edge of a. Any other attachment, including at u, puts u on
both paths. Adding one leaf to a restriction consists precisely of
attachment at a vertex or subdivision of an edge, as seen by deleting it.

Start with the cherry and the designated tip of the third branch. All
trees agree on these three leaves. To open a nonleaf branch at u, assume
its designated tip is the only leaf currently present inside it. Require
a present leaf in each other direction at u clear from u for its stem p,
and for every other colour at least one clear present leaf outside the
branch from u. These hypotheses hold initially at the cherry. The two
child tips are together below the p cut and the two exterior witnesses
together above it. The quartet just proved forces the missing child tip
onto the correct pendant edge, exposing the fork.

Now open A completely. If A has stem q, the initial B tip clears q.
The exterior above p supplies the other direction since q differs from p.
For any further colour except p the same exterior is available, and for p
use B's tip. Thus the inductive hypotheses hold. When opening B, the
entire A branch is available. For B's stem there is a clear tip in A
because its stem differs, and at every subsequent fork at least one
outgoing edge avoids the forbidden colour. The exterior and the original
A tip again handle all other colours. A singleton needs no opening.
Induction fixes the restriction after every insertion and ultimately
the entire labelled tree.

## Shape coverage and the small tables

Every tree has a cherry, for example at an endpoint of a longest path
in the internal tree. Removing its two leaves and using their neighbour
as the exterior gives the branch representation. All rooted branches
of size s>1 are products of two smaller branches with sizes adding to s.
For ordered children the number is Catalan(s-1), since a leaf contributes
x and the series satisfies F=x+F², giving F=(1-sqrt(1-4x))/2 by formal
expansion. The exact consecutive ratio (4s-6)/s is a counting check.
The universal checks for k>=5 permit every cherry and child order.

For ranks, order rooted branches by size, smaller child size, then
lexicographic child ranks, taking nondecreasing ranks on ties. Weight
only leaves. Move toward any side of weight more than half until there
is none. Either a unique vertex has three strictly smaller sides or
a balanced edge joins two halves. Uniqueness follows since moving
away from a centre strictly shrinks the forward sides. List the strict
triples of branch sizes in lexicographic order, then the balanced edge.
Within each block use lexicographic ranks, nondecreasing on ties, counted
by multisets with repetition. Split the earlier balanced half into its
two children to display a triple. This gives one representative per shape.

A menu lists available profiles. A profile byte is four times a colour's
load plus one if marked and two if the stem. Sorting the bytes renames
colours consistently. Each table row supplies child menu IDs and rules.
Each rule selects one entry per child, a permutation mapping the second
palette into the first, the new stem colour, and which tip passes up.
The verifier recomputes each retained profile by checking both fork
conditions and all capacities. Menus are shared only on exact equality.
Dropping options can lose a solution but cannot introduce one.

For k=4 enumerate all rooted shapes through size 11 and form all centroid
blocks. There are respectively 5,098, 11,020, 23,846, 52,233 and 114,796
shapes. The run tries cherries by walking down a branch while combining
the outside with each skipped sibling. It stores a successful address
for every rank. The first three bits are 4 plus the branch index and
the remaining bits choose children. Reading the same route constructs
the third branch at that cherry in exactly the order used by the table.

For k=5 through 15 compute all reachable menus for each size through
5k+1. Check every pair of child menus for each unordered size split,
including both orders at equal sizes. The verifier requires a nonempty
menu every time. For k=4,5 the search tries permutations with a local
load spread bound of two or one respectively. For k=6 through 15 it
reserves the new stem and a clear partner for a child stem, then pairs
remaining loads in opposite order. These are search choices only.

The byte strings use zlib then Base64. Cherry addresses and menu IDs
are unsigned two-byte little-endian numbers. Tables start at k=4.
Menu zero is the leaf. A row holds two IDs and a one-byte rule count
followed by that many rules of k+4 bytes each in the order above.
The first occurrence of a new menu assigns the next ID. At the root
use the first available entry.

## Balanced assignments for 16 through 2,000 colours

Here the witness uses a fixed permutation formula at each fork. No
small-table entries are needed. For every palette, the run checks the
following induction bounds and emits the depth limit and a table of
moves indexed by the excess h below.

Keep loads as equal as possible. In a branch of size s they consist of
floor((s-1)/k) plus an extra unit in t=(s-1) mod k high slots. The other
slots are low. Use a shortest tip path, of length d counting coloured
edges. Then 2^d <= s by binary branching, and s <= 5k+1. The program
computes D=floor(log2(5k+1)) by bit length. Maintain these invariants.

* The stem is high whenever t>0.
* At most max(0,2d-t) marks are low.

A leaf satisfies both. The program checks k>=2D+4 and, for every t,
that at least min(2,k-t) low slots are unmarked. Indeed at most
min(D,max(0,2D-t)) lows are marked. A high set of size at least ceil(k/2)
has at least two unmarked members. Within each load put unmarked slots
first, then marked slots, with the stem last in its load.

Let A have the shorter path of length a, breaking ties in favour of the
first child (after ordering by size). The new depth d=a+1. Let x,y be
the high counts of A,B and put S=x+y+1. Each matched pair of slots
defines a global colour. The first pair gets the extra cut p. In the
following counts, ignore the constant base loads of the children.

### S <= k

Use the first low on each side for p. Match all highs to opposite lows.
When y>0, match the B stem to the next A low, which is clear since
k-x >= y+1. Match the other y-1 B highs to the last available A lows,
taking marked ones first. Pair the remaining A lows followed by A highs
with the remaining B lows in order. When y=0, pair the last B low
(the stem if present) with the first unmarked remaining A slot, then
match in order. Thus B can open first. The counts permit these pairings
since x+y <= k-1. Exactly S pairs receive one unit each.

If S=k the loads are equal and the mark bound is automatic. Otherwise
p is high. Writing L for the previous number of marked A lows, at most
max(0,L-max(0,y-1)) marks remain low. The run checks this is at most
max(0,2d-S) using L <= min(a,max(0,2a-x)).

### S > k

Set h=S-k, so 1 <= h <= min(x,y). Name the child with more highs X
(the first, A, on ties), the other Y. Pair the first X high and the first
Y low for p. The Y stem is high. Pair it with the next X high if h>=2,
otherwise with the first X low. These are clear, so Y can open first.
Make max(0,h-2) further high-high pairs from the ends of the high lists.
Pair the remaining X lows with Y highs and X highs with Y lows in order.

There are enough highs since both counts are at least h. For h=1
there is at least one X low. With u,v high counts in X,Y, u+v=k+h-1.
The program checks the remaining opposite lists have equal lengths by
substitution of this sum. Precisely h pairs get two units, including p,
and all others get one. The decoder takes the flag for using an X high
for the Y stem from the low bit of the move and the further high-high
count from the upper bits. Moves are two-byte little-endian integers in
order of k, then h=1 through k-1.

The extra high-high pairs take marked highs first on both sides.
The reserved X slots are unmarked and the reserved Y high is itself
promoted whenever h>=2. Thus at least min(a-L,max(0,h-2)) marks
of A stay high. At most max(L,a-max(0,h-2)) are low. Since x>=h,
use L <= min(a,max(0,2a-h)). The program checks the resulting bound
against max(0,2d-h).

For both mark checks, the loops stop at 2d+2 in the high-count variables.
Beyond this cap the bounded expression on the left is zero. In the first
case either the old low bound vanishes or there are enough promotions
for all a marks. In the second case both terms are nonpositive.
These finite inequalities cover every child size and profile, including
cases where one child is a leaf. The maximum load is ceil((s-1)/k)<=5.
No probability estimate, rounding or unverified solver output enters
the argument.

## Prior work and scope

The largest earlier open finite claim I found was 902. The following
links refer to the biology repository. No files or results from a pull
request are required to run this certificate.

* [#117, sobrien032](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/117)
  gives the 902 endpoint with branch profiles, quartet restoration,
  balanced assignments and a large-tree swap argument. Its restoration
  and profile ideas informed this work. Here one exposed tip and ordered
  whole-branch restoration suffice, with rerooting for four colours and
  a direct high/low slot permutation for large palettes.
* [#50, jaykobdetar](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/50)
  gives 24 using packed search indices and split counting.
* [#486, xor2k](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/486)
  and [#633, Faisven22](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/633)
  give 22 and 23 using quartet patching and closure.
* [#525, npnelson](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/525)
  proposes a Lean statement for the general conjecture.

The counting bound is due to [Semple and Steel](https://doi.org/10.1006/aama.2001.0778).
See also [Huber, Moulton and Steel](https://doi.org/10.1137/S0895480102416696)
on four characters, [Bordewich and Semple](https://doi.org/10.1137/130924469)
on eventual equality and four states, [Huber, Linz, Moulton and Semple](https://doi.org/10.37236/12560)
on the three-character obstruction, [Long and Wang](https://arxiv.org/abs/2508.15533)
on small state counts, and [Li and Long](https://arxiv.org/abs/2606.06905),
Theorem 1.1 and Conjecture 7.1. Their bounds 19 <= n_6 <= 902 together
with coverage through 902 would already imply n_6=19. The advance here
is a larger independently constructed finite certificate. It does not
improve that deduction or claim a Lean proof. Code and proof developed
with OpenAI Codex.
