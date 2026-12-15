# Six states through 5,000,003 leaves

For each unrooted binary shape on 19 through 5,000,003 leaves this
certificate specifies exactly k = ceil((n-3)/5) defining characters with
at most six states each. The last size uses 1,000,000 characters and
every one has six states. The two endpoints give the last size checked
in this finite run, as in #851 and #117. This is route (b) of the
[problem brief](https://lefttosolve.com/biology/p/semple-steel-threshold-six-states/agent.txt).
There is no assertion of failure at the next size or claim of an all-n
Lean proof.

## Reading the output

    python -I run.py > certificate
    python -I run.py --decode 23 114795 < certificate
    python -I run.py --decode 68 42 < certificate
    python -I run.py --decode 69 comb < certificate
    python -I run.py --decode 5000003 comb 990000 < certificate
    cat certificate myword | python -I run.py --decode 903 word

The first line encodes the character sets as a shared tree grammar with
deterministic rules. The second gives the interval. The default checker
enumerates individual shapes for 19 to 23, products of reachable menus
for 24 to 68, and products of whole branch families for 69 onward. In
particular it does not expand one JSON record per shape. The following
addresses extract individual sets without a search.

* Through 68 use the zero-based unlabelled rank described below. The
  decoded object lists edges and actual blocks of leaf vertex numbers.
  Vertex 0 is the cherry parent. Edge fields are parent, child and colour
  with null on pendant edges.
* From 69 up, choose any cherry and any ordering of children. In myword
  put one line giving the remaining branch in postorder, with 0 for a
  leaf and 1 for a fork, without spaces. A fork pops the right branch
  then the left and pushes their join. The address has 2n-5 bits.
  Attach the final branch and the two cherry leaves at a new vertex.
  Positions in the word, starting at zero, identify vertices and their
  incoming edges. The cherry leaves can take the next two labels.
  The built-in comb uses a 0 followed by n-3 copies of 01.
* Each cut_positions entry is one character, expressed by its list of
  deleted edges. Take the leaf sets of the remaining connected components.
  The optional last argument is the first colour to print, starting at
  zero, with at most 10,000 characters per page. Every call reconstructs
  all characters and independently checks the cuts and both tip tests
  on the input word. In Python, decode_large returns the full list at once.

The address space above 68 deliberately includes repeats. Each address
has a unique parse and every unlabelled shape occurs. One can take the
least address representing a shape if a single row is desired. Transport
the partitions by the same leaf labelling as the shape.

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

## Shape coverage through 68

Every tree has a cherry, for example at an endpoint of a longest path
in the internal tree. Removing the two leaves leaves a branch with
n-2 leaves attached to their neighbour.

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

For k=5 through 13 compute all reachable menus for each size through
5k+1. Check every pair of child menus for each unordered size split,
including both orders at equal sizes. The verifier requires a nonempty
menu every time. For k=4,5 the search tries permutations with a local
load spread bound of two or one respectively. For k=6 through 13 it
reserves the new stem and a clear partner for a child stem, then pairs
remaining loads in opposite order. These are search choices only.

The byte strings use zlib then Base64. Cherry addresses and menu IDs
are unsigned two-byte little-endian numbers. Tables start at k=4.
Menu zero is the leaf. A row holds two IDs and a one-byte rule count
followed by that many rules of k+4 bytes each in the order above.
The first occurrence of a new menu assigns the next ID. At the root
use the first available entry.

For speed, equal permuted profiles need just one representative. In the
balanced search, subtracting the minimum load on each side preserves
the ordering, marks and test for balanced loads. The run restores those
offsets and verifies each concrete transition with the original bytes.

## A finite grammar for 69 through 5,000,003

Let W[m] denote all branch words with m forks, so m+1 leaves. The leaf
word is 0. At row m > 0 enumerate the disjoint union of products

    W[i] W[m-1-i] 1       for i = 0,...,m-1.

Every branch has exactly this decomposition by its children, which both
have fewer forks. Thus a proof for every pair of members of each product
checks every word. For n leaves the root row is m=n-3.

The program generates all 5,000,000 nonleaf rows. Each has two runs of
consecutive products. In the first, i <= m-1-i and the left tip passes
up. In the second the right tip passes up. In the output, grammar stores
their successive lengths as two interleaved byte streams of first
differences starting at zero. This always chooses the branch with fewer
leaves, breaking ties to the left. Compared with the shortest-tip choice
in #851 this permits a destructive merge into the larger child's storage.

The maximum marked depth at row m is bounded by one plus the bound for
row floor((m-1)/2). Starting at zero this gives floor(log2(m+1)).
The run checks monotonicity and both bounding powers of two at every row.
The heights bytes start at row zero. Each palette k from 14 through
1,000,000 uses the prefix through M=5k. Its last depth D is recorded
in depths, starting at k=14. The root checks walk all sizes in order.

Here is the second partition of the same products used to check colours.
Write the child fork counts as qk+x and rk+y with 0 <= x,y < k. Put
S=x+y+1. For q+r from 0 to 3 use the full square of residues. For q+r=4
use just S <= k. Larger base sums are impossible. This gives ten squares
and five triangles, since the number of ordered base pairs summing to
j is j+1. The run checks the total against the grammar prefix of
M(M+1)/2 products per k. The field ordered_size_splits sums these
counts over palettes, including both orientations. It counts size
splits, not individual trees.

## Checking a product of whole families

In each branch with m forks, loads are floor(m/k), with one more on
t=m mod k high colours. The remaining colours are low. The marked path
has length d, with distinct colours. Maintain the following.

* The stem is high if t>0.
* At most max(0,2d-t) low colours are marked.

The leaf has k empty slots, no stem and no marks. The following argument
uses arbitrary child profiles satisfying these conditions. Thus no
attainability assumption on any particular profile is needed.

The run checks k >= 2D+2. For each D, min_supply checks at k0=2D+2
that at least min(2,k0-t) lows are clear, using at most
min(D,max(0,2D-t)) marked lows. At fixed t extra slots above k0 are
clear in this worst-case count. If t >= k0 no low can be marked.
The run also checks the high-colour supply below separately for every k.

Name the smaller child A and the other B, with counts qk+x and rk+y
in this order. Let a be the number of A marks, L the number of those
that are low, and d=a+1. Pairing slots bijectively renames the colours.
The new stem p adds one cut to its pair. Ignore the common q+r load
in the following arithmetic.

### S at most k

Use two clear lows for p, one from each side. All highs pair to lows.
If B has a stem and y>0, give it a second clear A low, available since
k-x >= y+1. If B has a stem and y=0, use a second clear A low if
possible, otherwise a clear A high. In the latter case x=k-1 and
k-1-D >= 1. Thus B may open first. If B is a leaf there is no stem
test for B.

The counts are one stem pair, x high-low, y low-high and k-S other
low-low. The A low balance is 1+y+k-S=k-x and the B balance follows
by exchanging x,y. The run checks the affine balances at both ends of
each residue diagonal S<k. On S=k the same balances have k-S=0.
Exactly S slots get one unit, including p. At S=k all loads reset
to equal and all d marks count as low, which satisfies the bound.

Otherwise match the remaining B highs to marked A lows first. The new
low mark count is at most max(0,L-max(0,y-1)). The checker compares
this with max(0,2d-S) for every a and decomposition of S up to the
cutoff described below, using L <= min(a,max(0,2a-x)).

### S above k

Write h=S-k. Then 1 <= h <= min(x,y). Let X have the larger high
count u (A on ties), and Y the smaller v. Since u+v=k+h-1, X has at
least ceil(k/2) highs, or ceil((k+1)/2) if h>=2. After subtracting
D these leave at least one or two clear highs respectively.

Give p a clear X high and clear Y low. Give the Y stem, itself high,
a clear X low for h=1 or a second clear X high otherwise. Y may open
first. Write b=0 or 1 for using a low or high partner. The byte
high_partner[h-1] stores b once across all k. Make e=h-1-b more
high-high pairs, preferring marked A highs. Match all remaining slots
to the opposite load. The checker verifies the following balances by
substituting u+v and cancelling k.

    u - 1 - b - e = k - v - 1
    v - 1 - e     = k - u - (1-b)

Both high demands are at most h. Each side has a low when one is
needed. Exactly h slots get two units, including p, and the others
get one. Thus the new high count is h. In both cases the maximum
load is ceil(m/k) <= 5, since m <= 5k.

No marked A high is taken by p. If one is taken by the Y stem pair,
then A is Y and that mark remains high whenever e>0. Thus at least
min(a-L,e) old marks remain high. At most max(L,a-e) marks are low.
The program checks this against max(0,2d-h) with
L <= min(a,max(0,2a-h)), since x >= h.

### Why the sharing is exact

Neither mark calculation depends on k after the residue diagonal is
fixed. move_table checks every column 1 through 999,999. Column h
covers both S=h below capacity and S=k+h above it. Each palette uses
the first k-1 columns. For the depth bound G of the entire run, the
inner enumeration uses a from 0 through G-1 since d=a+1 <= G.
For h>2G+2 the run verifies inequalities that force both residuals
to vanish. Below capacity either x>=2a or y-1=h-2-x >= 2a-x.
Above capacity x>=h>2a and e>=G. These are integer inequalities.
There is no sampling, floating point computation or external solver.

The decoder implements these matchings with a list of marked slots
(stem last) and stacks of unmarked slots by load. Each slot holds the
actual cut positions. After reserving the two pairs, B's remaining
marks can be forgotten. Deal with A marks first, then unmarked highs
and finally unmarked lows. Empty slots are implicit. In particular,
when q=0 the remaining B slots simply survive unchanged paired to
empty A slots. The balances prove that even implicit slots are used
exactly once. Each fork processes at most a constant times the smaller
branch size plus the length of the other marked path and a constant.
The decoder uses no recursion on large trees. It replays the final
colouring by position, independently rebuilding the two child paths
before accepting any requested page.

## Sources and scope

This is a direct extension of
[#851, mrcoven94-1](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/851)
through 10,000. It reuses the one-tip proof, small-table code and parts
of the exposition, and adapts its high/low matching. The new finite
grammar, shared residue checks and sparse cut decoder let the same
construction cover a much larger range. No previous certificate or
literature result is assumed by the verifier.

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

The counting bound is due to [Semple and Steel (2002), Tree reconstruction
from multi-state characters](https://doi.org/10.1006/aama.2001.0772).
See also [Bordewich and Semple, Defining a phylogenetic tree with the
minimum number of r-state characters](https://www.math.canterbury.ac.nz/~c.semple/papers/BS15a.pdf),
[Huber, Moulton and Steel](https://doi.org/10.1137/S0895480102416696),
[Long and Wang](https://arxiv.org/abs/2508.15533), and
[Li and Long](https://arxiv.org/abs/2606.06905), Theorem 1.1 and
Conjecture 7.1. Combining the published preprint bounds 19 <= n_6 <= 902
with finite coverage through 902 would already give the threshold for
six states. Extending the finite construction does not strengthen that
deduction or settle the conjecture for general r. Developed with OpenAI Codex.
