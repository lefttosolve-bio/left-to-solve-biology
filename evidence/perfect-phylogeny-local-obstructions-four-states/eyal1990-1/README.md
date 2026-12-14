# A seven-state obstruction with 192 characters on 279 taxa

The exact interval [192,192] counts the columns in one explicit matrix.
No tree displays the matrix. Every single-column deletion admits a tree.
For each row a single substitution suffices to obtain a display, so every
row deletion also works. All 36,672 retained character labelings are supplied.

| Binary leaf-labeled topologies after a column deletion | Number of deletions |
| ---: | ---: |
| 1 | 20 |
| 3 | 2 |
| 5 | 2 |
| 11 | 150 |
| 17 | 18 |

These are counts of unrooted binary trees, ignoring internal state choices.
The finite computation concerns at most seven states. No upper bound or
four- or five-state result is claimed. An additional argument below gives
at least 9,075,135,300 pairwise nonisomorphic obstructions with these dimensions.
The program checks one large example, not billions of matrices.

## Construction and credit

This extends the triples in [flevmas #113](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/113),
the selected subdivisions of [mt211211 #228](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/228)
and the spines and uniform routes of [woud420 #317](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/317).
The counting approach is related to [matthew-walters #364](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/364).
Here a variable subdivision pattern is recoverable from unlabelled block
sizes alone. The algorithm enumerates splits for every column deletion
in one pass using integer bit operations and independently builds explicit trees.

Take a word of length 2q containing q ones and q twos. Prepend one 1 and
append floor(5q/2)+4 ones to give lengths d_j, indexed from zero. The
submitted word is six copies of (1,2,2,1,2,1). Group j comprises a_j, b_j
and a list Z_j of d_j further taxa. Append a final group h of length one.
Use consecutive integers starting at zero in this order.

Each of the following partitions is a character. Ignore empty blocks and
give every unspecified taxon a separate singleton state.

* Separate {a_0,b_0} from its complement.
* For each j < h take the route a_j followed by Z_j. For every consecutive
  pair make that pair a block. Other blocks are the preceding groups minus
  Z_(j-1), that previous Z itself if present, and all later groups except
  a_(j+1).
* Immediately after each route put its bridge. Pair the last member of Z_j
  with a_(j+1). Group all preceding groups with b_j and b_(j+1) as a guard.
  Further blocks are Z_(j+1) and all groups from j+2 onward minus b_(j+2)
  if present.
* Separate {a_h,last(Z_h)} from its complement.

Each route or bridge uses at most d_j+5 states. The matrix has
n = 7q + 3 floor(5q/2) + 18 rows and k = 5q + 2 floor(5q/2) + 12
columns. Here q = 18.

## Distinguishing the words

Retain only columns with exactly seven nonempty states. Let P_j be the
number of taxa preceding group j. Only positions with d_j = 2 can
contribute. Each such position gives two route columns whose largest
block has size n-P_j-5. Their preceding blocks are nonempty since
there is a leading length-one group. Its bridge has largest block
n-P_(j+2)-1. To check dominance, P_j <= 7q-1, and even n-P_j-9
exceeds P_j+2 by the formula above. The padding ensures j+2 exists.

Bridge sizes are strictly decreasing with j. So are the route sizes
when counted once per position. Thus the sizes occurring at least twice
as maxima of seven-state columns give precisely the route maxima, even
if a bridge adds a third occurrence. Subtract each from n-5 to recover
all P_j at twos. Starting at P=3, read a two and advance four whenever P
is in this set, otherwise read a one and advance three. Stop after 2q
letters. This invariant survives row, column and independent state
permutations. There are binomial(36,18) words for the displayed dimensions.
As a regression check the code checks distinct signatures for all balanced
words up to length eight.

## Why arbitrary words work

Work with leaves for taxa. The hull of a block is the union of paths
between its leaves, or its unique leaf. Hulls of different blocks of one
column must be disjoint. Conversely disjoint hulls can grow into the
unassigned vertices one adjacent vertex at a time to give a display.

Initially an edge separates a_0,b_0 on the left from all remaining leaves.
At group j assume a_j and b_0 are on the left, with Z_j and all later
groups on the right. The connected union of route paths crosses this edge
and avoids the hull of the common later block (later groups except a_(j+1)).
That hull lies in a single component off the union, on the right.
Cut its attachment edge. The old left side and the whole route are now
left, while the later block remains right. The guard spans this cut
through b_0 and b_(j+1). The bridge pair must avoid the guard, forcing
a_(j+1) left with the last route leaf. This maintains the induction.
At h the final pair and its complement both span the cut, a contradiction.

For each omitted column use the following spine lists. A list joins the
first two elements under a new parent, then joins the accumulated tree
to the next element, continuing to the end. A one-element list is itself.
Write Z_j for the joined list of its leaves, and parentheses for a pair
joined in advance.

    A = a_0, b_0, (Z_0,a_1), b_1, ..., (Z_(h-1),a_h), b_h, Z_h
    B = b_0, b_1, (a_0,Z_0), b_2, ..., b_h, (a_(h-1),Z_(h-1)), a_h, Z_h

Drop the start using B and the end using A. At a deletion in group j
use A through b_j, a middle list, then B strictly after (a_j,Z_j).
For the bridge the middle is Z_j followed by b_(j+1). For route step t
(zero based), join the first t members of Z_j if nonempty, then put
b_(j+1), then the joined remaining members.

Here is a local way to check these lists for any word. First take the
all-length-one spines. In the A part each bridge pair is a cherry,
while a route pair spans only the short stretch from the preceding
cherry through b_j to the next cherry. Its earlier and later blocks
stop outside that stretch. In the B part each route pair is a cherry,
and the bridge spans the stretch between successive route cherries
across b_(j+2), a singleton of that bridge. At the join, the retained
route or bridge at j uses the side of b_(j+1) on which its two leaves
lie. The preceding bridge excludes b_(j+1) from its tail and the
following route excludes Z_j from its earlier block.

Now expand every Z of length two into a cherry. Off the join, this
only shortens retained link paths or adds a path inside the cherry.
For the extra deletion between the two Z_j leaves, place them on
opposite sides of b_(j+1) as specified above. The first route link
ends before b_(j+1), the bridge starts after it, and the path between
the two leaves crosses only the spine position of b_(j+1). In the
preceding bridge and following route, Z_j is a separate block and
b_(j+1) is a singleton. More distant columns contain these leaves
in the same outer block. Thus all retained hulls remain disjoint.

## Exact check and output

The numerical claim is checked directly, independently of the all-word
argument. Attach leaf copies to labeled internal vertices if necessary,
prune extraneous leaves, resolve multifurcations with copies of the
vertex labels, and suppress degree-two vertices. This preserves disjoint
hulls, so counting binary trees suffices. On a binary tree a split may
cut at most one block per character. This is sufficient as well, since
two hulls meeting at an internal vertex each use at least two of three
incident edges and must share an edge.

Orient splits away from leaf zero and assign leaves in order. In each
byte lane the low seven bits record states seen on a side. Intersect
both sides and remove the lowest set bit per lane. The high bit prevents
borrowing across lanes. Adding 127 per lane to the remaining low bits
flags exactly those lanes with two or more original crossings. Two
flagged columns cannot be repaired by deleting one column, even after
assigning more leaves. Keep each complete split with its sole offending
column, or mark it unrestricted. For each deletion, including a control
with none, count compatible subtrees bottom up. A leaf has count one.
For an allowed cluster sum products for its two complementary children,
requiring the first to contain the least leaf to avoid double counting.
The cluster of all leaves except zero counts the unrooted trees by
attaching zero at its root. The control count must vanish.

The explicit display check is separate. Fitch sets give candidate
labels, then direct edge counts verify them. Cutting every edge that
changes state must leave exactly one connected component per observed
state. For the additional row check free one leaf in the omitted
column, restore the column, and verify the changed value and all
components. The first and last pairs cover their four leaves, the
first step of each route covers its starting leaf if needed, every step
covers its destination, and each bridge covers b_(j+1). Each row is
checked exactly once. All checks use integers and no probabilistic tests.

Run `python3 -I run.py` with assertions enabled. The penultimate line is
JSON. The matrix is taxa by characters. Counts are in deletion order.
Decode trees and labels separately with base64 followed by zlib
decompression. Trees are JSON lists of child pairs for each deletion.
Leaves are 0 through n-1 and pair i creates vertex n+i. Suppress the
binary root to recover the unrooted tree. Labels are raw bytes, one
per internal vertex in creation order, nested first by deleted column
then retained column in ascending order. The matrix supplies leaf labels.
The final line gives the exact interval.
