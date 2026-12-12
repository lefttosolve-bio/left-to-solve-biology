# A minimal obstruction with exactly six states in every character

The matrix has 153 taxa and 102 characters. In every column **three states
occur at least twice and three occur exactly once**. There is no perfect
phylogeny. Deleting any column or any row restores compatibility. In fact,
for each row we give a position where changing that one entry suffices.

The interval [102,102] is the size of this explicit witness for the **six-state**
part of the problem. It gives no upper bound on witness size and makes no
claim for four or five states. Below we also give an argument for arbitrarily
large examples subject to the same multiplicity restrictions.

## Partitions

Fix an integer $p\ge4$, put $h=2p$, and write $G_j=\{a_j,b_j,c_j\}$ for
groups $0\le j\le h$, numbered $3j,3j+1,3j+2$ within the matrix. Let
$U$ and $V$ be the unions of groups strictly before and strictly after
group $p$, respectively. Put $L=U\cup\{b_p\}$ and $R=V\cup\{c_p\}$.
There are $3(h+1)$ rows and $2(h+1)$ columns.

Each column has a two-taxon link, two other blocks, and three leftover
taxa. Give the link state 1, the other blocks states 2 and 3 in order,
and the leftovers individual states 4, 5 and 6 in increasing taxon order.

* The start has link $\{a_0,b_0\}$ and blocks $U$ minus the link and $V$.
* For each $j=0,\ldots,h-1$ take the following two columns in order.
  * In $\beta_j$ the link is $\{a_j,c_j\}$. Take the groups before $j$
    excluding $c_{j-1}$ when present, and the groups after $j$ excluding
    $a_{j+1}$. At $j=0$ replace this pair of blocks by the intersections
    of the second block with $L$ and with $R$.
  * In $\alpha_j$ the link is $\{c_j,a_{j+1}\}$. The guard is the union
    of groups before $j$ with $\{b_j,b_{j+1}\}$. Take the guard and
    the groups from $j+2$ onward excluding $b_{j+2}$ when present.
    At $j=h-1$ replace this pair by the intersections of the guard with
    $L$ and with $R$.
* The end has link $\{a_h,c_h\}$ and blocks $U$ and $V$ minus the link.

In the two exceptional columns the cut leaves $a_p$ as the third singleton.
All the specified blocks have size at least two. The start and end no
longer impose a bipartition, and the cuts retain just the parts needed
in the following argument.

## Incompatibility for every p

In a display the hull of each state (the minimal subtree spanning its
observations) must be disjoint from every other state hull of that column.
This also suffices, since one can grow disjoint hulls into the remaining
vertices. We may use leaves for taxa by attaching labeled copies as needed.

The start gives an edge separating $a_0,b_0$ on the left from $c_0,b_1$
on the right, by disjointness of the link and second-state hulls. At
step $j$ maintain an edge with $b_0,a_j$ and every earlier $c_i$ on the
left, and $c_j,b_{j+1}$ on the right.

The path from $a_j$ to $c_j$ crosses this edge. In $\beta_j$ the block
of $b_{j+1}$ also contains $c_{j+1}$ and, when needed, $b_{j+2}$.
For $j=0$ use the part in $L$. Its hull misses the path, so it lies
in one component off the path, on the right. Cut the edge attaching
that component to the path. This keeps the entire old left side and
$c_j$ on the new left, and the indicated block on the right.

In $\alpha_j$ the guard now crosses the new edge via $b_0,b_{j+1}$.
At the last step use its part in $R$ via $c_{h-2},b_h$ instead, since
$h-2>p$. Its disjoint link forces $a_{j+1}$ to stay with $c_j$ on the
left. This proves the next separation. Finally $a_h,c_h$ are separated,
yet $c_{h-2},b_h$ also cross that edge in the end's third state, a
contradiction.

## Deletion trees and one-entry repairs

Build a tree from a list by joining the accumulated tree to the next
element under a new parent, starting with the first element. Parentheses
denote a two-leaf subtree. Use the following lists.

    A = a₀, b₀, (c₀,a₁), b₁, …, (cₕ₋₁,aₕ), bₕ, cₕ
    B = b₀, b₁, (a₀,c₀), b₂, (a₁,c₁), …, bₕ, (aₕ₋₁,cₕ₋₁), aₕ, cₕ

Use B when dropping the start and A when dropping the end. To drop
$\beta_j$ take A through $b_j$, then $b_{j+1},c_j$, then the portion
of B strictly after $(a_j,c_j)$. To drop $\alpha_j$ reverse those two
middle elements.

For a taxon $b_j$ choose column $2j$ (zero-based), hence the start or
$\alpha_{j-1}$. For $a_j,c_j$ choose column $2j+1$, hence $\beta_j$
or the end. Use that column's deletion tree but restore the column with
only the chosen observation free. Its remaining state hulls are disjoint.
Growing the hulls must change the free value by incompatibility. Restricting
the resulting display also proves compatibility after deleting the row.

Here is a finite check of these display assertions for **all** $p$.
The program checks all retained columns and all single free entries for
$4\le p\le25$. Suppose there is a least larger failure. In one tested
column two different state hulls intersect. A singleton leaf cannot be
in another hull, so two pairs of observed leaves of different states
witness this by intersecting paths. Ignore any freed observation.

Mark the following group indices, skipping out-of-range indices.

* Mark the four leaves' groups and their immediate neighbors (at most 12).
* For both the tested column and the tree's omitted column, mark
  $j-1,j,j+1,j+2$ if indexed by $j$ (at most 8).
* Mark $0,p,h$ and the free observation's group if present (at most 4).

There are at most 24 marked groups. Remove one unmarked group strictly
on each side of $p$ and renumber in order. This gives parameter $p-1$.
The four observations have the same state partition in the corresponding
column. All exceptions to the prefix and suffix rules and the middle
cut are preserved. The omitted column and any free observation still
correspond under the stated assignment. The induced quartet tree also
stays the same. In each list keep just the four leaves, dropping empty
elements and collapsing a pair with a single survivor. Group order,
adjacencies used by surviving pairs and positions relative to the
join between A and B are unchanged. Joining this shortened list gives
the restricted tree up to suppressing degree-two vertices. Thus the
two paths still intersect, contradicting minimality of the failure.

## Exact counts for the printed matrix

We count unrooted binary trees with labeled leaves, ignoring choices of
internal state labels. Existence of any display implies a binary one.
Trim extra terminal branches, resolve high-degree vertices with copies
of their labels and suppress redundant degree-two vertices. In a binary
tree the edge condition that at most one state per column meets both sides
of each edge suffices. If two hulls met at an internal vertex, each would
use at least two of its three directions, sharing an edge. Necessity follows
from disjointness.

Orient each split away from leaf zero. The program branches on each free
leaf. As soon as a state crosses, every other state of that column touching
one side must lie entirely there. Conflicting assignments are discarded.
This enumerates all permitted nonempty clusters. A singleton has one tree.
For each larger permitted cluster sum the products of counts for its
two complementary nonempty children, requiring the first child to contain
the least leaf of the cluster. Rooting at the edge of leaf zero gives
exactly this unordered recursion on all the other leaves, with no duplicate
topologies. All arithmetic is integer. The full matrix gives zero trees.

| Trees per deletion | Number of column deletions | Number of row deletions |
|---:|---:|---:|
| 1 | 2 | 50 |
| 3 | 4 | 6 |
| 5 | 4 | 48 |
| 11 | 92 | 4 |
| 25 | 0 | 1 |
| 43 | 0 | 44 |

## Replay and certificate

Run `python3 -I run.py` on Python 3.12 with assertions enabled. The
standard library suffices. After two histograms, the penultimate line
is a JSON object with the taxa-by-characters `matrix`, all deletion trees,
and both lists of counts in index order. For dropped column i, `parents[i]`
lists the parent of each vertex, with root parent −1. The first 153 vertices
are the leaves in matrix order. For each retained column j in increasing
order, take the next index t from `labels[i]`. Append the individual
digits in `words[t]` to matrix column j for the full vertex labeling.
The program checks tree structure, leaf agreement and connectedness by
counting edges in each induced forest. The last line gives the interval.

## Credit

Developed by @matthew-walters with Codex (gpt-6). The triple construction,
spine trees and split test build on [@flevmas, PR 113](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/113).
The repair question follows [@woud420, PR 317](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/317)
and the related subdivision work of [@mt211211, PR 228](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/228).
The contributions here are the common state multiplicities, the proof of
row and column minimality under those restrictions, and the exact counts
for every deletion in this example.
