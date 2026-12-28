# Two leaves beyond each Fibonacci threshold for HSPR

The certified quantity is the exact HSPR distance of a labelled pair on
**9,227,467 leaves**. It is **18,454,898**. This gives a lower bound on
the diameter. The proposed formula gives 13,841,197. The best single
ascent score over all pairs of this size gives 18,454,897.

More generally, let $F_0=0$, $F_1=1$ and $F_{i+2}=F_{i+1}+F_i$. For
every $t\ge5$ and $j\in\{1,2\}$ there are two ranked trees with

$$
 n=F_{t+1}+j,\qquad d_{\rm HSPR}=2n-2-t.
$$

[TheBeems, PR 434](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/434)
proves that the maximum gap of a single ascent score at these sizes is
$2n-2-(t+1)$, since $F_{t+1}<n\le F_{t+2}$. We gain one move on both
sizes at every such threshold. The comparison uses that capacity theorem.
The proof of the distance below does not need it.

| t | Fibonacci threshold | First extra leaf, n and distance | Second extra leaf, n and distance |
|---|---:|---:|---:|
| 5 | 8 | 9, 11 | 10, 13 |
| 6 | 13 | 14, 20 | 15, 22 |
| 7 | 21 | 22, 35 | 23, 37 |
| 8 | 34 | 35, 60 | 36, 62 |
| 34 | 9,227,465 | 9,227,466 and 18,454,896 | 9,227,467 and 18,454,898 |

The first two rows reproduce known distance values from
[PR 57](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/57)
and [PR 296](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/296).
The new argument counts threshold crossings during a block of moves
at rank one. It gives a uniform two-leaf extension without searching
over paths. It leaves the leading logarithmic term unchanged. No exact
large diameter or RSPR result is claimed.

## Lower certificate

Use a linear order $z$ of all leaves and internal ranks, independent
of tree rank. Write $C(a,b)=[z(a)<z(b)]$. The score of a parent map
$p$ is the sum of $C(u,p(u))$ over nonroot vertices. This is the score
used by [woud420, PR 298](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298).

In a move at $v$, promote child $u$ to $h=p(v)$ and graft the sibling
beside $y$ on an edge with $\operatorname{rank}(y)<\operatorname{rank}(v)
<\operatorname{rank}(k)$, where $k=p(y)$. The new parents of $u,v,y$
are $h,k,v$. This covers all nontrivial HSPR moves. The root has none.
Put

$$
 B(u,v,h)=C(u,v)+C(v,h)-C(u,h).
$$

It is 0 or 1 by transitivity and is unchanged by cyclic rotation of
the order. The score drop is $B(u,v,h)-B(y,v,k)$. Define the slack of
a move as one minus this drop. Thus slack is a sum of two nonnegative
integers, $1-B(u,v,h)$ and $B(y,v,k)$. Path length equals the endpoint
score gap plus total slack.

Call a vertex locked when its current parent immediately precedes it
in the circular order. A move at that vertex has first bracket 0.
Promoting that vertex also has first bracket 0. Grafting beside it
has second bracket 1. These follow by cutting the order at the locked
vertex, with its parent last. Thus a zero-slack move can neither act
at that vertex nor change its parent. This uses the frozen-edge
observation of PR 296. Children could still change through moves at
lower ranks.

### Why the two lowest ranks force two units of slack

Write $S,T$ for source and target parents. Let $r,x$ be the vertices
of ranks one and two respectively. The checker verifies the following
conditions for the two-extra-leaf pair.

1. Both vertices start locked. Cut the order with $r$ first. Call a
   vertex high if its position is at least that of $x$, and low otherwise.
2. The two source children of $r$ are high leaves. Its two target
   children are low leaves.
3. The two source children of $x$ are low leaves. Neither is a target
   child of $x$ or $r$.

Use [Collienne, Whidden and Gavryushkin, Theorem 8](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/).
For these rooted binary trees with the same labelled leaves at rank zero,
distinct internal ranks increasing to the root and only HSPR moves,
a shortest path exists with nondecreasing move ranks. Consider this path.
It starts with a nonempty block of moves at $r$, since later ranks cannot
change its children. The first move costs at least one unit of slack.
For one extra leaf this alone suffices, using the lock at $r$ and disjoint
cherries.

Suppose total slack is at most one in the two-leaf case. Every move after
the first has zero slack. The first move at $r$ cannot act on the edge
from $x$ to its parent, because both the promoted and graft-site vertices
are leaves. Thus $x$ stays locked and no move at $x$ occurs. Moves above
$x$ cannot change its children. Both original children of $x$ must
therefore leave it during the block at $r$.

Number the block's moves $1,\ldots,m$. Let $u_i,y_i$ be the promoted
and newly acquired leaves, $h_i$ the old parent of $r$ and $k_i$ its
new parent, so $h_{i+1}=k_i$. Write $H$ for the high indicator.
Since $r$ comes first, the first bracket is $[h_i<_z u_i]$ and the
second is $[k_i<_z y_i]$. The second bracket vanishes even on the first
move, since its first bracket is already zero. Consequently

$$
 H(y_i)\le H(k_i)\quad(1\le i\le m),\qquad
 H(k_i)\le H(u_{i+1})\quad(1\le i<m).
$$

For each original child of $x$, its first departure is a graft at
that leaf, with $k_i=x$ and $H(y_i)=0$. Neither departure can be the
last move of the block, because $y_m$ remains a target child of $r$.
These two distinct indices force two strict increases from $H(y_i)$
to $H(u_{i+1})$. On the other hand,

$$
 2=\sum_{i=1}^m (H(u_i)-H(y_i))
  = H(u_1)-H(y_m)+\sum_{i=1}^{m-1}(H(u_{i+1})-H(y_i))\ge 1+2.
$$

The left side counts the net loss of high children at $r$, and the
boundary term is one by condition 2. This contradiction proves the
required two units. It allows arbitrarily many intermediate grafts,
including moves after the cherry first matches.

For the default pair the score gap is 18,454,896. Adding two gives
the stated lower bound. A path of exactly that length is checked below.

## Constructing the family

We specialize the circular wire construction of PR 434 to whole
Fibonacci levels. A leaf is a wire from its parent in $T$ to its
parent in $S$. Place the leaf immediately after its $T$ parent, breaking
ties in any order. A wire takes the clockwise arc, making a full turn
for equal endpoints. Each nonroot internal vertex $v$ similarly gives
two clockwise arcs $T(v)\to v$ and $v\to S(v)$. The total number of
crossings of the cut equals $2n-2$ minus the score gap. Indeed, for
each nonroot identifier $u$ the count is
$C(u,T(u))+1-C(u,S(u))$. Every internal point has as many arriving as
departing arcs, so this count is independent of the cut.

A site is an internal vertex with unused child slots for leaves. At
the end of a level it has the same number of leaf children in each
tree, either one (single) or two (double). Disregard sites with no
remaining slots when reading the cyclic list. Begin at level 2 with
a double root and two loop wires. In the list, consecutive doubles
$L,R$ are joined by two wires $L\to R$ if nothing lies between them.
Otherwise there is one single $b$ between them and the three wires are

$$
 L\to b,\qquad b\to R,\qquad L\to R.
$$

This description includes the early case $L=R$. The following rule
preserves it. In each gap from an active site $P$ to the next $Q$
insert a new youngest vertex $v$ just after $P$ with $T(v)=P$ and
$S(v)=Q$. Visit the old gaps in circular order. Select distinct wires
$a$ ending at $Q$ and $d$ starting at $P$. For adjacent doubles use
one copy for each role. In the two gaps around a single, select the
short wire ending at the single and the bypass starting at $L$ in the
first gap, then the bypass ending at $R$ and the short wire starting
at the single in the second. Redirect the end of $a$ and start of $d$
to $v$. Also add one cycle of wires through all new vertices in order.

The old doubles become singles and the old singles disappear from the
active list. The new vertices are doubles. Each surviving single has
the two short wires to its new neighbors and the new cycle supplies
its bypass. Across a deleted single, the old bypass now joins the two
new doubles in parallel with a cycle wire. This proves the invariant
and explains the preferred and spare entries in the program. The
redirected wires together with the new internal arcs trace the original
wires, including when both ends of a bypass are redirected. Only the
new cycle adds a turn. Thus the crossing count at level $t$ is $t$.

If the numbers of doubles and singles are $d,s$, the next counts are
$d+s,d$. Starting at $(1,0)$ gives $(F_{t-1},F_{t-2})$ at level $t$,
hence $2d+s=F_{t+1}$ leaves.

### Extra vertices

For $t\ge5$ there are at least two singles, each between distinct
doubles. At each of the first $j$ singles $b$, insert a new youngest
vertex $v$ immediately after $b$ with **both** parents equal to $b$.
Replace the three displayed wires by two copies each of $L\to v$ and
$v\to R$. Distinct singles use disjoint wires, even when they share a
neighbor. The replacement wires have the same total winding as before
when counted at a cut outside this segment. The two internal arcs
$b\to v\to b$ add one turn. Thus each insertion adds one leaf and one
unit of crossing count, leaving a score gap of $2n-2-t-j$.

No leaf is placed after $b$ before $v$, since $b$ has no remaining
leaf slots. Each extra vertex is locked. Its source children lie just
after the preceding double and its target children just after the
vertex itself. With two insertions the second is $r$ and the first is
$x$. Starting at $r$, the target children of $r$ precede $x$, the
source children of $x$ precede $x$, and the source children of $r$
follow $x$. The latter children lie after a double between $x$ and
$r$. The source children of $x$ have a double as target parent.
These are precisely the threshold conditions above.

### Matching path

Undo insertions from youngest to oldest. The first insertion of each
ordinary level adds a loop at $v$. It is a shared child. Promote $a$
and graft at $d$ in one move. Contract the common cherry, naming it
$d$. Each subsequent insertion splits the current closing wire $c$
of the new cycle into a wire ending at $v$ and a fresh wire $f$ from
$v$ to the first new vertex. For an extra insertion take $a,c,d$ to
be the three wires $L\to b,L\to R,b\to R$ respectively, with $f$
running from $v$ to $R$. In both cases the inverse uses two moves.
Promote $a$ and graft at $f$, then promote $c$ and graft at $d$.
The promoted leaves recover their former parents and contracting
the common cherry as $d$ restores the old wire. Each graft is at a
leaf outside the current youngest cherry in the contracted tree.
Lifting these moves treats each contracted cherry as a single subtree.

There are $n-2$ insertions, with one one-move reversal at each of
$t-2$ ordinary levels. The total is $2(n-2)-(t-2)=2n-2-t$.
Together with the slack argument this proves equality.

## Reproduction and checks

Run `python3 -I run.py` with assertions enabled. The default uses
$t=34,j=2$. For a small example run
`python3 -I run.py --deficit 7 --extra 2 --witness`. The optional
flag prints the two trees, order positions and path instructions as
six lines of integers. Without it the program prints a digest and the
interval. All computation uses Python integers or bounded integer
arrays. There is no rounding or sampling.

Let $N=n-1$. IDs $0,\ldots,N-1$ have ranks $N,N-1,\ldots,1$.
ID $N+i$ is leaf $i+1$ for $0\le i\le N$. S and T are parent arrays
with root sentinel $-1$. The array z stores positions starting at zero.
A, C and D give the wire names $a,c,d$ by vertex, with zero in C
for a one-move reversal. The fresh leaf at $v$ has ID $N+v+1$.
The proxy table maps each still active leaf name to the subtree root
that represents it. The default SHA-256 over S, T, z, A, C, D in that
order as little-endian signed 32-bit arrays is
`28948872e19b5e4b3a92ab10c49b7dbc949b393c4bde079773d34b150a13234b`.

The verifier checks both binary trees, the order by a complete cycle
traversal, the actual score gap and all hypotheses for the extra
slack. It replays every move on the full parent array, checking rank
inequalities, the promoted child and the receiving edge in the current
tree, then compares every parent with the target. The large lower
certificate uses the ordered-path theorem and the proved inequality
in place of exhaustive BFS.

As a separate development check I compared the parent updates with
[`spr_move` in the authors' pinned treeOclock source](https://github.com/bioDS/treeOclock/blob/9610046ef9ce43c253879aa978b542547d512b4a/spr.c)
for every directed HSPR move on two through seven leaves. BFS from
each source shape gave diameters 0, 1, 3, 4, 6, 7. This check is
independent of the submitted Python replay and is not a prerequisite
for the bound.
