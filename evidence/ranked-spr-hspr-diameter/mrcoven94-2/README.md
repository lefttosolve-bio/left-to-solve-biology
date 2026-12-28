# Rank swaps and 66,732 extra cherries

The interval measures the exact HSPR distance of two labelled ranked
trees on **4,754,046 leaves**. Their distance is **9,508,056 in both
HSPR and RSPR**. The proposed diameter formula gives 7,131,066.

The improvement concerns the RSPR diameter. At every integer size

$$
4,687,315 \le n \le 4,754,046
\quad\text{we obtain}\quad
\Delta_{\rm RSPR}(n) \ge 2n-36.
$$

This gains one move throughout that interval over the largest gap
available from a single ascent score with a caterpillar endpoint.
The new source has 66,732 side cherries. Rank swaps are legal. We
bound the score change of an entire reordering by counting inversions,
including when the side cherries pass one another.

For the comparison, [TheBeems-3, #384](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/384)
gives the caterpillar capacity at deficit $t$ from $2n-2$ as

$$
K(t)=1+\sum_{s=0}^{t-2}\max_{0\le w\le s}
              \sum_{i=0}^{w}\binom{s-w}{i}.
$$

Here $K(34)=4,687,314$ and $K(35)=7,529,540$. The program evaluates
these integers by Pascal recursion. Thus the caterpillar score ceiling
in the displayed interval is $2n-37$. The distance certificate does
not require the capacity theorem.

[TheBeems-4, #434](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/434)
and [mrcoven94-1, #465](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/465)
give stronger HSPR bounds at some sizes. Their unrestricted constructions
do not certify those bounds in the presence of rank swaps. In fact
#434 exhibits a shortcut on five leaves. This result leaves the
unrestricted HSPR Fibonacci thresholds and the leading asymptotic
coefficient unchanged. I make no claim of a matching diameter upper
bound.

## The score and the two types of moves

Use $N=n-1$. Internal identifier $i$ has rank $N-i$, for $0\le i<N$.
The root is 0. Leaf $j$ has identifier $N+j-1$ and rank zero, for
$1\le j\le n$. A parent array has root sentinel $-1$. In any tree
with these ranks, write

$$
 C(x,y)=[z(x)<z(y)],\qquad A(P)=\sum_{x\ne 0} C(x,P[x])
$$

for an arbitrary fixed injective auxiliary order $z$ on identifiers.
This is the ascent score of [woud420, #298](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298).

We use [Collienne, Whidden and Gavryushkin, Ranked Subtree Prune and Regraft,
Theorems 2 and 10](https://doi.org/10.1007/s11538-023-01244-2).
The trees are rooted binary with the same labelled leaves, all at
rank zero, and distinct internal ranks increasing towards the root.
An HSPR move at $v$ promotes child $x$ to $h=P[v]$ and grafts its
sibling beside $y$ on an edge to $k=P[y]$ spanning the rank of $v$.
The new parents of $x,v,y$ are $h,k,v$. The root allows no nontrivial
move. The score drop is

$$
 B(x,v,h)-B(y,v,k),\qquad B(a,b,c)=C(a,b)+C(b,c)-C(a,c).
$$

Transitivity gives $B\in\{0,1\}$, so one HSPR move drops the score
by at most one.

RSPR additionally allows swaps of consecutive nonadjacent internal
ranks. By Theorem 10 a shortest RSPR path exists with all swaps first.
The order $z$ stays on the identifiers. A physical internal node
occupying slot $i$ is scored at $z(i)$ even if it came from another
slot. Leaf identifiers never change.

## A sufficient condition for the whole swap prefix

Suppose the source has a spine and a set $V$ of side cherries.
For $v\in V$ the two slots $v,v+1$ have parent $v-1$.
Every other nonroot slot $i$ has parent $i-1$. The indices in $V$
differ by at least four and satisfy $1\le v\le N-3$.
Thus deleting the side cherries leaves the internal nodes on one
chain. Write $b=\min V$.

Require the following comparisons. The function `lower` checks them
on the finished arrays.

1. Among slots $b-1,\ldots,N-1$, the order values decrease with
   increasing index except that $z(v)<z(v+1)$ for $v\in V$.
   In particular $z(i)>z(j)$ whenever $j-i\ge2$ in this suffix.
   Checking gaps two and three suffices for all such differences by
   transitivity.
2. Both leaves at $v\in V$ precede $v$ in $z$, and at least one
   precedes slot $v+2$.
3. Each leaf at slot $v+1$ precedes slot $v$.

**Claim.** Under any legal sequence of rank swaps at the source,
the net drop in $A$ is at most the inversion count of the resulting
permutation of the original internal nodes.

Spine nodes keep their relative order. Every side cherry must remain
after all the spine nodes originally before it, since those are its
ancestors. Consequently all slots before $b$ are fixed, spine nodes
can only shift left or stay put, and every inversion has a side
cherry as its originally earlier member.

No leaf edge into the spine loses a point. Moving its parent left
increases the order value, with just one possible exception, a
one-slot shift from $v+1$ to $v$. Condition 3 covers that case.
A side cherry shifting left cannot lose any leaf points either,
since its original slot $v$ is never the second slot of an exceptional
pair. For a right shift by $d>0$, leaf losses are zero for $d=1$,
at most one for $d=2$ and at most two for larger $d$, by conditions
1 and 2.

For internal edges, any new loss must be on a final edge from slot
$v+1$ to parent slot $v$ for some $v\in V$. Indeed, the prefix before
$b$ is fixed, the only spine node there with children in the suffix is
$b-1$, and all other increasing-index parent-to-child pairs in the
suffix score one. At most one edge uses each exceptional pair.
Such an edge is impossible if the original side cherry at $v$ stayed
there, because it has no internal child. We may therefore charge
at most one internal loss to each displaced side cherry, using its
original slot.

For the original cherry $v$ let $r_v$ count spine nodes originally
after it that now precede it. Let $e_v$ count later side cherries
that now precede it and $l_v$ earlier side cherries that now follow
it. Its signed displacement to the right is

$$
 d_v=r_v+e_v-l_v.
$$

If $d_v>0$, its leaf losses plus the internal charge are at most
$\min(3,d_v)$. When $e_v=0$ this is at most $r_v$. When $e_v>0$,
a later cherry that passed it must still follow every spine node
originally between the two cherries. There were at least three
such nodes, by spacing. Thus $r_v\ge3$ in this case too.
If $d_v<0$, only the internal charge is possible and $l_v\ge1$.
A stationary cherry has no charge. Summing bounds the total drop by

$$
 \sum_{v\in V} r_v+\sum_{v\in V} l_v,
$$

exactly the number of inversions, counting each crossing of two
side cherries once. This proves the claim.

Each swap is an adjacent transposition, so a prefix of $s$ swaps
has at most $s$ inversions. If it ends at $U$, the HSPR suffix needs
at least $A(U)-A(T)$ moves. The total is at least
$s+A(U)-A(T)\ge A(S)-A(T)$. This argument needs no assumption that
every individual swap drops at most one point.

## Building the pair

The functions `spine`, `best` and `trees` start with the caterpillar
example of #384. A target spine can carry forward or backward side
branches. The recursion chooses the larger leaf count at each height
and width. The auxiliary order visits detached branches first and then
the spine with its forward branches. Reverse indices are assigned in
decreasing height, breaking ties by decreasing position. Leaf slots
are paired in decreasing position with a cyclic shift. These choices
provide the starting data only. The verifier recomputes the score and
all the hypotheses from the final arrays.

Here is the modification in `expand`. Use old vertex names until the
final reindexing. Write a leaf as a record (source parent, target
parent). Select a spine slot $w$ inside the last decreasing run,
put $h=w-1$, $j=w+1$, $k=w+2$, and let $u$ be the target parent
of $w$. The order has $k,j,u,w,h$ in that sequence. The three old
records and their replacements are

$$
 (h,j),\ (u,k),\ (a,j)
 \quad\longmapsto\quad
 (v,j),\ (u,j),\ (a,v),\ (v,k).
$$

Here $a$ is a source parent after $w$ in the order. The new side
cherry $v$ goes immediately before $w$ among internal nodes in both
reverse index and auxiliary order. In the source it is a second
child of $h$ beside $w$. In the target it subdivides the edge
from $u$ to $w$. The two target parents of its source leaves are
$j,k$, so the leaf from $k$ still scores at the second right shift.
Selected old slots are at least three apart, hence the new side
cherries are at least four apart. The verifier checks that edits
use disjoint old leaves. It places all leaves just after their
target parents and checks that the resulting order is injective.

This operation is designed to add two points. The old three leaf
records and new four all contribute one apiece to the gap, since
each target parent precedes its source parent. The new source
internal edge scores one, while both pieces of the subdivided target
edge score zero as did the original edge.

## Exact path and diameter consequences

The program generates an explicit path using HSPR moves alone.
It visits the ranks from youngest to oldest and tries to replace
children outside the target child pair by missing ones. It tries
alternative choices near the root. Its deterministic search order
is irrelevant to the lower bound. The independent function `replay`
starts again at the source. For every triple $(v,x,y)$ it checks
that $x$ is a child of $v$, both $x,y$ are below $v$, and the
current parents of $v,y$ are above $v$. The edge ending at $y$
therefore spans the move rank and lies outside the subtree at $v$.
It updates all three parents and finally compares every entry with
the target. Both endpoint arrays are checked for strict rank increase,
binary degrees, and the correct root. The path length equals the
score gap, proving equality in both graphs.

For RSPR, any two lowest cherries can be aligned in at most two
HSPR moves by replacing missing leaves one at a time. Contract the
matching cherry to one leaf. Every HSPR move at a surviving rank
lifts by treating that leaf as the whole cherry. Every rank swap
lifts because the higher ranks shift together, preserving consecutive
ranks and nonadjacency. This gives
$\Delta_{\rm RSPR}(n+1)\le\Delta_{\rm RSPR}(n)+2$.
Applying the inequality backwards from the certified endpoint proves
the interval of diameter lower bounds in the introduction. The
cherry argument follows [#57](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/57)
and its RSPR use in [#131](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/131).

The same program has the following additional instances. Each row
gives an exact pair distance at its rightmost leaf count $n$.
Consequently for every $K(t)<m\le n$ the RSPR diameter at $m$ is
at least $2m-2-t$. The default JSON concerns only the last pair.

| t | K(t) | Added cherries | n | HSPR and RSPR distance |
|---:|---:|---:|---:|---:|
| 13 | 277 | 1 | 278 | 541 |
| 14 | 440 | 2 | 442 | 868 |
| 15 | 696 | 3 | 699 | 1,381 |
| 16 | 1,082 | 4 | 1,086 | 2,154 |
| 17 | 1,720 | 11 | 1,731 | 3,443 |
| 18 | 2,744 | 19 | 2,763 | 5,506 |
| 19 | 4,330 | 28 | 4,358 | 8,695 |
| 20 | 6,840 | 65 | 6,905 | 13,788 |
| 21 | 10,936 | 111 | 11,047 | 22,071 |
| 22 | 17,412 | 167 | 17,579 | 35,134 |
| 23 | 27,361 | 234 | 27,595 | 55,165 |
| 24 | 43,745 | 465 | 44,210 | 88,394 |
| 25 | 70,078 | 763 | 70,841 | 141,655 |
| 26 | 111,304 | 1,140 | 112,444 | 224,860 |
| 27 | 176,840 | 2,219 | 179,059 | 358,089 |
| 28 | 283,602 | 3,675 | 287,277 | 574,524 |
| 29 | 453,368 | 5,600 | 458,968 | 917,905 |
| 30 | 717,318 | 8,100 | 725,418 | 1,450,804 |
| 31 | 1,149,228 | 14,848 | 1,164,076 | 2,328,119 |
| 32 | 1,845,088 | 24,096 | 1,869,184 | 3,738,334 |
| 33 | 2,942,878 | 36,540 | 2,979,418 | 5,958,801 |
| 34 | 4,687,314 | 66,732 | 4,754,046 | 9,508,056 |

The disjoint ranges contain 164,823 integer sizes altogether.

## Reproduction and credits

Run `python3 -I run.py` under Python 3.12. Choose any table row with
`--deficit`, for example `python3 -I run.py --deficit 13 --witness`.
The optional flag emits four lines containing the full parent arrays
S and T, order keys z, and the flattened sequence of move triples.
The SHA-256 over these four arrays in that order, as little-endian
signed 32-bit integers, is
`4a314610a437c8c862875cf98cd3d0cf97e9f488cadb1314d6592dd65971aba3`
for the default instance. All comparisons and counts use integers.
Packed arrays check their storage range, and optimization modes that
disable assertions are rejected. The interval has zero rounding error.

As separate development checks, I enumerated the source rankings
in the first two rows (85 and 12,750 rankings) and directly compared
the score drop with the inversion count. I also ran the small-graph
check from the #465 work against the authors' [treeOclock move
implementation](https://github.com/bioDS/treeOclock/blob/9610046ef9ce43c253879aa978b542547d512b4a/spr.c).
For two through seven leaves the HSPR diameters were 0, 1, 3, 4, 6, 7.
These checks are separate from the large certificate, which uses the
proved lower bound and a path in place of exhaustive BFS.

The seed generator and route search adapt TheBeems' code in #384,
which builds on [lucasfreund2-cmd-2, desk 4346](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/5136455d2dd10d1a3679279eb22069771c74a564/evidence/ranked-spr-hspr-diameter/lucasfreund2-cmd-2).
For the earlier binomial construction see [woud420-7](https://github.com/woud420/left-to-solve-biology/tree/7a984d7a7be3a738af5122b16dc611af71f4fe78/evidence/ranked-spr-hspr-diameter/woud420-7)
and #298. The branching modification and the inversion argument above
are the new parts. The Collienne–Gavryushkin reference used here is
the joint paper with Whidden cited above.
