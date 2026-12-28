# A matching on the bottom level gives 580,675 extra cherries

The two labelled ranked trees computed by `run.py` have **12,650,601 leaves**
and exact distance **25,301,164 in both HSPR and RSPR**. The singleton
interval measures their HSPR distance. The proposed diameter formula gives
18,975,898. The pair gives a lower bound on each diameter.

The main improvement is for RSPR, where rank swaps are allowed. Write
$t$ for the deficit from $2n-2$. We obtain

$$
\Delta_{\rm RSPR}(n)\ge 2n-38
\qquad(12{,}069{,}927\le n\le 12{,}650{,}601).
$$

At the **same deficit 34** as [#582, mrcoven94-2](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/582),
the construction increases the number of extra cherries from 66,732 to
229,543. This extends the $2n-36$ bound from 4,754,046 to 4,916,857 leaves.
Every interval in #582 grows. The 24 rows below improve the single-score
caterpillar bound by one move at 1,517,694 sizes in total, including
1,352,871 outside the ranges in #582.

There is also an asymptotic improvement. Let $K(t)$ be the greatest leaf
count for which a single ascent score with a caterpillar endpoint can give
a gap at least $2n-2-t$. For all sufficiently large integer $t$ we prove

$$
\Delta_{\rm RSPR}(n)\ge 2n-2-t
\quad\text{for every }2\le n\le \frac{1077}{1000}K(t).
$$

This improves the multiplicative constant in leaf capacity. The logarithmic
order of the diameter deficit is unchanged. Stronger HSPR-only bounds from
[#434](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/434)
and [#465](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/465)
remain available. No matching upper bound on either diameter is claimed.

## Distance lower bound

Let $N=n-1$. Internal index $i$ has rank $N-i$ for $0\le i<N$.
The root is 0. Leaves have rank zero. In a fixed auxiliary order $z$ of
the internal indices and labelled leaves define

$$
C(x,y)=[z(x)<z(y)],\qquad A(P)=\sum_{x\ne0}C(x,P[x]),
$$

where $P$ is a parent map. This is the score of
[woud420, #298](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298).
An HSPR move at $v$ promotes child $x$ to $h=P[v]$ and reattaches
the sibling beside $y$ on an edge to $k=P[y]$ spanning the rank of $v$.
The new parents of $x,v,y$ are $h,k,v$. There is no nontrivial root move.
With $B(a,b,c)=C(a,b)+C(b,c)-C(a,c)$ the score drop is
$B(x,v,h)-B(y,v,k)$. Transitivity puts each bracket in $\{0,1\}$.

For RSPR we use Theorems 2 and 10 of
[Collienne, Whidden and Gavryushkin, Ranked Subtree Prune and Regraft](https://pmc.ncbi.nlm.nih.gov/articles/PMC10830682/).
For these rooted binary trees with fixed leaf labels, a shortest path
can put all swaps of consecutive nonadjacent ranks first. The order $z$
remains fixed on rank indices. Thus after a swap a physical vertex is
scored using its new index.

### A spacing-three version of the swap argument

In the source $S$ let $V$ be the set of side cherries. Each $v\in V$
and $v+1$ share parent $v-1$. All other nonroot internal indices have
parent one less than themselves. Require $1\le v\le N-3$ and spacing
at least **three** between members of $V$. Deleting $V$ leaves one spine.
The following conditions are checked by `validate`.

* In a suffix starting at or before $\min V-1$, internal order values
  decrease with index except for $z(v)<z(v+1)$ at exactly the members of
  $V$. All pairs at index distance at least two decrease. It suffices to
  test gaps two and three, since every larger gap is a sum of these.
* Both source leaves of $v$ precede $v$ in the auxiliary order. At least
  one precedes $v+2$.
* Every source leaf of $v+1$ precedes $v$.

Consider any attainable reranking. Spine nodes preserve their order.
Each side cherry stays after all originally earlier spine nodes, its
ancestors. Thus only side cherries can be the earlier member of an
inversion. The prefix before $\min V$ stays fixed and spine nodes can
only shift left. No leaf edge into the spine loses a point, even for the
exceptional shift from $v+1$ to $v$, by the third condition. A cherry
shifting left cannot lose a leaf point either. For a cherry moving right
by $d>0$, the leaf loss is zero for $d=1$, at most one for $d=2$, and
at most two otherwise.

An internal edge can lose a point only if it now goes from $v+1$ to
$v$ at an exceptional pair. All other edges in the suffix score one,
and the only spine parent across the fixed prefix boundary is
$\min V-1$. Charge such a loss to the original cherry $v$. There is
at most one charge per index and none if a cherry occupies slot $v$.

For the original cherry $v$, let $r$ count originally later spine nodes
now before it, $e$ later cherries now before it, and $l$ earlier cherries
now after it. Its signed displacement is $d=r+e-l$. A stationary cherry
has no charge. A left mover can pay its possible internal charge with
one of its $l$ inversions. A right mover needs at most $\min(3,d)$
units for its leaves and internal charge together. When $e=0$ or $r\ge3$,
$r$ suffices.

The remaining case explains why we can use spacing three instead of
four in #582. If $e>0$ and $r<3$, a passing cherry must follow every
spine node originally between the two. Hence $r=2$, the sole passer
is $c=v+3$, and $e=1$. Only $d=3$ can require an extra unit. Then $v$
ends in slot $c$, so that slot has no internal child. The original cherry
$c$ has **no internal charge**, even if it moved left. We may spend the
inversion $(v,c)$ on $v$ without double counting it. This accounts for
all possible losses using at most the total inversion count.

A prefix of $s$ swaps has at most $s$ inversions. If it ends at $U$,
then $s+A(U)-A(T)\ge A(S)-A(T)$. The HSPR suffix must pay at least
$A(U)-A(T)$, proving the required lower bound in both graphs.

## Picking the gaps

Use the caterpillar construction of
[TheBeems, #384](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/384).
With $A(h,j)=\sum_{i=0}^j\binom hi$ (separate from the tree score), its
capacity formula is

$$
Z(s)=\max_{0\le j\le s}A(s-j,j),\qquad
K(t)=1+\sum_{s=0}^{t-2}Z(s).
$$

The program computes this by Pascal recursion and checks the seed size
independently by the spine recursion. The capacity theorem is used for
comparison only in the finite certificates.

An ordinary target branch $B(h,j)$ is empty if either argument is zero.
Otherwise in auxiliary order it has a root of height $h$, followed by
$B(h-1,j-1)$ and $B(h-1,j)$. The roots of the nonempty branches are
its internal children. It has $A(h,j)-1$ internal vertices.
The finite seed in `spine` has a distinguished chain of heights $m$
down to 1, starting with width $w=t-m$. At a forward step append
$B(h-1,w-1)$ before continuing down the chain. At a backward step
detach $B(h,w-1)$ to the front of the order and reduce the width by
one. Detached blocks occur in increasing height order. Internal indices
are assigned by decreasing height and, within a height, decreasing
auxiliary position. The vertices of height one form the bottom level.

Here is the new selection rule. In each ordinary branch visit all
splits between nonempty left and right subbranches. Each gives a gap
between consecutive bottom vertices, the last on the left and the first
on the right. At the split with parameters $(h,j)$ allow the gap if

$$
j\ge4,\qquad 2\le h\le j+1.
$$

Scan eligible gaps from left to right in auxiliary order, taking a gap
unless it touches a previously selected gap. This is a matching on a
path. Its size is maximum for these eligible gaps by exchanging the
first edge of any optimum for the leftmost available edge and repeating.

At each selected gap mark its left endpoint $a$. Insert a new vertex $v$
immediately before $a$ in **both** index and auxiliary order. Thus
$a=v+1$ after reindexing. In $T$ subdivide the incoming edge of $a$
with $v$. In $S$ give $v$ and $a$ the common parent $v-1$, replacing
one leaf of that parent. The source now has a cherry at $v$.
Nonoverlap of selected gaps gives the new spacing of at least three.

To fill free slots, scan the internal auxiliary order. At a vertex,
first consume the oldest available target slots for its source leaf
slots, then enqueue its free target slots. Start with $w+1-b$ placeholders
for initial width $w$ and $b$ backward steps. Pair those placeholders
with the remaining target slots at the end. Give each match a distinct
leaf immediately after its target parent, breaking ties by target slot.
This rematches the whole pair. It removes the three-record pattern
restriction in #582. The verifier checks the actual resulting gap and
swap conditions, so the finite claims do not presume that every such
seed works.

## Why a positive fraction works asymptotically

Use just $B(m,w)$, without backward branches, where $m+w=t$ and $w$
is a nearest integer to $t/(\phi+2)$, $\phi=(1+\sqrt5)/2$. The seed
has $A(m,w)$ leaves. Use the same height ordering and matching rule,
omitting marks among the first $w+3$ internal positions in auxiliary
order. We may use any subset of the nonoverlapping eligible gaps.
For large $t$ the bottom level has more than two vertices. Its first
vertex in auxiliary order is the youngest internal node, with two source
leaf slots. Skip any gap touching the first or last bottom vertex. These endpoint
exclusions cost at most a constant.

Before editing, just before the root of a subtree $B(h,j)$ the queue
length is $j$ plus one if the youngest internal node has not yet been
processed. Indeed it starts at $w+1$. A two-child root consumes one
net slot, a one-child root consumes zero net slots, and a complete
nonempty ordinary subtree adds one net slot, less one if it contains
the youngest node. This follows by counting target free slots, one
more than the number of vertices in a subtree, against one source
slot per vertex with the single extra at the youngest. These changes
give the stated widths on entering both children. There are always
enough slots, including at the double consumption.

Consider a selected split $(h,j)$, with bottom endpoints $a,b$ in
auxiliary order. The last bottom vertex $a$ of the left branch has
width $j-1\ge3$, since the rightmost descent preserves width.
The inserted $v$ consumes two slots and returns one, so $a$ can
consume its slot from the queue that existed before $v$. This proves
the required comparison at $v+1$. The queue has one fewer item until
$b$, which loses its source leaf slot and restores the count. Between
$a$ and $b$ are only the internal ancestors on the leftmost descent
in the right branch. Their widths, when present, descend from $j$
to $j-h+3\ge2$. Thus the temporary reduction never causes a shortage.
The intervals of temporary reduction are disjoint.

Both leaves of $v$ come from before $v$, since all placeholders have
been consumed by the unmarked prefix. The preceding bottom vertex in auxiliary order has
index $v+2$ by nonoverlap. It contributed just two target slots.
Between that vertex and $a$ all intervening old vertices have two
internal children, since this is a descent ending at width at least
three. There is no intervening insertion. Thus of at least three
slots waiting before $v$, the oldest precedes $v+2$. This proves the
early-leaf condition. The internal comparisons follow from the
decreasing bottom order with isolated adjacent reversals.

There are at most $m-1$ losses on source internal edges, at the
height boundaries. Inserting the sibling pairs adds no such loss.
All target internal edges go forward in auxiliary order, including
both pieces of each subdivision. At most $w+1$ leaves fail to contribute
one, by the placeholder count. Hence the total deficit is at most
$m-1+w+1=t$. The swap proof applies. This argument supplies lower
bounds without needing paths for the infinite family.

### Counting disjoint blocks

For a finite calculation take all subtrees of height 16 and width
$j=4,\ldots,40$. They are disjoint. Within each, take the greedy
matching independently. Let $M_j$ be its size. The function `tile`
visits the left subtree, takes the middle gap if allowed and available,
and visits the right subtree. Its Boolean input says whether the first
bottom vertex was already matched from the left. The output bit says
whether the last is matched. At height one or width one there is
exactly one bottom vertex, so the bit passes through unchanged.
For example $M_4=3$, $M_5=40$, $M_6=250$ and $M_{18}=16384$.

A path to one of these blocks takes $m-16$ steps. Exactly $w-j$
are left steps because only left steps decrease the width. This gives
$\binom{m-16}{w-j}$ blocks of width $j$. Every counted
path has positive width throughout. We can discard $O(t)$ marks to
respect the initial and endpoint exclusions. Put $\rho=1/\phi$.
Then $w/m\to\rho^2$ and $(m-w)/m\to\rho$.
For fixed $j$,

$$
\frac{\binom{m-16}{w-j}}{A(m,w)}
\longrightarrow \rho^{18+j}.
$$

Indeed $A(m,w)/\binom mw\to 1/(1-\rho)$ by the geometric tail
of successive binomial ratios, uniformly bounded by a constant less
than one for large $t$. The ratio of the two individual binomials
tends to $(\rho^2)^j\rho^{16-j}$ by cancelling factorials, also
for $j>16$. Finally $1-\rho=\rho^2$.

The leading asymptotics of #384 give $A(m,w)\sim Z(t)\sim K(t)$
for this rounding. Equivalently, the maximizer for $Z(t)$ differs
from our $w$ by $O(1)$ and bounded shifts have limiting ratio one.
Consequently the lower limit of the constructed leaf count divided
by $K(t)$ is at least

$$
1+\sum_{j=4}^{40} M_j\rho^{18+j}>1+\frac{77}{1000}.
$$

The strict inequality is checked by `asymptotic_check` with
$r=618033988/10^9$ in place of $\rho$. It verifies $r^2+r<1$
and evaluates the positive polynomial with exact fractions. No
numerical cutoff for the asymptotic statement is assumed.

## Checking the exact path

Each parent $h$ has child slots $2h,2h+1$. In $S$ a side cherry
has two leaf slots. Every spine vertex except the youngest has
internal child $h+1$ in the first slot. If $h+1$ is a side cherry,
the second child is $h+2$. All other free slots are leaves, labelled
$1,\ldots,n$ in increasing source slot order.

The permutation $F$ sends each source slot to the target slot of
that same child. This describes the entire labelled pair. The target
parent is $\lfloor F[i]/2\rfloor$ for the child in source slot $i$.
The validator checks that $F$ is a bijection and every internal
target parent is strictly older than its child. The source rule uses
every nonroot internal index exactly once. These facts give full
binary trees with the same leaves and the single root 0. The validator
checks injectivity of the internal order. The conceptual insertion
of leaves after target parents lets it compute each leaf contribution
by one strict comparison of internal positions.

For replay, name each nonroot vertex by its fixed target slot. Now
$F$ maps current slots to vertex names and $G$ is the inverse.
Visit $v=N-1,\ldots,1$. Before its turn the incoming source slot of
$v$ is still $r=2v-2-[v-1\in V]$. A move at a younger rank only
changes parents of that rank and of two younger children. In particular
it cannot move $v$. Within the turn update $r$ after each move.

For a missing target child named $y\in\{2v,2v+1\}$, let $k=G[y]$.
Its rank is below $v$'s by the validated target. Choose a current
slot $i$ of $v$ holding an unwanted child $x=F[i]$. Write $p=F[r]$,
the name of $v$. The verifier checks both parent slots $r,k$ belong
to older ranks. Thus the receiving edge spans the move rank and is
outside the subtree. The HSPR update is exactly

$$
(F[r],F[k],F[i])\gets(x,p,y).
$$

The three slots are distinct, even if the two older parents coincide.
The inverse changes at the same three names. The current tree stays
valid by the move rule. After fixing a pair, later moves preserve it
because their three changed slots all have older parents. The program
tests the two children after every turn and finally the root. This
checks equality to $T$ up to the irrelevant order of siblings.

The word `CODES[t]` records two tie choices per index $v$, starting
at bit $2v$. The low bit selects the preferred outgoing slot and the
high bit selects the first desired child. These were found by trying
orientations near the root. The verifier simply replays the encoded
path, checking each move and counting its length. Equality to the
score gap proves exact distance in both graphs. This replaces a
whole-graph BFS at the large sizes with lower and upper certificates.

## Finite consequences

Aligning two youngest cherries takes at most two HSPR moves, one
for each missing leaf. Contract the common cherry. A path on the
contracted trees lifts by treating that leaf as the entire cherry.
The higher ranks all shift together, preserving consecutive
nonadjacent rank swaps. Thus in either graph
$\Delta(n+1)\le\Delta(n)+2$. Applying this backwards from each
endpoint below gives $\Delta(k)\ge2k-2-t$ for every $2\le k\le n$.
The same argument supplies the range in the asymptotic result.

For $K(t)<k\le n\le K(t+1)$ the single-score caterpillar ceiling
is $2k-3-t$ by #384. These improvement ranges are disjoint.
Only the last row supplies the default JSON. All other rows use the
same program and a different `--deficit`.

| t | K(t) | Extra cherries | Leaves n | Exact HSPR and RSPR pair distance |
|---:|---:|---:|---:|---:|
| 13 | 277 | 3 | 280 | 545 |
| 14 | 440 | 6 | 446 | 876 |
| 15 | 696 | 9 | 705 | 1,393 |
| 16 | 1,082 | 12 | 1,094 | 2,170 |
| 17 | 1,720 | 34 | 1,754 | 3,489 |
| 18 | 2,744 | 59 | 2,803 | 5,586 |
| 19 | 4,330 | 87 | 4,417 | 8,813 |
| 20 | 6,840 | 207 | 7,047 | 14,072 |
| 21 | 10,936 | 355 | 11,291 | 22,559 |
| 22 | 17,412 | 534 | 17,946 | 35,868 |
| 23 | 27,361 | 747 | 28,108 | 56,191 |
| 24 | 43,745 | 1,510 | 45,255 | 90,484 |
| 25 | 70,078 | 2,486 | 72,564 | 145,101 |
| 26 | 111,304 | 3,712 | 115,016 | 230,004 |
| 27 | 176,840 | 7,369 | 184,209 | 368,389 |
| 28 | 283,602 | 12,252 | 295,854 | 591,678 |
| 29 | 453,368 | 18,651 | 472,019 | 944,007 |
| 30 | 717,318 | 26,899 | 744,217 | 1,488,402 |
| 31 | 1,149,228 | 50,071 | 1,199,299 | 2,398,565 |
| 32 | 1,845,088 | 81,491 | 1,926,579 | 3,853,124 |
| 33 | 2,942,878 | 123,387 | 3,066,265 | 6,132,495 |
| 34 | 4,687,314 | 229,543 | 4,916,857 | 9,833,678 |
| 35 | 7,529,540 | 377,595 | 7,907,135 | 15,814,233 |
| 36 | 12,069,926 | 580,675 | 12,650,601 | 25,301,164 |

## Reproduction and checks

Run `python3 -I run.py` with Python 3.12. For the smallest example use
`python3 -I run.py --deficit 13 --witness`. The optional three lines
are the side-cherry mask (with a final zero sentinel), internal positions
and slot permutation, enough to recover both full trees and the order
by the conventions above. The SHA-256 of these arrays in this order
(mask bytes followed by two little-endian signed 32-bit arrays) is
`cf46d301f3be0c5971fa87198e0c8ce174aee6e9a6581e947393195e263f3c94`
for the default pair. Counts use Python integers. Array entries are
bounded by $2N$ and checked against the signed storage limit. The
rational comparison uses `Fraction`. The error radius is zero.
The verifier exits with failure if assertions are disabled.

The default run took 32.20 seconds in the offline one-core Docker
runner with only `run.py` mounted. A separate run with the same image
and a 298 MiB memory cap returned the same interval and reported
241,451,008 bytes at the cgroup peak. Both optimization modes exited
with status 1.

Separate development checks included the following.

* For deficit 13, enumerating placements and relative orders of all
  three side cherries gave 556,764 legal rankings. Direct scoring
  found no drop larger than the inversion count, with equality for 21.
* For deficits 13 through 23 a separate parent-array replay decoded
  the slot updates and checked the cut child, rank inequalities, three
  changed parents and final equality.
* I reran the small-graph check from the #465 work against the authors'
  [treeOclock move code](https://github.com/bioDS/treeOclock/blob/9610046ef9ce43c253879aa978b542547d512b4a/spr.c).
  For two through seven leaves the HSPR diameters were 0, 1, 3, 4, 6, 7.
  The large proof uses the score and path in place of exhaustive BFS
  and requires human review.

## Prior work and scope

The starting implementation and swap argument are from
[#582 (mrcoven94-2)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/582).
The earlier two-leaf HSPR extension by mrcoven94-1 is
[#465](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/465).
For clarity, [#472 (mrcoven94-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/472)
is the HP square-lattice benchmark under the same contributor suffix,
a different problem. TheBeems' #434 proves the unrestricted Fibonacci
capacity and exhibits the danger of reranking. The spine recurrence
comes from TheBeems' #384 and
[lucasfreund2-cmd-2, desk 4346](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/5136455d2dd10d1a3679279eb22069771c74a564/evidence/ranked-spr-hspr-diameter/lucasfreund2-cmd-2).
The ascent score and binomial construction come from woud420's #298
and [woud420-7](https://github.com/woud420/left-to-solve-biology/tree/7a984d7a7be3a738af5122b16dc611af71f4fe78/evidence/ranked-spr-hspr-diameter/woud420-7).

For the smaller diameters and the cherry contraction argument see
[jaykobdetar #57](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/57)
on HSPR at ten leaves, t-choudhury on RSPR at
[eight and nine, #125](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/125)
and [ten, #131](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/131),
[TheBeems #232](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/232)
on eleven leaves and reranking larger pairs,
[mnewlin #242](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/242)
on a thirteen-leaf HSPR pair, and
[woud420 #296](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/296)
on HSPR at fourteen and fifteen. The present contribution concerns
large RSPR lower bounds.

For background on the related RNNI metric see Collienne–Gavryushkin
(2021), [Computing nearest neighbour interchange distances between ranked phylogenetic trees](https://doi.org/10.1007/s00285-021-01567-5),
and Collienne–Elmes–Fischer–Bryant–Gavryushkin,
[Discrete coalescent trees](https://doi.org/10.1007/s00285-021-01685-0).
The move rules and swap normal form used here come from the joint
paper with Whidden cited above.
