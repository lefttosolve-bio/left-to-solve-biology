# The exact maximum saving from rank swaps

For a pair of ranked trees on the same $n$ labelled leaves, let $H$ be HSPR distance and $R$ be RSPR distance, which also allows rank swaps. The following is a proposed solution to the one-move gap left by [CaseyRDolan in #682](https://github.com/CaseyRDolan/left-to-solve-biology/blob/f316eb9402623d1ab53f5b84b5a798fae287c7ef/evidence/ranked-spr-hspr-diameter/CaseyRDolan-1/README.md#L7-L26).

**Theorem.** For all $n\ge 2$,

$$
G(n)=\max_{S,T}\big(H(S,T)-R(S,T)\big)=
\begin{cases}
n-3 & n\in\{3,5,7\},\\
n-2 & \text{otherwise}.
\end{cases}
$$

At every size, two rankings of one labelled topology attain the maximum. The difference is taken on the **same pair** before maximizing. The proof gives these distances explicitly.

| Leaves | HSPR | RSPR | Saving |
|---|---:|---:|---:|
| $2k+2$ for $k\ge 1$ | $3k$ | $k$ | $2k$ |
| $2k+5$ for $k\ge 2$ | $3k+5$ | $k+2$ | $2k+3$ |

For every odd $n\ge 9$ the HSPR distance in the second row exceeds the proposed diameter $\lfloor 3(n-2)/2\rfloor$ by one. The exact general diameter remains a separate question.

**Scope and attribution.** [#682](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/682) gives the universal upper bound, examples saving $n-3$ for $n\ge17$ and the small maxima. [#624](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/624) gives a saving of six at eight leaves. The contribution here is the construction attaining the upper bound at all remaining sizes and the lower bound on every horizontal path between its endpoints. Prior nine-leaf diameter computations include [#39](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/39), [#125](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/125) and [Kang](https://doi.org/10.5281/zenodo.24810700).

## Reproducible distance claim

Run `python3 -I run.py` under Python 3.12. The interval in `claim.json` refers only to $H(S,T)=11$ for this nine-leaf pair, so $\Delta_H(9)\ge 11>10$. Each row gives the parent ranks of leaves 1 through 9, followed by those of internal ranks 1 through 7. The root has rank 8.

```text
S   1 1 2 2 3 3 5 5 7    7 4 4 6 6 8 8
T   3 3 1 1 2 2 4 4 6    5 5 6 7 7 8 8
```

All states retain exact labels and use integer arithmetic. Hash sets compare complete keys. No distance is rounded or inferred from sampling. The proof below justifies restricting the HSPR search to nondecreasing move ranks.

For HSPR, the program uses states (current rank, full labelled tree). A horizontal
move at that rank costs one. Advancing to the next rank costs zero and
requires both target children in place, since higher moves preserve this
child set. All paid moves remain available even when advancement is
possible. At the root every lower child set is correct, forcing the last
two children as well. The deque places free steps first and paid steps
last, so the first removal of a state gives its minimum distance. The
first terminal state costs 11 after 110,779 settled states.

For RSPR, swapping consecutive ranks is legal precisely when they are
not joined by an edge. Swapping each listed rank with its successor,
in order 1, 2, 4, 6, takes S to T and preserves the unranked labelled
tree. All moves are reversible. The unrestricted RSPR balls of radii
two from S and one from T have 1,782 and 63 elements and are disjoint.
Any path of length at most three would meet both balls at one vertex.
Thus RSPR distance is exactly four.

For each n from two through seven, merging arbitrary pairs of current
components enumerates every ranked tree exactly once. A common leaf
permutation preserves distances, so sorting source leaf parents suffices
provided all labelled targets remain. Each source gets one bit. At
round d a target's mask records exactly the sources within d steps,
by taking the union over itself and its neighbours at round d−1.
The first round when every mask is full gives the diameter. The results
0, 1, 3, 4, 6, 7 match Collienne, Whidden and Gavryushkin,
[Ranked Subtree Prune and Regraft](https://doi.org/10.1007/s11538-023-01244-2)
(2024).

As a separate development check, I compared the Python move generator with `hspr_neighbourhood` and `rspr_neighbourhood` from [treeOclock at 9610046](https://github.com/bioDS/treeOclock/blob/9610046ef9ce43c253879aa978b542547d512b4a/spr.c). All 59,602 trees through seven leaves agreed, including multiplicities, across 1,757,274 directed HSPR moves and 1,880,370 directed RSPR moves. The sandbox program needs no C library.

A separate unrestricted breadth-first search from $S$ reached all 57,153,600 labelled trees. Exactly six are at distance 11, including $T$. The [supplementary note](../../../notes/ranked-spr-hspr-diameter/n8butcher-debug-1.md) includes the full-graph search as well as two checks of the general argument. The Python program generates a potential table and checks (2) by independent child substitutions. The note also includes a standalone Lean 4 proof of the block inequality and its sum, under stated hypotheses. The full theorem is submitted for mathematical review.

## Moves and path order

These are the moves and the conclusions of Theorems 2, 8 and 10 of [Collienne, Whidden and Gavryushkin (2024)](https://doi.org/10.1007/s11538-023-01244-2). For completeness, here are direct proofs of the ordering steps.

Take rooted binary trees with distinct leaf labels at rank zero and distinct internal ranks from 1 through $n-1$ increasing toward the root. Identify an internal node by its rank and use a separate set of leaf names. Let $p$ map each nonroot vertex to its parent and let $r(t)$ denote rank.

Write $H_i(x,y)$ for the move at a nonroot internal vertex $i$ with $p(x)=i$ and $r(y)<i<p(y)$. Let $h=p(i)$ and $j=p(y)$. The three simultaneous assignments are

$$
p'(x)=h,\qquad p'(i)=j,\qquad p'(y)=i.
$$

Here $x$ is the **promoted** child. The subtree pruned and regrafted in the paper is the other child of $i$. The identification in Theorem 2 is $i^+=h$, $i^-=x$, $j^+=j$, $j^-=y$. We allow $h=j$, in which case the middle assignment leaves its old value intact. The inverse move is $H_i(y,x)$.

For consecutive internal ranks $k,\ell=k+1$, comparability is equivalent to the single edge $p(k)=\ell$. Thus exchanging incomparable ranks agrees with the source's rule. With $s=(k\ \ell)$ fixing every other vertex, the swap sends $p$ to $s p s$. This operation is its own inverse. In particular, the root never moves. At incomparable $k,\ell$, all four children have rank below $k$ and both parents exceed $\ell$. For initial children $\{a,b\},\{c,d\}$ respectively, the simulation

$$
H_k(a,c),\quad H_k(b,d),\quad H_\ell(k,a)
$$

is legal. After the first two moves $k$ has children $c,d$ and $\ell$ has children $k,b$. Vertex $a$ is at the former parent of $k$. The last move puts $k$ at the former parent of $\ell$ and $\ell$ at the former parent of $k$, with children $a,b$. This works even for a shared parent.

### Sorting horizontal moves

Use right-to-left function composition. For $\sigma=(x\ i\ y)$ the move $H_i(x,y)$ sends $p$ to $p\sigma$. Consider two consecutive moves $H_k(u,v), H_i(x,y)$ with $k>i$. Write $\tau=(u\ k\ v)$. Their endpoint is $p\tau\sigma$.

All parent entries changed by the first move have old and new values at least $k$. Consequently the predicates $p(t)=i$ and $p(t)>i$ are unchanged for every nonroot $t$. The lower move is already legal before the higher one. Perform it first. The move

$$
H_k(\sigma^{-1}u,\sigma^{-1}v)
$$

is now legal since $\sigma$ permutes only vertices of rank below $k$ and $(p\sigma)(\sigma^{-1}t)=p(t)$. Its endpoint is $p\sigma(\sigma^{-1}\tau\sigma)=p\tau\sigma$. This includes all possible overlaps of the two triples. Repeating the replacement strictly decreases the number of inversions of the horizontal rank sequence until the sequence is nondecreasing. Each replacement preserves length, so a shortest path stays shortest. In particular, higher moves leave a completed lower child set unchanged. This gives Theorem 8 in the form used here.

### Moving swaps to the beginning

Suppose $H_i(x,y)$ is followed by a legal swap at $k,\ell=k+1$. Write $q$ for the intermediate parent map. Thus $q(k)\ne\ell$.

If $p(k)\ne\ell$, swap first and then apply $H_{s(i)}(s(x),s(y))$. The child condition follows by relabelling. The two strict inequalities for the graft follow from the edges $y\to i\to p(y)$ in $q$, which stay increasing after the legal swap on $q$. The endpoint is the same because relabelling carries the three assignments to their relabelled versions.

If $p(k)=\ell$, the first move must alter the parent of $k$. The case $y=k$ would require $k<i<\ell$, so exactly two cases remain.

* If $i=k$, let the initial children at $k,\ell$ be $\{x,a\},\{k,b\}$. Put $h=p(\ell)$ and $j=p(y)$. The condition $q(k)\ne\ell$ forces $j>\ell$. Use $H_k(a,b)$ followed by $H_\ell(k,y)$. The first move gives children $\{x,b\},\{k,a\}$ with $k$ still under $\ell$. The second gives $\{x,b\},\{y,a\}$ and parents $h,j$, exactly the desired endpoint.
* If $x=k$, then $i=\ell$. Let the initial children at $k,\ell$ be $\{a,b\},\{k,c\}$. Put $h=p(\ell)$ and $j=p(y)$. Here $r(y)<k$ because $y\ne k$ and $r(y)<\ell$. Use $H_k(a,c)$ followed by $H_k(b,y)$. The first move gives children $\{b,c\},\{k,a\}$. The second gives $\{c,y\},\{a,b\}$ and parents $j,h$, exactly the desired endpoint.

These replacements decrease the ordered pair consisting of the number of swaps and the number of horizontal-before-swap inversions, in lexicographic order. They preserve length. They therefore put all swaps first, even if the initial path has only two moves. This proves the form of Theorem 10 needed for the upper bound. The number of swaps can decrease in the process, so the proof must count swaps on the resulting path, as we do here.

## Universal upper bound

This argument adapts [CaseyRDolan, #682](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/682), using the routing method of [woud420, #298](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298).

Take a shortest path for $R$ with its $s$ swaps first, reaching $U$, and its $t$ horizontal moves last. Put $m=n-2$. The permutation $\pi$ taking the $m$ nonroot internal ranks in $S$ to the corresponding ranks in $U$ has $c$ cycles, counting fixed points. A transposition changes the cycle count by one, hence $s\ge m-c$. It suffices to prove $H(S,U)\le 2m-c$, since then

$$
H(S,T)-R(S,T)\le 2m-c+t-(s+t)\le m.
$$

### Counting closed routes

At each nonroot internal vertex designate a first and a second child, consistently in the two rankings of the common topology. Direct source edges downward and destination edges upward. Join the two copies of each leaf, source to destination. Leave root branches as two separate starts and two separate ends. Add a link at each nonroot rank from the destination vertex to the source vertex of that rank.

At a source vertex route the parent input to the first child and the link to the second child. At a destination vertex route the first child to the parent output and the second child to the link. Each edge now belongs to an open or a closed route. Starting at link $r$, descend the second branch and then first branches to a leaf. The other copy retraces this path up to the corresponding vertex at rank $\pi(r)$ and uses that link. Thus the number of closed routes is $c$, since every closed route needs a link.

### Contracting one rank

At the lowest remaining rank $V$ the ordered children on the two sides are leaves $(x,y)$ and $(u,w)$, possibly coinciding across sides. Write $S_i$ and $T_i$ for the exterior slots initially occupied by $i$ on the two sides. Slots at a common parent remain distinct. At $V$ use the listed moves (promoted child, graft site), then contract the common pair to a single leaf. Leave all surviving routing choices in place.

| Coincidences | Moves at $V$ | Connections before and after contraction | Closed routes lost |
|---|---|---|---:|
| none | $(x,w),(y,u)$ | $S_V\to T_x$, $S_u\to T_V$, $S_w\to T_y$ | 0 |
| $x=u$ only | $(x,w),(y,x)$ | $S_V\to T_V$, $S_w\to T_y$ | 0 |
| $x=w$ only | $(y,u)$ | $S_V\to T_y$, $S_u\to T_V$ | 0 |
| $y=u$ only | $(x,w)$ | $S_V\to T_x$, $S_w\to T_V$ | 0 |
| $y=w$ only | $(x,u)$ | $S_V\to T_x$, $S_u\to T_V$ | 1 |
| $x=u, y=w$ | none | $S_V\to T_V$ | 1 |
| $x=w, y=u$ | none | $S_V\to T_V$ | 0 |

To derive the connections, trace the source input to $x$, the link to $y$, $u$ to the target output, and $w$ to the link. For disjoint pairs the two moves put $x$ in the old slot of $V$, $y$ in that of $w$, and $V$ in that of $u$. For $x=u$ alone the first move removes $x$ and the second brings it back. In the final two rows the link forms a cycle in matching order and lies on a passage between the slots in reversed order.

Every exterior path connects as before, including paths passing through the piece several times. The only lost cycles lie entirely inside it. The number of moves plus cycles lost is at most two per rank. The final two leaves have no link, so all $c$ cycles have disappeared. Lifting each contracted move by restoring lower subtrees gives $H(S,U)\le 2m-c$.

## Even construction and the repeated inequality

For $n=2k+2$, $k\ge1$, arrange the nonroot internal ranks in pairs

$$
 a_i=2i-1,\qquad b_i=2i,\qquad 1\le i\le k.
$$

Start with a pair of leaves $Y_1$ and $k$ disjoint fresh pairs of leaves $X_i$. In the source, the children of $a_i$ are $Y_i$ and those of $b_i$ are $X_i$. Put $Y_{i+1}=\{a_i,b_i\}$, with the final pair under the root. In the target exchange $a_i,b_i$ for every $i$. The preceding pairs are unordered, so the target child sets are simply $X_i$ at $a_i$ and $Y_i$ at $b_i$. The two ranks in each pair are siblings, so these swaps give $R\le k$.

### Why the blocks cost at least three moves each on average

By the sorting argument, choose a shortest horizontal path in nondecreasing rank order. Call all moves at rank $r$ its phase, possibly empty. The child set of $r$ must be final at the end of that phase, since higher moves cannot change it. Group the two phases at $a_i,b_i$ into block $i$.

To allow for the odd construction below, take the following slightly more general initial conditions. The pairs $Y_1,X_1,\ldots,X_k$ are disjoint and lie below the ordinary ranks. Their members can be completed subtree roots and need not start at their nominal parents. The ordinary ranks still have their original parents. At the start of block $i$, write $a=a_i,b=b_i$. Both have the same parent $h$, namely $a_{i+1}$, or any common higher parent in the last block. No earlier move can change the parents of $a,b$.

### Accounting for work done in advance

Let $D_i$ count the elements of the pairs $X_j$ for $j\ge i$ whose current parents differ from $b_j$. Set $L_i=1$ if **both** child sets at $a,b$ already equal their targets, and zero otherwise. Put $D_{k+1}=L_{k+1}=0$. If block $i$ uses $c_i$ moves, we claim

$$
 \boxed{\quad c_i+D_i+L_i\ \ge\ 3+D_{i+1}+L_{i+1}.\quad} \tag{1}
$$

Write $x$ for the number of elements of $X_i$ initially at $b$ in this block. Each must be grafted to reach the lower rank $a$. Count its first graft. Also count the first graft of each future element of $X_j$, $j>i$, that begins this block at $b_j$ and ends it elsewhere. Its original parent is too high for promotion within this block. Calling the latter count $f$, we have counted $x+f$ distinct moves and

$$
 D_{i+1}\le D_i-(2-x)+f.
$$

### The extra move

In an empty block $x=f=0$, $L_i=1$ and $L_{i+1}=0$, since $a,b$ remain under $h$. Otherwise we need at least one additional move. If $b$ moves, its final graft is in $Y_i$, hence uncounted. If only $a$ moves, its final parent cannot be $b$, whose final children exclude $a$. The last graft at $a$ therefore brings an element of $X_i$ from outside $b$. If it started at $b$, an earlier graft already removed it, so this last graft is additional in either case.

### When the next pair has also been finished

When $L_{i+1}=1$, both $a,b$ end under $b_{i+1}$, away from $h$. Thus $b$ moves. We need two extra moves in total. A graft of $a$ at $b$ gives the second, in addition to the final graft of a member of $Y_i$. Otherwise $a$ must itself have moved. If its final graft comes from outside $b$, that graft is extra as above.

If the final graft at $a$ comes from $b$, the phase at $b$ starts with $a$ as a child. Vertex $a$ must be promoted during this phase. It cannot be the first promotion, which would place it at $h$ permanently because we excluded grafting it back. Thus both initial children of $b$ leave during the phase. Both final children in $Y_i$ must be grafted there. These are two additional moves, proving (1).

Summing (1) bounds the total block cost below by $3k-D_1-L_1$. For the even construction $D_1=L_1=0$, so $H\ge3k$. The $k$ swaps and $H\le3R$ give precisely $H=3k$, $R=k$. The saving is $2k=n-2$.

## Three additional ranks for odd sizes

For $n=2k+5$ with $k\ge2$, take the even construction on $2k+2$ leaves and increase all its internal ranks by three. Now $a_i=2i+2$, $b_i=2i+3$. In the source expand the two leaves under $a_1=4$ and one leaf under $b_2=7$ into cherries, each with two fresh leaves. Use disjoint pairs $A,B,C$. The destination again exchanges all the ordinary rank pairs. In addition, the three cherries rotate as shown here.

| Rank | Source children | Source parent | Target children | Target parent |
|---:|:---:|---:|:---:|---:|
| 1 | $A$ | 7 | $B$ | 5 |
| 2 | $B$ | 4 | $C$ | 5 |
| 3 | $C$ | 4 | $A$ | 6 |

All three cherries are incomparable, so the rotation costs two swaps. We obtain $R\le k+2$. The printed example is the case $k=2$.

### What the first three phases must pay for

After phases 1 through 3, regard the three completed cherries as leaves in the ordinary blocks. Use $Y_1=\{1,2\}$ and $X_2=\{3,Z\}$, where $Z$ is the remaining original leaf under 7. All other $X_i$ consist of the original two leaves. These are the child sets required at $b_1$ and $a_2$ in the destination, regardless of their current positions.

At this boundary let $f$ be the number of leaves outside $A,B,C$ away from their source parents. Write $z=[p(3)\ne7]$, using brackets for an indicator. Thus $D_1=f+z$. Here $L_1=1$ exactly when 4 has children $X_1$ and 5 has children $\{1,2\}$. We will prove that the number $c$ of moves in the first three phases satisfies

$$
 \boxed{\quad c\ \ge\ 5+f+z+L_1.\quad} \tag{2}
$$

### Five necessary grafts

Each leaf of $B$ and $C$ must be grafted, as its parent rank decreases. The first move at rank 1 promotes one leaf of $A$ to 7. That leaf must subsequently be grafted from 7, since rank 7 cannot yet move. Each of the $f$ displaced outside leaves also requires a graft from its original parent. This gives $5+f$ distinct moves.

If $z=1$ and rank 3 moves, its final parent equals the old parent of its last graft site. Its last graft therefore brings a leaf of $A$ from outside 7, an additional graft. To cover an empty phase at 3, suppose $c=5+f$. Then each leaf of $B$ and $C$ is grafted exactly once. The final graft at rank 1 is a previously ungrafted $B$ leaf from 2. This puts 1 under 2 and forces rank 2 to move. Its last graft likewise brings a $C$ leaf from 3, putting 2 under 3 and forcing rank 3 to move. Consequently equality at $5+f$ is impossible if $z=1$. We have $c\ge5+f+z$.

### Why early completion costs one more

Suppose $L_1=1$ and $c=5+f+z$. Rank 3 must move because it starts under 4, which must finish these phases with the two leaves $X_1$. All grafts are accounted for.

- Each $B$ and $C$ leaf is grafted once, from its initial parent. Each displaced outside leaf is grafted once, also from its initial parent.
- The other grafts are an $A$ leaf from 7 and, if $z=1$, the final rank-3 graft of an $A$ leaf from outside 7. No internal vertex is grafted.

No graft comes from 4. The only candidate would be that final graft at 3, which would leave 3 under 4, contrary to $L_1=1$. Thus the initial children 2 and 3 of 4 are replaced by the first promotions at ranks 2 and 3. The promoted leaves cannot leave 4 again and must be the two members of $X_1$.

As before, the last graft at rank 2 places 2 under 3. Hence rank 3 starts its phase with children 2 and one member of $X_1$. It must graft both leaves of $A$, forcing $z=1$. To end under 5, vertex 2 must be promoted there during phase 3, since internal grafts have been excluded. This requires a preceding, nonfinal rank-3 graft from 5, since 3 starts under 4.

That graft is impossible. Both members of $X_1$ already left 5 before phase 3. Every other outside graft is from its original parent, and the only nonfinal $A$ graft comes from 7. This proves (2).

### Equality

Adding (2) to the block bound gives $H\ge 5+3k$. Since $R\le k+2$, the difference is at least $2k+3=n-2$. The universal upper bound forces equality and yields $H=3k+5$ and $R=k+2$.

## Small exceptions

There is no swap on two or three leaves. At five and seven leaves the exhaustive computation above gives HSPR diameters $M=4,7$, respectively. Since $H\le 3R$ and $H\le M$, any integer distance $R$ gives

$$
H-R\le\min(2R,M-R)\le\lfloor 2M/3\rfloor.
$$

This bounds the saving by 2 and 4. Attain these values by adding a new common root and a single extra leaf beside the whole four- or six-leaf example. Inequality (1) still holds because the last ordinary pair has a common higher parent, and we did not need to count the extra leaf. The original swaps still suffice. This proves the theorem.

Developed with OpenAI Codex. Shared under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
