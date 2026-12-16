# A queue potential for square lattice animals

I obtain $\lambda<4.1543999$ for the [Klarner constant problem](https://lefttosolve.com/biology/p/klarner-constant-lattice-animals). The comparison is with the proposed upper bound 4.154440 in #971. The lower endpoint 4.00253 is the [published Barequet, Rote and Shalah bound](https://geometry.stanford.edu/lgl_2024/papers/brs-lg4-15/brs-lg4-15.pdf) given in the problem. The contribution here is entirely on the upper side.

The main change is to use a second priority during exploration and track edges between sites waiting to be processed. This gives $F\le 3+(3n+4P)/11$ fair queries. It permits the perimeter split $P/n=65/41$. I also reduce the seam price denominator to $Q=1.109899$ and recompute the return inequalities at this value.

Run python -I run.py with the repository dependencies and assertions enabled. The program computes the full transfer certificate from scratch. It uses integer arrays, directed rounding and exact rational comparisons. The last line is the interval. The proof of the exploration bound is below. The long strip calculation uses the previously developed combinatorial argument, with its exact dependency and changes given below.

## An exploration bound for small perimeter

Let an animal be a finite, nonempty, edge-connected subset of the square lattice, counted up to translation. Put $n$ equal to its size and $P$ equal to the number of lattice edges leaving it. Write $V$ for the set of vacant sites incident to these edges. A site $v\in V$ has $k_v$ occupied neighbors. Thus

$$
E=P-|V|=\sum_{v\in V}(k_v-1).
$$

We use the exploration and copying rule of [#971](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/971), which builds on [#400](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/400). The new step is a boundary estimate for blocks of the exploration. Together with the queue potential, it bounds total excess per lost fair query by $11/8$, improving the earlier $19/12$ estimate.

### Exploration and probability

Translate the lexicographically least occupied site to the origin. Mark it occupied and put it in the queue. A queued site is a known occupied site that has not yet been processed. At each step choose a queued site $u$ having as many processed neighbors as possible, breaking ties by the largest number of queued neighbors and then lexicographically. Query each still unlabelled neighbor once in a fixed direction order. Record its occupancy and enqueue it if occupied. Then mark $u$ processed and remove it from the queue. Stop when the queue is empty. Connectivity ensures that all occupied sites are found. Exactly the occupied sites other than the origin and the sites of $V$ are queried. The number of answers is

$$
N=n-1+|V|=n+P-E-1.
$$

One can reconstruct every discovered site from the transcript. The stopping rule depends only on preceding answers, so distinct animals give different finite transcripts and none is a proper prefix of another.

Fix $s=6180339/10^7$, so that $2s\ge 1$ and $1-s\ge s^2$. For a query at $x=u+d$, look for a processed site $u+f$ with $f$ a unit coordinate direction perpendicular to $d$. If there is none, predict by a fair bit. Otherwise choose the first such direction in a fixed order. The site $y=u+d+f$ was labelled by the time $u+f$ was processed. Give probability $s$ to copying its label and $1-s$ to the opposite answer.

Let $F$ count fair queries and $M$ count answers differing from a copied label. Each such difference involves one vacant site in the square with corners $u,u+f,x,y$, and we charge the difference to that vacancy. If $x$ is the vacancy, it is discovered with two distinct occupied neighbors already known, namely $u$ and $y$. This discovery can be charged only once. If $y$ is the vacancy, it already had an occupied neighbor when discovered, and $x$ is now a newly known occupied neighbor. Distinct later charges to $y$ give distinct newly known neighbors. A vacancy first charged at discovery therefore has room for at most $k_v-2$ further charges, while every other vacancy has room for at most $k_v-1$. Consequently $M\le E$.

### A boundary estimate for arbitrary finite blocks

For any finite set $B$ of $b\ge 2$ lattice sites let $d_B(v)$ count the neighbors of $v$ inside $B$. Then

$$
\sum_{v\in B}\max(3-d_B(v),0) \ge 4.
$$

For each of the four linear forms $\pm x\pm y$, choose one maximizer in $B$, breaking ties arbitrarily. At a maximizer, every neighbor belonging to $B$ must lie in one of the two strictly decreasing coordinate directions of that form. A site of degree at least three can receive no choices. Two distinct neighboring directions determine at most one form decreasing in both, and a single direction allows two forms. An isolated site can receive at most three choices. Indeed, a simultaneous maximizer of all four forms would force both $x+y$ and $x-y$ to be constant on $B$, contradicting $b\ge 2$. Summing the four choices proves the inequality. No connectedness assumption is needed, even for a block with isolated sites.

### Counting fair queries using the queue graph

Among queued sites, first maximize the number of processed neighbors, then maximize the number of queued neighbors, and finally break ties lexicographically. These priorities depend only on the transcript so far. Let $m$ be the number of processed neighbors when a site is chosen. Only the root has $m=0$. A site with $m=1$ has at most one fair query, in the direction opposite its processed neighbor. At $m\ge2$ every unlabelled neighbor has a perpendicular processed neighbor available for the copying rule.

After the root, partition the processing order into blocks, each consisting of one site $w$ with $m=1$ followed by all consecutive sites with $m\ge2$. This is possible because the four neighbors of the root are pairwise nonadjacent. A singleton block has zero excess $Z=\sum_{v\in C}(m(v)-1)$ and can be ignored when counting lost fair queries.

Fix a nonsingleton block $C$ and let $A$ be the processed set just before $w$. Use the following notation.

* $c=|C|$, and $e$ counts edges internal to $C$.
* $H$ counts lattice edges from $C$ to the complement of $A\cup C$, including edges to vacant sites.
* $d$ counts sites in $C$ having no neighbor in $A$.
* $g$ counts edges internal to $C$ whose endpoints were both queued just before $w$.
* $f\in\{0,1\}$ counts the fair queries at $w$, and $L=c-f$.

Every site of $C$ has at most one neighbor in $A$, by priority for queued sites and by the labelling rule for all others. Exactly $c-d$ sites were queued and each has one neighbor in $A$. Hence
$$
4c=2e+c-d+H,\qquad Z=e-d,\qquad 2Z=3c-H-d.
$$
The four-corner estimate applied to $C$ gives $H\ge4$, since every vertex has at most one edge into $A$. Also $e\le g+4d$, counting at most four edges incident to each initially unqueued site. Consequently
$$
3c\le2g+7d+H,\qquad t:=3L-2Z=H+d-3f.
$$

If $f=0$ then $t\ge4$. If $f=1$, the site opposite the processed neighbor of $w$ was unlabelled, so $w$ had at most two queued neighbors. By the second priority every queued site had at most two queued neighbors. Thus $g\le c-d$, giving
$$
c\le5d+H=5(t+3)-4H\le5t-1.
$$
Here $t\ge1$. If $t=1$, then $H=4$, $d=0$ and $2\le c\le4$. The equation $2e=3c-4$ leaves $c=2$ or $4$. At $c=4$ the four internal edges form a unit square, since a bipartite simple graph on four vertices with four edges is a four-cycle. All four sites were queued. Its two edges at $w$ are perpendicular, so one lies opposite the processed neighbor of $w$, contradicting $f=1$. Thus $t=1$ requires $c=2$, $e=g=1$ and $L=1$.

Let $p$ count edges in the graph induced by the queue, and let $i$ be its maximum degree, zero for an empty queue. Each queued site already has a processed neighbor, so $i\le3$. Define

$$
(b_0,b_1,b_2,b_3)=(0,3,6,10),\qquad \Psi=\max(0,p-b_i).
$$

Write $j$ for the degree parameter after a block. The initial potential just after processing the root is zero. A singleton block starts with no queue edges. Otherwise the second priority selects a site with a queued neighbor, which would have at least two processed neighbors immediately afterwards. The block would then continue. At most three sites join the queue in this singleton step. Every final edge touches one of them, giving at most $3j\le b_j$ edges. Thus a singleton does not change the potential.

In any nonsingleton block at least $g$ old edges disappear. Every newly discovered site remaining queued at the end is adjacent to the block. At most $H$ such sites exist, and each has final queue degree at most $j$. Thus the change in the number of edges is at most $jH-g$. When the terminal potential is positive,

$$
\Delta\Psi\le jH-g+b_i-b_j.
$$

When the terminal potential is zero, the initial queue had at least $g$ edges, so the same inequality holds with j replaced on the right by zero. In either case substitution of $3c\le2g+7d+H$ gives

$$
3L+2\Delta\Psi\le 7t+18f+2b_i-[(6-2j)H+2b_j].
$$

The bracket is at least 20 by $H\ge4$. If $f=0$ the right side is at most $7t$. If $f=1$ and $t\ge2$, then $i\le2$, giving at most $7t+10\le12t$. In the exceptional case $t=1$ the two sites form the entire block, hence $w$ had just one queued neighbor. Any further queued neighbor would acquire a second processed neighbor and would have to be processed within the same block. By priority $i=1$, giving at most $7t+4\le12t$. The function queue_inequalities checks the endpoint comparisons for every degree.

Summing and dropping the final nonnegative potential yields $3\sum L\le12\sum(3L-2Z)$, or $\sum L\ge(8/11)\sum Z$. Each internal edge contributes once to the total of m. The root has at most four fair queries and all remaining sites at most one each. The nonsingleton blocks lose exactly L of the latter opportunities. Since singleton excesses vanish,

$$
F\le n+3-\tfrac8{11}(n+1-P/2)\le 3+(3n+4P)/11.
$$

The probability of a transcript is at least
$$
2^{-F}s^{N-F-M}(1-s)^M
\ge(2s)^{-F}s^{N+M}
\ge (2s)^{-3}s^{-1} 2^{-(3n+4P)/11}s^{(8n+7P)/11}.
$$

The probabilities sum to at most one. For $P\le\rho n$ this gives limsup growth at most $2^{(3+4\rho)/11}s^{-(8+7\rho)/11}$.

## Large perimeters and exact dependencies

The large-perimeter ingredient is the weighted strip argument of [mrcoven94-17, #971, pinned proof](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/b4a393df30db1311d9cd69954f7c093208da4dcb/evidence/klarner-constant-lattice-animals/mrcoven94-17/README.md#strip-decomposition-and-edge-weights), from “Strip decomposition and edge weights” through “Integer arithmetic and memory architecture in the strip calculation”. This submission relies on that combinatorial derivation, including the scan and return estimates. It uses the [corresponding verifier](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/b4a393df30db1311d9cd69954f7c093208da4dcb/evidence/klarner-constant-lattice-animals/mrcoven94-17/run.py) from packed geometry through the large-perimeter test. Credit for these parts goes to mrcoven94 and the earlier contributors documented there, including #961, #959, #951, #478 and TheBeems #400. I removed the cylinder computation and platform-specific memory reporting. No transfer data or previous numerical output are read.

Here is the interface to that argument. The width is 16, the seam spacing D is 15 and $\beta=b=0.291154$. Use the same site and edge factors z,h,v. A seam run of length l costs $\beta^l/Q$. For each marked call the proposed bound X depends on the run length and its two endpoint codes. The strip induction needs the two-direction scan bound after the return savings, multiplied by $\beta^l$, to be at most $QX$. This is exactly the comparison in upper_bound, including the special handling of blocked singletons. Finite-depth induction bounds all calls, and the unmarked root sum is finite by the scan supersolutions. The nonnegative sums then pass to unbounded depth.

Changing Q affects the deductions themselves. The program recomputes the singleton condition, the initial rebates and raw prices, the subsequent return passes, and all $7\cdot6\cdot21=882$ comparisons including the length-21 tail envelopes. It adds a check on the one-site cap alongside the existing longer cap checks. The greatest required Q, rounded upwards at scale $10^{12}$, is 1.109897662732, below 1.109899. The finite geometry, integer scaling, tail argument and the remaining scan parameters are unchanged. In particular the old table of required prices is not used to justify the new value.

Set $B=\prod h_i\prod v_i$, $J=\beta B\prod z_i$, and $K=QB$. Over all D offsets in each of the two orientations, a site encounters every site weight twice. Each of the $2n-P/2$ internal edges contributes the product B, and the total number of seam runs is $P/2$ by counting horizontal and vertical run ends. The product of placement weights is therefore $J^{2n}K^{-P/2}$. Bounding the geometric mean by the arithmetic mean gives a finite sum of $J^{n/D}K^{-P/(4D)}$ over animals. With $0<K<1$ this bounds the growth rate for $P>\rho n$ by $J^{-1/D}K^{\rho/(4D)}$.

## Combining the bounds

For $\rho=p/q=65/41$ and $U=4.1543999$ the code verifies

$$
U^{11q}s^{8q+7p}>2^{3q+4p},\qquad
U^{4Dq}J^{4q}>K^p,\qquad 0<K<1.
$$

Both growth rates are strictly below U. The limsup growth of their sum is at most their maximum. This proves the stated upper bound.
