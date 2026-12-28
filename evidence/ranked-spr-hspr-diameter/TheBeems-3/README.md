# Exact increments and sharp oscillation of the ranked caterpillar score bound

The two labelled trees in this certificate have **4,687,314 leaves** and **HSPR distance 9,374,592**. Their distance exceeds the conjectured diameter 7,030,968. The output interval refers to the distance of this pair. It gives a lower bound on the diameter at this leaf count. Smaller counterexamples are already known, including [PR 39](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/39).

The main new results concern what the ascent-score method can achieve as the leaf count varies. Let $K(t)$ be the largest size certified at deficit $t$ by that method with a chain of internal vertices as source, and let $Z$ be the earlier binomial construction. I show that the extra capacity when the budget increases from $t-1$ to $t$ is exactly $Z(t-2)$. This gives the entire interval of subsequential limits of $t(K(t)/Z(t)-1)$, including its two sharp endpoints and the Cesàro mean of the sequence. These are results about the power of the method. Determining the diameter itself is a separate problem.

The code checks the capacity identity through deficit 128 by an independent spine recursion. It also constructs the pair at deficit 34 and verifies a matching path directly. This uses a lower bound plus a path instead of exhaustive breadth-first search, which would be infeasible at this size. The distance proof is independent of the asymptotic analysis.

I use the HSPR move characterization in [Collienne, Whidden and Gavryushkin, Theorem 2](https://doi.org/10.1007/s11538-023-01244-2). Their Theorem 10 and Corollary 6 also give the same distance for RSPR here. In their move system a shortest path can put all swaps of consecutive nonadjacent internal ranks first. The source chain permits no such first swap. The computation itself uses only HSPR moves.

## Exact HSPR distance certificate

The enclosed quantity is the HSPR distance between the labelled source
and target returned by `trees(34)`. The source is a caterpillar. The
construction takes the split `(m,w)=(23,11)`, with backward branches
at heights 23, 21, 18, 16, 13, 11, 8, 6, 4 and 2. At the two
endpoints there are 4,687,314 leaves and the ascent scores are 9,374,604
and 12. The proposed diameter formula at this leaf count gives
7,030,968. The certified distance is therefore a counterexample to
that formula.

Each nontrivial HSPR move at an internal vertex `v` keeps one child on
the pruned branch and promotes the other child `x` to the old parent
`h` of `v`. It inserts `v` on an edge from `k` to `y` that
strictly spans the rank of `v`. With `C(a,b)` the indicator that
`a` precedes `b` in the fixed order, the score drop is

```text
[C(x,v) + C(v,h) - C(x,h)] - [C(y,v) + C(v,k) - C(y,k)].
```

By transitivity each bracket is zero or one, so the drop is at most
one. At the root, suppressing the root and reattaching above the
remaining tree gives the original root split. The endpoint score gap
thus forces at least 9,374,592 moves. A matching path of 9,374,592 moves
certifies the upper bound. The path search fixes the child pairs in
order from lowest to highest internal rank and tries alternative
orders within a fixed search window near the root. The upper bound
uses the fresh replay of the successful path. The search need not
be complete for that replay to certify the upper bound.

Use `python3 -I run.py` with assertions enabled to reproduce the
distance. The replay starts from a fresh source copy, checks that the
endpoint arrays are full binary trees respecting the declared ranks,
checks that the score order is a permutation, checks the cut child and
the rank-spanning edge in every move, and requires exact equality with
the target. The last line encloses the distance by two identical
integer strings. All counting and rank tests are exact.

For independent replay, `python3 -I run.py --witness witness.bin`
also exports a little-endian stream of signed 32-bit integers. Let
`N = n - 1 = 4687313`. Read three arrays of length `2*N+1` in the
order source parents, target parents and score positions, followed
by 9,374,592 triples `(v,x,y)`. Internal identifiers `0..N-1` have
ranks `N-i` and leaf identifiers `N..2*N` have labels
`1..N+1` and rank zero. Root parent is `-1`. A position is a zero-based
index in the score order. In each triple `x` is the promoted child of
`v` and `y` is the lower endpoint of the old edge that receives `v`.
The SHA-256 of the entire stream is
`5d06724b7709604df85aafd16edb4a2becc97003aae28eb08e2dea2fb45e1ec4`.


The compact generator adapts the spine construction, reversed leaf
slot rotation and rank-by-rank path search of
[lucasfreund2-cmd desk #4346](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/5136455d2dd10d1a3679279eb22069771c74a564/evidence/ranked-spr-hspr-diameter/lucasfreund2-cmd-2).
The earlier certificate used deficit 31 with 1,149,228 leaves and
distance 2,298,423. The underlying score method and binomial
constructions are due to
[woud420 PR #298](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298)
and [desk #2607](https://github.com/woud420/left-to-solve-biology/tree/7d6731b1f928317c9c6e0129135820e3b3dba014/evidence/ranked-spr-hspr-diameter/woud420-10).

## Exact increments of the caterpillar capacity

I use the ascent score of [woud420, PR 298](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/298) and the capacity problem from [desk 2607](https://github.com/woud420/left-to-solve-biology/tree/7d6731b1f928317c9c6e0129135820e3b3dba014/evidence/ranked-spr-hspr-diameter/woud420-10). The crucial previous result is the sorted list formula of [lucasfreund2-cmd, desk 4346](https://github.com/lucasfreund2-cmd/left-to-solve-biology/tree/5136455d2dd10d1a3679279eb22069771c74a564/evidence/ranked-spr-hspr-diameter/lucasfreund2-cmd-2). That result determines the capacity exactly and gives the order of its improvement over the binomial construction. I give the details needed from that proof below to make the new first difference and asymptotic results checkable independently.

Let $K(t)$ be the largest leaf count admitting a score difference at least $2n-2-t$ from a caterpillar (internal chain) to any ranked tree. Define
$$
 A(u,j)=\sum_{a=0}^j \binom{u}{a},\qquad
 Z(s)=\max_{0\le j\le s} A(s-j,j).
$$
Allowing zero parts gives $Z(0)=Z(1)=1$ and does not change $Z(s)$ for $s\ge2$. The new identity for all integer $t\ge2$ is
$$
 \boxed{K(t)=1+\sum_{s=0}^{t-2} Z(s).}
$$
In particular each increase in the deficit adds exactly one optimal binomial capacity at a smaller deficit. Different summands may use different optimizing splits.

### The capacity formula used here

Here is my derivation of the prerequisite from desk 4346. Write $N=n-1$ and list the internal vertices in decreasing rank. Rotate the auxiliary order until the lowest internal rank comes first among all identifiers. A cyclic shift changes the two scores equally because every identifier has the same in- and out-degrees in both trees. Split the rank list into its $m$ maximal descending runs of positions in the auxiliary order. Give the first run height $m$, the next $m-1$, and so on. The source loses $m-1$ internal points. Along a target edge from parent to internal child the height cannot rise, and falls strictly if the child comes later in the auxiliary order. Call the other edges between internal vertices backward and let $b$ count them.

After a prefix of the internal auxiliary order put $P=\sum(\text{number of internal children in the target}-1)$ over that prefix. In a remaining suffix of $s>0$ vertices there are $s+1+P$ target leaf slots, against only $s-1$ source slots strictly later than the initial vertex of that suffix. Indeed only the lowest internal rank has two source leaf slots. A positive contribution by a leaf needs its source parent strictly later than its target parent. Thus at least $2+P$ leaf points are lost, so
$$
 1+b+P\le w=t-m.
$$
This holds also at the end where $P=-1$. Conversely, given such an ordered internal target with the height conditions and outdegree at most two, order ranks by decreasing height and within each height by decreasing auxiliary position. At most $m-1$ source internal points are lost. Match the lists of target and source slots in descending position, skipping the first $w+1-b$ target slots (or all if fewer). Every matched source slot is strictly later because any suffix now has at most $s-1$ remaining target slots. Match the leftovers arbitrarily and put each leaf immediately before its source parent. This realizes the required difference.

To bound $N$, delete the backward edges. As the prefix grows, keep the heights of the roots of the remaining forest and also a permanent token of height $x-1$ for each deleted edge to a child of height $x$ once its parent has been processed. The number of entries is $1+b+P$. Processing a vertex of height $h$ removes its root entry and inserts zero, one or two entries at most $h-1$. Sort decreasingly and value the entry in position $i$ at $L(h,w-i+1)=A(h,w-i+1)-1$. Each step spends at least one unit of total value. Take the last tied copy of $h$, with second argument $j$. For an upper bound on the new value, raise any new entries to $h-1$. With two entries use Pascal's identity and the fact that later entries shift right. With one entry the decrease is $A(h-1,j-1)$. With none the gains of later entries sum to at most $\sum_{q=1}^{j-1}\binom{h-1}{q+1}\le L(h-1,j)$, since their heights are at most $h-1$.

At the start the tree root and all backward children are present. At the end only the corresponding tokens remain. Matching the sorted backward child heights against these tokens shows that
$$
 n\le H(m,w)=A(m,w)+\sum_{j=2}^w \max_{1\le h\le m} G_j(h),\qquad
 G_j(h)=A(h-1,j-2)-\binom{h-1}{j}.
$$
Indeed the difference for one child of height $h$ is $L(h,j-1)-L(h-1,j)=G_j(h)$, and each unused maximum is positive.

Put $p_1=0,p_2=1$ and $p_{j+1}=\min\{h\ge1:G_j(h)\le0\}$ for $j\ge2$. Then $p_j$ is the first maximizer of $G_j$ for $j\ge2$. This follows from $G_2(h)=1-\binom{h-1}2$ and $G_j(h+1)-G_j(h)=G_{j-1}(h)$ for $j\ge3$. The functions start positive, can tie at the maximum, and then decrease strictly through their sign change. In particular $p_{j+1}>p_j$.

Take the largest $w$ with $w+p_w\le t$, and set $m=t-w$. This split maximizes $H$. Indeed in moving from $(m,w)$ to $(m+1,w-1)$ for $w\ge2$, the binomial term gains $G_w(m+1)$ and the last maximum is removed. If $m<p_w$ the gain exceeds the removed term and the other maxima cannot decrease. If $m\ge p_w$ the gain cannot exceed it and the others have saturated.

To see equality, an ordinary subtree $B(h,j)$ consists of a vertex followed by $B(h-1,j-1)$ and $B(h-1,j)$, with zero arguments giving empty trees. It has $L(h,j)$ vertices and needs at most $j$ pending roots. Use a spine of heights $m$ down to 1 with $j=w$ initially. Prepend the detached subtrees $B(p_i,i-1)$ in order from $i=2$ to $w$, as backward children of the respective spine vertices. While processing each detached subtree there are $w-i+1$ other roots waiting. On the spine, at $h=p_j$ for $j\ge2$ record its backward edge, decrease $j$ by one and continue. Otherwise visit an ordinary side $B(h-1,j-1)$ before continuing. This respects the width bound including the permanent tokens. In leaf count the ordinary recursion gives $A(h,j)$, and replacing that step by the backward choice adds $A(h,j-1)+A(h-1,j-1)-A(h,j)=G_j(h)$. Thus
$$
 K(t)=A(m,w)+\sum_{j=2}^w G_j(p_j).
$$

### Taking the difference

For $t>2$ the optimizing index $w$ either stayed put or advanced by one from $t-1$. In the first case Pascal gives $K(t)-K(t-1)=A(m-1,w-1)$. In the second case $m=p_w$ and the difference is
$\binom m w+G_w(m)=A(m-1,w-1)$ as well.

This is the maximum at total $t-2$. In fact the difference between $A(u+1,j-1)$ and $A(u,j)$ is $G_j(u+1)$ for $j\ge2$, and is $-u$ for $j=1$. At $(u,j)=(m-1,w-1)$, moving left in $j$ gives no increase because $m\ge p_w$. Moving right also gives no increase because $m-1<p_{w+1}$, with the $j=0$ case checked directly ($w=1$ forces $t=2$). The same signs persist farther out by monotonicity of the crossing indices. Zero parts only give one. Summation from $K(2)=2$ proves the identity.

## The sharp oscillation

The relative gain has no single leading coefficient. Put
$$
 \phi=(1+\sqrt5)/2,\quad \rho=\phi^{-1},\quad
 \alpha=(\phi+2)^{-1},\quad D=5\sqrt5,\qquad
 d(x)=\min_{k\in\mathbb Z}|x-k|.
$$
Define the continuous one-periodic function
$$
 Q(x)=\frac{\phi+2}{2}+
 \frac D2\left[d(x)^2-\sum_{j=2}^\infty \rho^j d(x-j\alpha)^2\right].
$$
The series converges uniformly. For the shift $\beta$ given below, the new result is
$$
 t\left(\frac{K(t)}{Z(t)}-1\right)=Q(\alpha t+\beta)+O(1/t).
$$
Its set of subsequential limits is the full closed interval
$$
 [Q(2\alpha-1/2),Q(1/2)].
$$
The endpoints are about **1.091649** and **2.857974**. Its Cesàro mean is $(\phi+2)/2$. The lower endpoint is positive even by the crude estimate $Q\ge(\phi+2)/2-D/8$.

### Maximizing the binomial sum with integer rounding

For $v=k/s$ near $\alpha$ set $u=1-v$, $\ell=1-2v$, $r=v/\ell$ and define
$$
 f(v)=u\log u-v\log v-\ell\log\ell,\qquad
 C(v)=\sqrt{\frac{u}{2\pi v\ell}}\,\frac1{1-r}.
$$
The derivative $f'(v)=\log(\ell^2/(uv))$ vanishes at $\alpha$ with
$f(\alpha)=\log\phi$ and $f''(\alpha)=-D$.
The shift in the result is $\beta=(\log C)'(\alpha)/D$.

Uniformly on a sufficiently small closed neighborhood of $\alpha$,
$$
 A(s-k,k)=\frac{\exp(sf(v))}{\sqrt s}C(v)
 \left(1+\frac{E(v)}s+O(s^{-2})\right),\qquad
 E(v)=\frac{1/u-1/v-1/\ell}{12}
       -\frac{r^2/v+r/\ell}{(1-r)^2}.
$$
Indeed, the first correction is from Stirling's formula for the last binomial coefficient. The ratio of the term $a$ positions back to that last term is
$$
 r^a\prod_{i=0}^{a-1}\frac{1-i/(sv)}{1+(i+1)/(s\ell)}.
$$
The product has linear correction
$-[a(a-1)/v+a(a+1)/\ell]/(2s)$.
For $a\le s^{1/4}$, Taylor expansion of its logarithm and then exponentiation give error $O((1+a)^4/s^2)$. The rest, including the tails of the expanded sums, is negligible to any polynomial order by $r\le r_0<1$. Summing the geometric series and its first two derivatives proves the formula.

For completeness every maximizing $k$ lies within $O(1)$ of $\alpha s$. For $v\le 1/3$ the entropy bound on the last coefficient, multiplied by $s+1$, bounds the sum above by $(s+1)\exp(sf(v))$. Here $f$ has a unique maximum at $\alpha$, with the convention $0\log0=0$. For $v\ge1/3$ use $2^{2s/3}$, exponentially smaller than $\phi^s$. Comparing with the nearest integer to $\alpha s$ localizes every maximizer to the neighborhood above. Comparing the logarithms there gives
$c(k-\alpha s)^2\le C_1|k-\alpha s|+C_2$
for absolute positive constants, using strictly negative curvature and bounded derivative of $\log C$. This gives the asserted bounded displacement.

Writing $y=k-\alpha s$, the first relative correction for bounded $y$ is
$E(\alpha)+D\beta y-Dy^2/2$. Completing the square gives
$$
 Z(s)=\frac{C(\alpha)\phi^s}{\sqrt{s}}
 \left(1+\frac{F(\alpha s+\beta)}s+O(s^{-2})\right),
 \quad F(x)=E(\alpha)+D\beta^2/2-Dd(x)^2/2.
$$
The uniform error also covers ties and arbitrarily close races between adjacent integers.

### Summation and the exact extremes

In the increment formula write $s=t-j$. Terms with $j>t/2$ are negligible after division by $Z(t)$ by the preceding estimates. For $2\le j\le t/2$ expand the prefactor $(1-j/t)^{-1/2}$ to first order. The remaining error inside the bracket is $O((1+j)^2/t^2)$, summable with weights $\rho^j$. The weights sum to one starting at 2 and their first moment is $2+\phi$. Thus the constant in $F$ cancels in the ratio and the stated formula for $Q$ follows.

On $[-1/2,1/2]$, $Q$ is convex. In fact each function $x^2-d(x-j\alpha)^2$ is the maximum of affine functions. Its maximum over the interval is attained at an endpoint, with both endpoint values of $Q$ equal by periodicity. To find the minimum take the one-sided derivatives at $x_0=2\alpha-1/2$. After division by $D$ the right derivative is
$$
 \sum_{j\ge2}\rho^j\left(j\alpha+\lfloor (2-j)\alpha\rfloor\right)
 =1-\sum_{k\ge1}\rho^{k+2}\lceil k\alpha\rceil.
$$
Termwise one-sided differentiation is justified by the uniform Lipschitz bound on this interval before weighting. Since $\alpha<1/3$, the subtracted sum is at most
$\rho^3/((1-\rho)(1-\rho^3))<1$ by summing $\lceil k/3\rceil$ in layers. The left derivative divided by $D$ subtracts a further $\rho^2$, from the term $j=2$. It is strictly negative since every $\lceil k\alpha\rceil$ is at least one and some exceed one. Hence $x_0$ is the unique minimum in this interval. For the displayed decimals, truncating after $j=50$ costs at most $D\rho^{51}/(8(1-\rho))$.

Finally $\alpha$ is irrational, so $\alpha t+\beta$ is uniformly distributed modulo one. Continuity gives the claimed limit set. Integrating over the period cancels the two squared-distance terms and gives the mean.
