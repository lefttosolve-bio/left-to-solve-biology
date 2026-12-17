# A two-mark open-wall lower bound for axial exponential first-passage time

On the undirected nearest-neighbor edges of $\mathbb Z^2$ put independent rate-one exponential times. Let $T_n$ be the passage time from the origin to $(n,0)$. The limit below is almost sure and in $L^1$. The lower endpoint proved here is

$$
 \mu=\lim_{n\to\infty}T_n/n>\frac{400234239066}{10^{12}} .
$$

The interval in `claim.json` weakens this strict inequality to a closed one and retains the [catalogue](https://lefttosolve.com/biology/p/eden-fpp-time-constant-z2) upper endpoint $503/1000$ (Alm and Parviainen, 2002). Only the lower endpoint is submitted for verification. Stronger upper bounds are available separately.

Run `python3.12 -I run.py` with assertions enabled. It needs only the standard library and the literal G01 coefficient arrays in the file. It reconstructs the transition and its contacts, bounds whole sets of exterior inputs by exact integer arithmetic, and prices the bound with rational numbers. The last line is the requested JSON interval.

This builds on the previous open-wall comparison [astandrik-12](https://github.com/astandrik/left-to-solve-biology/tree/a4a1e3d3669e5acc01351f36dc88705c0393cfa4/evidence/eden-fpp-time-constant-z2/astandrik-12). Sections 1, 2 and the appendix restate the comparison and moment argument so this submission can be read on its own. The new ingredients are a symmetric row block with two signed coordinates, a 50-shift current, and contact tests on the images of one additional exterior row.

## 1. From the full lattice to one rectangle

Put $N=2L$ for a positive integer $L$. Denote by $U_L$ the mean distance from $0$ to $(N,0)$ inside $[-L,3L]\times[-L,L]$, divided by $N$. For $s>0$ we use

$$
\mu\ \ge\ \frac{\log(1+s)}s U_L-\frac{\log(8L)}{sL}. \tag{1}
$$

The input is a moment bound. If $X$ is the minimum over a nonempty finite collection of sums of independent Exp(1) edge weights, with each edge used at most once **within each sum**, then

$$
\mathbb E e^{-sX}\le (1+s)^{-\mathbb E X}. \tag{2}
$$

Different sums may share edges. A proof is included in the appendix.

Fix any vertex on the boundary of the radius-$L$ square about the origin. The mean distance to it within that square is at least $L U_L$. Indeed, rotate or reflect so it is $(L,j)$. Concatenate a shortest restricted path to this vertex with a shortest path to $(N,0)$ in the reflected square. The two expectations agree by symmetry and the concatenation lies in the rectangle.

Erase loops from a walk to $(kL,0)$, then mark successive first hits of the radius-$L$ square boundary centered at the last mark, beginning at the origin. There are at least $k$ hits by the triangle inequality in the sup norm. Keep the first $k$ segments. At most $(8L)^k$ lists of exits are possible. For a fixed list take the minimum $X$ over all such prefixes using no edge twice in the **entire prefix**. This family is finite since it stays in a finite union of squares. Skip empty families. Every competitor costs at least the sum of the $k$ restricted distances, so $\mathbb E X\ge kLU_L$. This uses linearity of expectation even when squares overlap.

Each walk dominates a prefix minimum, hence its infimum dominates the minimum across lists. By Jensen, summing (2) over lists gives

$$
e^{-s\mathbb E T_{kL}}\le\mathbb E e^{-sT_{kL}}
 \le (8L)^k \exp(-kLU_L\log(1+s)).
$$

Take logs and use $\mathbb E T_{kL}/(kL)\to\mu$ by the [subadditive time constant theorem](https://arxiv.org/pdf/1511.03262#page=8). The straight path has finite mean.

## 2. A faster comparison on a finite set

There are $W=2L+1$ rows with open ends. At profile $h$, take as sources all rectangle vertices up to and including column $h_r$ in row $r$. Start at the flat profile zero. Stop as soon as **any** height reaches $N$. Before stopping, the outgoing edges from this set give these moves with multiplicity.

* A row of height $i$ can increase to $i+1$.
* For each adjacent row at height $j>i$ it can increase to any integer $z$ with $i<z\le j$.

A jump fills all intervening sites for free. Each move has rate one. Distinct edges leading to the same profile still count separately.

To justify the direction, let $M(A)$ be the expected rectangle distance from a deterministic source set $A$ to $(N,0)$. For the $d$ boundary edges of $A$ let $A_e$ add the far endpoint of $e$. The minimum boundary weight has mean $1/d$ and a uniform winner. Subtract the minimum from every boundary weight. In this residual field the winning edge is free. The original distance equals the minimum plus the residual distance from $A_e$ for the winning $e$. For one inequality keep the suffix at the last departure from $A$. For the other, truncate a residual path at its last visit to $A$, or prepend the winning edge if the path avoids $A$. The winning edge now joins two sources, so its residual value is immaterial and can be resampled. Memorylessness restores independent Exp(1) weights on all other boundary edges, and the remaining weights were untouched.

Writing $h^e$ for the profile after filling, this gives
$dM(A)=1+\sum_e M(A_e)\ge1+\sum_e M(A(h^e))$.
Define $m=0$ at stops and $d\,m(h)=1+\sum_e m(h^e)$ elsewhere. Total height increases at every move, so backward induction gives $m(h)\le M(A(h))$.

Suppose $F\ge N$ at stops, $F(0)\le B$ and $\mathcal L F=\sum_e(F(h^e)-F(h))\le r$ elsewhere, with $r>0$. Summing the successor inequalities proves inductively that $N-F(h)\le r\,m(h)$. The initial sources include the origin, giving

$$
U_L\ge\frac{N-B}{Nr}. \tag{3}
$$

## 3. Two signed coordinates

At each integer $t$ a message has coordinates $f_0,f_1,f_2$. The first is a CDF with finitely many jumps. The other two obey the joint bound $|f_1(t)|+|f_2(t)|\le f_0(t)-f_0(t-1)$. The empty list has the separate constant message $e=(1,0,0)^T$. Every nonempty message is a convex combination of atoms
$$
 a_x^\xi(t)=(\mathbf1_{\{t\ge x\}},\,\xi\mathbf1_{\{t=x\}}),
 \qquad \xi\in\{-e_1,e_1,-e_2,e_2\}.
$$
Here $e_1,e_2$ denote the two auxiliary unit vectors. At each jump allocate the absolute value of each mark to its signed atom and split the remaining mass evenly between opposite signs.

All coefficient arrays in the program have denominator $D=10^{26}$. A coordinate has index $3t+j$, with $j=0,1,2$. Write
$$
 (Pf)(t)=\sum_{j=-9}^9P_jf(t+j),\quad P_{-j}=P_j^T,\quad Pe=e.
$$
The scalar channel of $Pa_x^\xi$ is the CDF of $x-J$. Writing $p_j=(P_j)_{00}$ and $\beta_j=((P_j)_{01},(P_j)_{02})$, the law of $J$ is $\pi_j^\xi=p_j+(\beta_j-\beta_{j+1})\cdot\xi$, using zero off the support. The program checks each law for nonnegativity, normalization, zero mean and domination by $2p_j$. Averaging opposite tags gives the symmetric law $p$. Put $\sigma^2=\sum_j j^2p_j$.

The operator $K$ sends everything below $-2$ to zero. On levels $-2,\ldots,3$ it acts by the supplied symmetric $18\times18$ matrix. Above 3 it applies $\Pi=\operatorname{diag}(1,0,0)$. These three blocks do not interact. Translate both indices by $i$ levels to get $K_i$. Set $G_i=K_iP$, $f_h=G_{h_1}\cdots G_{h_W}e$, and
$$
 \Phi(f)=\sum_t(\mathbf1_{\{t\ge0\}}-f_0(t)),\qquad F(h)=\Phi(f_h)+2.
$$
For nonempty messages $\Phi$ is the mean height. The sum is finite.

**Closure and growth.** By translation and linearity test $G_0 a_x^\xi$. The program checks the CDF and joint mark inequality across the block and its first upper neighbor, including both tails of the law of $J$. It also tests
$$
 \sum_{t\le3}(Pa_x^\xi)_0(t) \ \ge\
 \sum_{t=-2}^3 (KPa_x^\xi)_0(t).
$$
Above 3 the first coordinates agree. Centering of $J$ therefore gives $\Phi(G_0a_x^\xi)\ge x$. The tested thresholds $-12\le x\le13$ suffice. At $x=-12$ and lower the output is $G_0e$ with support at least $-2$. At $x=13$ and higher the output is $\Pi Pa_x^\xi$. This proves closure for all integers, including the first transition from the empty message. Every insertion at the front preserves or increases the previous nonempty mean, and sets a floor at the inserted height minus two. Hence $F(h)\ge\max h$.

**Initial cost.** Put $q(x)=(x-4)_+^2$. After one flat row the height is at most 4. Each subsequent flat message has zero marks above 3, so above 3 split each jump equally between opposite signs. The new value of $\mathbb E q$ depends only on the scalar upper tail, unaffected by $K_0$. For an atom with $x\le3$, domination by $2p_j$ gives a contribution at most $2\sum_{j<0}j^2p_j=\sigma^2$ per unit of mass. At $x\ge4$ use the averaged law $p$ and bound $(x-4-J)_+^2$ by $(x-4-J)^2$. This gives $q(x)+\sigma^2$. There are $N$ insertions after the first. Cauchy-Schwarz gives $F(0)\le6+\sqrt{N\sigma^2}$.

## 4. A telescoping identity

At height $i$ let $u,w$ be the messages of the remaining rows on either side, nearest first. Replacing $i$ by $z$ changes $F$ by
$$
 \langle Pu,(K_i-K_z)Pw\rangle .
$$
Indeed the difference has finite support. In the formula for $\Phi$ pair it with $e$ and move each preceding row operator to the other side using symmetry of $K$ and self-adjointness of $P$. This reverses that prefix. Only finite sums are interchanged.

Set $H_i=K_i-K_{i+1}$ and $V_{ij}=\sum_{i<x\le j}(K_i-K_x)$, zero when $j\le i$. These account for the horizontal move and all vertical moves supplied by a neighbor. Define $U$ on all channels by $(Uf)(t)=\sum_{k=1}^{50}c_k(f(t+k)-f(t-k))$ and let $v=\sum_k k c_k$. Translate the two supplied skew matrices $Y,Z$ by $i$ levels as for $K_i$. Write
$$
 D_i=2H_i+4Y_i-[U,K_i],\quad A_i=PD_iP+4Z_i,\qquad
 [U,K_i]=UK_i-K_iU.
$$

For **two** adjacent rows remove both rows, taking the remaining exterior messages $u,w$ on the sides of $i,j$ respectively. Charge this contact
$$
 C_{ij}(u,w)=\langle u,(A_i+4PV_{ij}P)K_jPw\rangle
           +\langle w,(A_j+4PV_{ji}P)K_iPu\rangle .
$$
At an exposed end charge $\langle u,A_i e\rangle$ with the inside message first.

Summing all charges gives $4(\mathcal L F-v)$. In fact each horizontal increment gets weight two on each side, and each vertical increment gets weight four from its neighbor. The skew terms cancel when the two sides of a row are added. The commutator is symmetric. Since $U$ commutes with $P$, each of its two appearances before the minus sign is
$$
 \langle Pu,[U,K_i]Pw\rangle=J(u,G_iw)-J(G_iu,w),\qquad
 J(a,b)=\langle Pa,Ub\rangle .
$$
Here $Ub$ is finitely supported. The differences telescope from $J(e,f_h)=2v$ to $J(f_{\mathrm{rev}(h)},e)=0$ since the physical CDF rises from zero to one and $Ue=0$. In particular, an upper bound $\eta$ on each contact and end charge gives drift at most $v+(N+2)\eta/4$.

## 5. A finite exact check

**Which messages to test.** Any exterior is empty or begins with another transition. By bilinearity it suffices on each side to take $e$ and all $G_\ell a_x^\xi$, since $G_\ell e$ is also realized by $x=\ell-12$. This restriction is essential. For the two ends the stronger test on raw atoms works. The function `check_end` includes a threshold below all read levels to represent $e$. Above all reads the value is zero.

**Gaps.** Exchange rows together with their exteriors, then translate to $i=-d,j=0$ with $d\ge0$. Put $A_i^\circ=P(2H_i+4Y_i)P+4Z_i$. Applying the product rule for commutators, the matrix of the contact is
$$
 T_d=A^\circ_{-d}K_0P+PK_{-d}(A^\circ_0)^T
 +4PV_{-d,0}PK_0P-P[U,K_{-d}PK_0]P.
$$
For $d\ge15$, $K_{-d}PK_0=\Pi PK_0$ since $PK_0$ vanishes below $-11$. Increasing $d$ by one adds $(d+1)H_{-d-1}$ to $V$, which already kills $PK_0$. The program checks that all columns of $A_0^\circ$ have levels in $[-12,13]$. Thus for $d\ge16$ the first term vanishes and the second is fixed as well. This proves stabilization at 16. Comparing 16 and 17 in the program is an extra check.

**Exact operators.** The commutator at height zero vanishes outside $[-52,53]$ on either index. At such levels the two multiplications see only identical zero blocks or identical projections, which commute with channel-independent shifts. Skew symmetry of $U$ gives $[U,K]=UK+(UK)^T$. All other products use sparse integer rows at their actual indices. `Wall.contact` returns $D^6 T_d$. No periodic boundary or clipped multiplication is used.

**Boxes.** Align an exterior at anchor $h=\max(\ell,x)$. The relative position $\delta=x-\ell$ is clamped to $[-12,13]$ while keeping $h$ fixed, by the two tail identities above. Each aligned exterior is zero below $h-14$ and constant $e$ from $h+9$ on. At the two extreme relative positions, these tails follow directly from the support of $P$ and the block of $K$. The program also checks the adjacent levels $-15,9,10$ relative to the anchor. The 23 variable levels yield 88 distinct triples of sequences, computed in units $D^{-2}$. For a finite read interval $[l,u]$, anchors from $l-9$ to $u+14$ suffice. The lowest includes the constant input. Still larger anchors give zero.

Split this finite set into a tree, dividing a widest coordinate at its midpoint. At each node the coordinate box containing all its members has center $m$ and radius $r$. For opposite boxes $(m,r),(n,s)$ bound their contact by
$$
 m^T T_d n + r^T|T_dn| + |m^TT_d|s + r^T|T_d|s .
$$
This follows by expanding around the two centers. A whole product of nodes passes when this upper bound is at most $\eta$. Otherwise split one nonsingleton node and require **both** children to pass. At two leaves the bound is exact, so any failure is fatal. The choice of splitting side affects only work. The code uses the scale $S=2D^2$ for centers and radii. Suffix sums include the constant physical tails. The comparison is against $\lfloor S^2D^6\eta\rfloor$ in integer units. All 17 gaps together require 686,817 box tests. The printed per-gap maxima are over accepted envelopes, not claimed exact maxima over actual inputs.

## 6. Pricing

The computation verifies
$$
 \eta=576/2^{59},\quad \sigma^2\le1698/1000,\quad N=196000000000,\quad
 s=1/27000,\quad B=577000,\quad r=249843613/10^8.
$$
Indeed $(B-6)^2\ge N\sigma^2$ and $v+(N+2)\eta/4\le r$. Put $t=2739/25600$. The integer test $(1+t+t^2/2+t^3/6)^{256}>4N$ implies $\log(4N)<27.39$. Combining (1) and (3) with $\log(1+s)\ge s-s^2/2$ gives
$$
 \mu\ \ge\ (1-s/2)\frac{N-B}{Nr}-\frac{2\cdot27.39}{sN}
 = \frac{1259949201712155757}{3148029523800000000}
 > \frac{400234239066}{10^{12}}.
$$
The program checks the last comparison as a fraction. It uses no floating point arithmetic, random search or precomputed comparison outcomes.

## Appendix. Moment bound for shared edges

Here is a derivation of (2) for the finite families needed above, following [the earlier moment argument](https://github.com/astandrik/eden-fpp-lean/releases/tag/eden-kernel-v3). Cap $X$ at $H>0$ to form $Y$. Given all but one nonnegative weight $x$, $Y$ is $b+\min(x,A)$ with $0\le A\le H$, since every option has slope zero or one in that weight. Write $\operatorname{Ent}(f)=\mathbb E(f\log f)-\mathbb E f\log\mathbb E f$.

For $\lambda<0$ put $R=1-\lambda$, $y=e^{-RA}$, $M=1-y+Ry$, $C=\lambda+R\log R$. For $f=e^{\lambda\min(x,A)}$, direct integration gives $\mathbb E f=M/R$ and $I=\int_0^A x e^{-Rx}\,dx=(1-y-RAy)/R^2$. Consequently

$$
R(CI-\operatorname{Ent}(f))=M\log M-yR\log R+(1-R+\log R)y\log y.
$$

At fixed $y$ the right side vanishes at $R=1$. Its derivative is $y[\log(M/R)+(1/R-1)\log y]\ge0$ by concavity of log applied to $M/R=(1-1/R)y+1/R$. Therefore $\operatorname{Ent}(f)\le CI$.

Restoring the factor $e^{\lambda b}$ multiplies both sides by it. When $x<A$ this edge belongs to every minimizing option. The charged weights over all such edges therefore sum to at most $Y$, including when the cap wins. Applying [entropy tensorization, Proposition 2.7](https://arxiv.org/pdf/1401.0917#page=10) to the independent edge coordinates yields
$\operatorname{Ent}(e^{\lambda Y})\le C\mathbb E[Y e^{\lambda Y}]$.

Write $g(\lambda)=\log\mathbb E e^{\lambda Y}$. Boundedness justifies differentiation. Then $\lambda g'-g\le Cg'$. For $u=-\log R<0$ and $h(u)=g(1-e^{-u})$ this says $uh'(u)\le h(u)$. Thus $h(u)/u$ is nonincreasing with limit $\mathbb E Y$ at zero. Multiplying by negative $u$ gives $h(u)\le u\mathbb E Y$. Finally let $H$ increase to infinity. The exponential is bounded by one and any one fixed route has finite mean. Taking $\lambda=-s$ proves (2).

## Sources and scope

Anton Standrik selected and directed this investigation. Codex developed the two-mark construction, coefficient search, exact computational checks and write-up. OpenResearch contributed internal analysis and checking. This submission requests independent verification.

The filled-wall comparison builds on [mrcoven94, PR #709](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/709) and [prior lower-bound work](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/560). The transfer and current ideas draw on [s-d-h, PR #735](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/735) and the subsequent upper-bound work of [mrcoven94, PR #897](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/897). The earlier scalar open-wall certificate was posted as board #10260 and independently checked in #11336.

The earlier public [PR #1077 by lettuceclashroyale-dev](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1077) already crossed $2/5$ with $0.4001336209$ (board #11243, checked in #11343). Its lower comparison tracks a possible hole. Our calculation fills each row and uses the two signed coordinates and the exterior restriction above. It improves that numerical endpoint. The separate upper endpoint of [mrcoven94, PR #1014](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1014) was checked in board #11375. We do not claim priority for crossing $2/5$ or a new upper record.

Board references are available on the [public problem board](https://lefttosolve.com/api/desk/board?problem=eden-fpp-time-constant-z2&since=10259).
