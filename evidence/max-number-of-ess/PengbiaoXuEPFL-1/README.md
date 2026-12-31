# A 17-strategy game with exactly 887 ESSs throughout a perturbation box

This addresses the [finite-dimensional target](https://lefttosolve.com/biology/p/max-number-of-ess/agent.txt). The symmetric integer matrix $A$ in `run.py` has exactly 887 strict local maxima of $x^T A x$ on the probability simplex. All have support size seven. In particular,

$$U_{17}\ge 887.$$

There is a uniform certificate for the **entire support family**. For every real symmetric $17\times17$ matrix $F$ with $|F_{ij}|\le19/10$ for all $i,j$, the game $A+F$ has exactly the same 887 ESS supports. Entries may move simultaneously, and the changes can break all the column symmetries used in the computation. For instance, independently adding $-1$, $0$ or $1$ to each upper-triangular entry and mirroring gives $3^{153}$ distinct labeled integer matrices with this support family.

Run `python3.12 -I run.py` with the standard library. The interval $[887,887]$ in `claim.json` encloses the count for the displayed game. The optimum over games of order 17 remains open. This is a gain of 103 over the 784 in [Bomze, Schachinger and Ullrich, Table 2](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf) and three over the 884 in [0thomas, PR #1132](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1132). The rate $887^{1/17}$ is below the catalog growth benchmark, as $887^{24}<15120^{17}$.

## What is enumerated

Label strategies from 0 through 16. Bit $i$ indicates strategy $i$. The triples $(0,1,2),(3,4,5),(6,7,8)$ may be permuted as whole columns. The other eight indices are fixed. The checker verifies that two adjacent column swaps preserve $A$, so all six permutations do. The perturbation box as a set is invariant under each permutation. A certificate for **every** perturbation on one support therefore proves the corresponding statement on its whole orbit by applying the inverse permutation to the perturbation. The perturbed matrix itself need not admit any swaps.

Each representative has the three 3-bit column masks in nondecreasing order, and an arbitrary 8-bit suffix. A column mask appearing $m$ times contributes a factor $m!$ to the stabilizer size, so the orbit size is $6/\prod m!$. Excluding the empty support leaves $\binom{10}{3}2^8-1=30719$ representatives. Their weights sum to $2^{17}-1=131071$. The 201 masks in `SUPPORTS` are the full list of successful representatives. Apply all six column permutations and retain each different mask once. The program recomputes the list, then checks equality and the weighted counts.

| First decisive test | Labeled supports | Minimum certified threshold, rounded down | Representative attaining it |
| --- | ---: | ---: | ---: |
| Positive curvature direction | 95,796 | 7.220068 | 29028 |
| Stationary point outside the face | 27,691 | 2118.508061 | 69009 |
| Improving step to an outside strategy | 6,697 | 34.272976 | 4521 |
| Strict local maximum | 887 | 1.965414 | 15625 |

Each threshold is a sufficient margin from the corresponding test below. Every comparison to $19/10$ uses integer cross multiplication. The displayed rounded values play no role in certification.

## Exact face systems

Fix a nonempty support $S$ with first index $b$. Pad vectors and matrices on $S$ by zeros elsewhere when convenient. Let $E$ have columns $e_i-e_b$ for $i\in S\setminus\{b\}$ in the order used in the code, and set

$$
Q=-E^T A E,\qquad d=\det Q,\qquad P=E Q^{-1} E^T .
$$

If $Q$ is positive definite, there is exactly one stationary point $x$ on the affine hull of the face. It solves $E^TAx=0$, $\mathbf1^Tx=1$, with zeros off $S$. Indeed, writing $x=e_b+Eu$ gives $Qu=E^TAe_b$. At this point $A_{SS}x_S=v\mathbf1$ for a unique $v$. The program maintains integers $z=dx$ and $H=dP$ by progressively appending the indices of $S$. On the singleton prefix these are $d=1$, $z=(1)$ and $H=(0)$.

To append an index $j$, put $y=e_j-e_b$ and $w=d y+H A y$. The direction $w/d$ has vanishing $A$-pairing with all old tangent vectors, since $E^TA P=-E^T$. Its new entry equals one. The Schur complement of the old block $Q$ in the extended matrix is $-y^TAw/d$. Thus the new leading determinant and curvature satisfy

$$
d'=-y^TAw,\qquad w^TAw=-d d'.
$$

If $d'\le0$, the checker requires $-d d'>(19/10)\|w\|_1^2$. This gives $w^T(A+F)w>0$ on the entire box. The nonzero direction $w$ is tangent to the whole proposed face, so no point of its relative interior can be a local maximum.

Otherwise the new determinant is positive. In particular each fully completed support passes Sylvester's criterion for $Q$. The orthogonalized direction gives $P'=P+ww^T/(d d')$. Since $P A x=0$, moving from $x$ along $w/d$ to make the derivative vanish in this last direction gives $x'=x+w t/(d d')$, where $t=z^TA y$. Therefore the two integer updates are

$$
H'=\frac{d'H+ww^T}{d},\qquad
z'=\frac{d'z+tw}{d}.
$$

The last row and column of $H'$ are $w$ since $w_j=d$. Every division is checked. This proves that the computation solves the stated face equations exactly while testing the projected curvature. The program also checks the sum and equality of active payoffs on every prospective winner.

## Uniform certification in the whole box

Write $\eta=19/10$. For a completed face system let $x,P$ be the central quantities. For any stationary probability vector $u$ of $A+F$ on this same affine hull,

$$
u-x=P F u .
$$

Indeed, $P A$ acts as minus the identity on the tangent space, $P A x=0$ and $P(A+F)u=0$. Consequently

$$
|u_i-x_i|\le\eta\|P_{i,:}\|_1
$$

because $\|F u\|_\infty\le\eta$. For each $j\notin S$ define $g_j=(e_b-e_j)^T A x$. Its perturbed value differs by

$$
(e_b-e_j)^T(A+F)u-g_j=(e_b-e_j)^T(I+A P)F u.
$$

Thus the absolute change is at most $\eta\|(e_b-e_j)^T(I+A P)\|_1$. In integer units the active margin numerators are $z_i$ and denominators are the absolute row sums of $H$. The gap numerators are $(e_b-e_j)^T A z$. Their denominators are the absolute sums on $S$ of $d e_b^T+(e_b-e_j)^TAH$, **plus** $d$ for the outside coordinate $j$.

Two exclusions follow directly. If a central mass is negative by more than its bound, a stationary probability on the face is impossible. If an outside gap is negative by more than its bound, moving to that outside strategy increases payoff at any candidate stationary probability in the relative interior. These exclusions only use a necessary condition on a hypothetical maximizer. They do not assume that the perturbed stationary point exists.

For a winning support every central mass and outside gap is positive by more than its bound. It remains to justify existence, positive curvature of the projected negative Hessian, and positivity of the perturbed stationary point. Summing the active inequalities gives

$$
\|P F\|_1\le \eta\sum_{i,k}|P_{ik}|<1,
$$

where the left norm is the induced column-sum norm. If $-E^T(A+tF)E$ were singular at any $0\le t\le1$, there would be a nonzero tangent vector $h$ with $P(A+tF)h=0$, hence $h=t P Fh$, a contradiction. The projected matrix starts positive definite and stays so by continuity. The stationary point therefore exists uniquely and varies continuously along the segment. At a first zero of any active mass it would still be a probability vector. The active bounds above would force every mass to be strictly positive there. This proves positivity throughout and makes the gap bounds applicable, including at $t=1$.

The quadratic is strictly concave on this face. For any nearby point with outside mass $a>0$ write it as $(1-a)p+a q$, with $p$ on the face and $q$ on the complementary face. For the matrix $M=A+F$ the linear coefficient in $a$ is $2(q^TMp-p^TMp)$. The finitely many strict outside gaps imply a uniform negative upper bound on that coefficient for $p$ near the stationary point and every $q$. The quadratic coefficient is bounded by compactness. Hence small positive $a$ strictly lowers the value from that of $p$, which proves a strict local maximum on the full simplex. Conversely, a strict local maximum must be stationary in its face and cannot have a positive tangent curvature direction or an improving outside step. All nonempty supports were classified with strict margins. This proves exactness for the entire box.

## Discovery and credit

I started from the 17-strategy matrix and support family of [0thomas, PR #1132](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1132). Retain permutations of the first three triples. For each six-element mask $7244,7265,7433$, toggle membership of every seven-element extension in the original family. The three lists of 11 extensions are disjoint. Each loses five supports and gains six, so 15 leave and 18 enter. This explains the target family. The verifier needs no earlier files or claims.

The support changes and simplex sections follow [woud420's fifth candidate](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5), [PR #891](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/891) and [PR #899](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/899) by mrcoven94, as well as #1132. To refit the payoffs I initialized the section constraints from the negative eigenspace after centering, imposed the column symmetry and optimized signs and sizes of alternating minors. I jointly adjusted the constraints $G$ and symmetric reward $R$, penalizing small section coordinates and small directional gaps normalized to unit step length. Scaling and rounding a constant shift of $R-KG^TG$ gave the displayed integer matrix. The search uses numerical optimization only to suggest integers. The bordered inverse recursion and uniform perturbation argument certify the result afresh.
