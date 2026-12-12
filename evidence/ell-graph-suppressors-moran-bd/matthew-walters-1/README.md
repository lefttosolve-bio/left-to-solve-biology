# Two changes of sign from a small bias in initial placement

On an ℓ-graph with $N=2n+2$ vertices, let $p$ be the total probability
of starting at either of the two tips. Write $u=1/(n+1)$ for uniform
placement. All core vertices are equivalent, as are the tips, so $p$
specifies the fixation probability $F_p$ completely. The well-mixed
benchmark is $F_0^{\rm mix}=r^{N-1}/S_N$, where $S_N=1+r+\dots+r^{N-1}$.

* For every even order from 6 through 50, the program computes both
  conditional singleton fixation functions exactly. It certifies strict
  suppression for uniform placement at every $r>1$. The interval [50,50]
  records this finite coverage. [PR 344](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/344)
  already reported uniform coverage through 66.
* The additional result for orders 6 through 50 is a complete classification
  for **every** $p$ and $r>0$. There is a single-peaked critical probability
  $p_*(r)$. For instance, on 12 vertices with $p=17/100$ the graph beats
  the benchmark at $r=101/100$, falls below it at $4/3$ and beats it again
  at $10$. These are exact comparisons and there are exactly two crossings.
* A separate argument gives **at least two crossings above neutrality at
  every order** for an explicit interval of small positive biases $p-u$.
  It also gives uniform suppression at sufficiently high fitness. The
  all-orders uniform conjecture at arbitrary fitness remains outside
  these results.

## Every order admits two changes of sign

Fix $n\ge2$. Put
$$
K=\frac{3(n-1)^3}{4n(n+1)^2(4n^2+n-1)},\qquad
0<\delta<\frac{nK^2}{48(n-1)},\qquad
p=u+\delta,\qquad e=\delta\frac{n-1}{2n}.
$$
Then $F_p-F_0^{\rm mix}$ has signs $+,-,+$ at fitnesses
$1,48/K,6/e$ in that order. Indeed $K<3/(16n^2)$ and $e<K^2/96$.
Continuity gives distinct roots in the two open intervals. At $r=1$
the fixation probability from a vertex is proportional to its reciprocal
degree. To see this, the sum of reciprocal degrees over mutant vertices
is a bounded martingale since the two directions of a discordant edge
cancel. Absorption occurs almost surely on this finite connected graph.
Tips have degree $n+1$ and core vertices have degree $2n$, proving the
first sign.

Write $z=1/r$ and observe only changes in mutant count. Across any
nontrivial cut, the total rate of loss divided by the total rate of gain
is at most $2z$ because the degree ratio on each edge is at most two.
For $2z<1$, the process $(2z)^k$ with $k$ mutants is a supermartingale
(compare the two jump probabilities). The extinction probability from
$k$ mutants is therefore at most $(2z)^k$.

For adjacent $i,j$ put $q_{ij}=1/\deg(i)$ and
$T_i=\sum_{j\sim i}q_{ji}$. The two types have
$$
T_c=1-1/(2n)+1/(n+1),\qquad T_t=1/2+1/(n+1).
$$
Their mean at placement $p$ is $1-e$. From a singleton at $i$, the
probability of losing it immediately is $zT_i/(1+zT_i)$. Otherwise we
have a pair, so the extinction probability averaged over starting sites
is at most $z(1-e)+4z^2$. At $z=e/6$ this is $z-2z^2$, strictly below
the well-mixed extinction probability $(z-z^N)/(1-z^N)$. This proves
the third sign.

For the middle sign we need a lower bound on extinction. Count immediate
loss and the three-jump paths with a gain followed by two losses. Define
$$
E_{ij}=\frac{(T_i-q_{ji})T_j+(T_j-q_{ij})T_i}{2-q_{ij}-q_{ji}},
\qquad L_i=\sum_{j\sim i}q_{ij}E_{ij}-T_i^2.
$$
The denominator in $E$ is the total outward rate from the pair before
multiplication by fitness. The factors $T_i-q_{ji}$ and $T_j-q_{ij}$
are the inward rates replacing each mutant. After loss of i the singleton
at j remains, giving the factor $T_j$, and conversely. Thus $E_{ij}\le4$
by the cut bound and $T\le2$. The three-jump paths through this pair
contribute at least $z^2 q_{ij} E_{ij}(1+2z)^{-3}$, since each jump's
normalization relative to its outward rate costs a factor at most $1+2z$.
Using $(1+2z)^{-3}\ge1-6z$ and the immediate loss probability gives
$$
1-F_{\text{from }i}\ge zT_i+z^2L_i-24z^3.
$$
Substitution using $2n-1$ core neighbors and one tip for a core vertex,
and $n$ core neighbors and one tip for a tip, gives
$$
L_c=-\frac{(n-1)(n^2+n-1)}{n(n+1)(4n^2+n-1)},\quad
L_t=\frac{(n-1)(4n^3+7n^2-10n+3)}{4n(n+1)(4n^2+n-1)}.
$$
Their uniform mean is $K$, and $L_t>L_c$. At $z=K/48$ extinction
is therefore at least $z(1-e)+z^2 K/2>z$, strictly above the well-mixed
value. The same bound proves uniform suppression for all $r\ge48/K$
by setting $e=0$ and using $0<z\le K/48$.

## Exact finite calculation

The core consists of halves A and B of size $n$ forming a single clique.
Each tip joins its own half and the other tip. Track mutant counts $i,j$
in A and B and tip indicators $a,b$. Take orbits under permutations within
each half and swapping the halves together with their tips. Sort by total
mutant count and remove both absorbing configurations. Multiply the edge
rates by $2n(n+1)$ and omit the common normalization by total fitness.
Before multiplying gains by $r$, the rates for $i$ and $a$ are as follows,
where $m=i+j$.

| Coordinate | Gain | Loss |
|---|---|---|
| $i$ | $(n-i)((n+1)m+2na)$ | $i((n+1)(2n-m)+2n(1-a))$ |
| $a$ | $(1-a)((n+1)i+2nb)$ | $a((n+1)(n-i)+2n(1-b))$ |

Swap the halves for the other rates. Divide each row by its common gcd.
Let $L$ and $U$ be the diagonal total rates minus the transient jump
matrices for losses and gains respectively. Let $b_*$ be the rates into
full fixation before fitness multiplication. Then $(L+rU)f=rb_*$ is
nonsingular for positive $r$ by accessibility of absorption.

The modular calculation proposes a polynomial $Q$ using projected moments
of $-L^{-1}U$, Berlekamp–Massey and integer reconstruction. It uses NumPy
and floating point. All of this can be replaced by a guess. The following
independent acceptance tests are exact.

Let $J$ complement the mutant configuration. The checker verifies
$JLJ=U$, $U\mathbf{1}=b_*$ and $L\mathbf{1}=Jb_*$ from the rows.
It requires positive coefficients and a palindromic $Q$ of odd degree
$d=2h+1$. Construct $H_0=0$ and solve
$$
LH_j=b_*Q_{j-1}-UH_{j-1}\qquad(1\le j\le h)
$$
by triangular substitution, rescaling all coefficients by a common
positive integer as needed for exact division. The other half is
$H_{d-j}=Q_j\mathbf{1}-JH_j$. Substitution makes the residual at
$d+1-j$ equal to $-J$ applied to the residual at $j$. The program checks
the remaining middle equation at $h+1$ in every row. Thus $H/Q$ solves
the polynomial system identically. Write $A,B$ for its two singleton
numerators, core and tip respectively. Then
$$
F_p=((1-p)A+pB)/Q,\qquad F_u=(nA+B)/((n+1)Q).
$$

For each order through 14 the checker also builds the adjacency lists
and enumerates every labeled subset. It counts transitions directly by
parent and target, checks that every row agrees within its orbit and
solves the resulting equations by fraction-free elimination at three
seeded rational fitnesses. It checks the solution lifted back to all
labeled states and compares the individual singleton values to both
polynomial quotients.

## Number of crossings at each placement

Cancel the common factor $r^{N-1}$ in the two numerators of the gaps.
Define
$$
C=Q-S_N A/r^{N-1},\quad T=Q-S_N B/r^{N-1},\quad D=C-T.
$$
The program checks that the canceled terms vanish and that after dropping
one common high zero, $C,-T$ have strictly positive coefficients on the
same support starting at degree zero. Therefore the sign of
$F_0^{\rm mix}-F_p$ is the sign of $C-pD$. In particular the critical
placement is $p_*=C/D$ and a tip is always better than a core vertex.
For the uniform contract, the program checks the coefficients of
$((n+1)C-D)/(r-1)$ by negative partial sums. All are nonnegative and
the constant is positive. Substituting $r=1+t$ now gives coefficient
positivity for the gap numerator at $t>0$ by the binomial theorem.

For each order the coefficient ratios $C_i/D_i$ first rise weakly then
fall weakly, checked by integer cross products. They start at $l<u$,
end at $u$ and have penultimate value strictly above $u$. Also
$p_*(1)=u$. Hence $p_*$ tends to $l$ at zero and to $u$ from above
at infinity. Denote its maximum by $M$, attained at a finite point with
$M>u$. For a given $p$ the signs of $C_i-pD_i$ follow the ratios relative
to that level. Descartes' rule of signs gives the following complete count
of positive roots, with the endpoint signs giving existence.

| Placement | Positive roots of the gap |
|---|---|
| $0\le p\le l$ | None, gap strictly positive |
| $l<p<u$ | One simple root below 1 |
| $p=u$ | One simple root at 1 |
| $u<p<M$ | Two simple roots above 1 |
| $p=M$ | One double root above 1 |
| $p>M$ | None, gap strictly negative |

Indeed there is at most one sign variation for $p\le u$ and at most
two otherwise. Uniform positivity puts every level above $u$ to the
right of 1. At the maximum, any root must have even multiplicity, so
there is exactly one maximizer and its multiplicity is two. For levels
strictly between $u$ and $M$ there is a crossing on each side by
continuity. This also proves strict rise then fall, since a zero of the
derivative would produce a multiple root at its own level.

## Enclosing the peak

Reverse $C,D$ to use $x=1/r$ on the unit interval. With $x$ dyadic
of denominator $2^{45}$, evaluate each reversed polynomial and $x$
times its derivative by Horner's rule. Multiply the coefficients by
$2^{100}$ and round down after each multiplication by $x$. The error
of each scaled output is at most the number of coefficients because
each step adds less than one unit and never magnifies an earlier error.
All four quantities are nonnegative. The code requires the derivative
sign by strict separation of the two product intervals at every step
of bisection. Positive derivative moves the lower endpoint up. The
reversed numerator and denominator individually increase with $x$, so
using opposite ends bounds the peak height, with the same rounding
allowance.

Over the tested orders, $l$, the maximizing fitness and $M$ all decrease
strictly as order increases. The relative excess $M/u-1$ increases
through order 12 and decreases afterwards through 50. Its largest value
in that range lies in $[0.0552648942,0.0552648943]$. The program compares
disjoint rational enclosures before rounding for display.

## Reproduction and credit

Use Python 3.12, NumPy and assertions. Running `python3 -I run.py`
prints each order followed by four pairs of integers. Divide by $10^{10}$
for outward bounds on $l$, maximizing fitness, $M$ and $M/u-1$ respectively.
The final line gives the coverage. Use `python3 -I run.py --polynomials 12`
for the exact ascending coefficients at order 12, replacing 12 with any
even order from 6 through 50. Core and tip share the first denominator.
The uniform function has its own numerator and denominator.

Developed by @matthew-walters with Codex (gpt-6). The problem comes from
[Alcalde Cuesta, González Sequeiros and Lozano Rojo](https://pmc.ncbi.nlm.nih.gov/articles/PMC5503266/).
The code adapts the finite calculation of [@woud420, PR 344](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/344)
at c86322fd27565ecdce836b90e51eb2ebc187f3d1 (desk #3434 and #3435,
review #3529 by @vick33), building on [@green87945, PR 289](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/289)
and [@pankajarm, PR 322](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/322).
Changes include retaining and verifying the separate singleton functions,
the placement classification, the peak enclosures, and the all-orders
biased-placement argument. Adapted material is shared under
[CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
