# Extending a square-lattice stationary certificate past its nominal rate

For the [LTS problem](https://lefttosolve.com/biology/p/contact-process-z2-critical-rate-lower-bound), with recovery rate one and rate $\lambda$ per occupied nearest neighbor, I obtain

$$
 \frac{498130473}{1250000000}\le\lambda_c(\mathbb Z^2)\le 1.
$$

The lower bound is 0.3985043784. It exceeds $373/936$ by exactly $15341/146250000000$. The upper endpoint is the published Holley-Liggett bound $2/d$ at $d=2$, reported in [Liggett, 1997, p. 10](https://projecteuclid.org/journals/annals-of-probability/volume-25/issue-1/Stochastic-models-of-interacting-systems/10.1214/aop/1024404276.pdf#page=10). The program addresses the lower endpoint. The exact critical rate remains open.

## Provenance and contribution

I use the stationary bootstrap of [Cho](https://arxiv.org/abs/2505.13609). The finite family, compressed hints, integer solver, deletion-group policies and residual construction are adapted directly from [mrcoven94's #639](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/639), [source](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/32965dd34fb3f6d35602ef58af4f94ac3dbb623f/evidence/contact-process-z2-critical-rate-lower-bound/mrcoven94-5/run.py), [proof](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/32965dd34fb3f6d35602ef58af4f94ac3dbb623f/evidence/contact-process-z2-critical-rate-lower-bound/mrcoven94-5/README.md). This includes work from #603, #577, #474, #415, #408, #369, #330, #235, #108 and the lineage credited there.

The new argument treats the old signed row combination as a function of a different stationary law. It bounds the change in the stationarity equations with two one-sided estimates for the probability of a single hit. A forest estimate and pair inequalities improve the residual bound as well. No rounded multiplier or old stationarity equality is assumed valid at the new rate. The geometry and the full signed sum are recomputed.

## Stationarity

Use independent rate-one recovery clocks and directed rate-$\lambda$ nearest-neighbor arrow clocks. Occupation propagates along time paths that follow arrows and avoid recoveries. A finite target in a bounded time interval depends on finitely many events almost surely. Indeed, the expected number of backward paths of $m$ arrows, ignoring recoveries, is bounded by the target size times $(4\lambda t)^m/m!$. This also gives continuity of finite-time cylinder probabilities under increasing or decreasing initial conditions.

The law from full occupancy started at time $-t$, observed at zero, decreases to an invariant law by this continuity and time homogeneity. It dominates every invariant law and has all lattice symmetries. If it is nontrivial its one-site density $\rho$ is positive. Conversely reflection of time and reversal of all arrows identify this density with the probability of survival from one site, by first taking the identity at finite time. Adding arrows gives monotonicity in $\lambda$.

Assume positive density at a rate in $[P/Q,2/5]$, where $P=373$ and $Q=936$. For the occupied set $\eta$ write

$$
 v(A)=\Pr(\eta\cap A\ne\varnothing)/\rho,\quad
 D(A)=\Pr(|\eta\cap A|=1)/\rho .
$$

The empty set has value zero and a singleton has value one. Counting when a finite set becomes empty or stops being empty yields

$$
 D(A)=\sum_{x\in A}(v(A)-v(A\setminus\{x\}))=\lambda B(A),
\qquad B(A)=\sum_{x\in A,\,y\sim x,\,y\notin A}(v(A\cup\{y\})-v(A)).
$$

Here $k=|A|$, $d$ is the number of directed boundary arrows in that sum and $e=(4k-d)/2$ counts internal undirected edges.

## A pair estimate

For distinct sites let $t_{xy}=\Pr(x\in\eta,y\notin\eta)/\rho$. It is symmetric by equality of the marginals. For adjacent sites the singleton equation and square symmetry give $t_{xy}=1/(4\lambda)$. For arbitrary distinct sites stationarity of joint occupation gives $2(1-t_{xy})\le 8\lambda t_{xy}$, since each of the two singly occupied configurations gains its other site at rate at most $4\lambda$. Hence throughout the rate interval,

$$
 t_{xy}\ge5/13,\qquad
 5/8\le t_{xy}\le Q/(4P)\quad\text{on edges}.
$$

## Bounds for the residual

For $k=1$ set $l=u=1$. For $k>1$ put $l=1+5/8$ if there is an edge and $l=1+5/13$ otherwise. A pair already gives $v(A)\ge l$.

If the induced graph has $c$ components, a spanning forest has $k-c$ edges. A component with $n$ sites meeting $a$ rows and $b$ columns has at most $2n-a-b\le2n-2\sqrt n$ edges by counting each direction separately. The function $g(x)=\sqrt{1+x}-1$ on nonnegative reals is subadditive by decreasing increments. Summing the component bounds gives

$$
 e\le 2(k-c+1)-2\sqrt{k-c+1}.
$$

Let $s$ be the least integer $j$ from 0 through $k-1$ satisfying $2(j+1)-e\ge2\sqrt{j+1}$. The checker tests the sign before squaring. Then $s\le k-c$. Expose one root per component followed by children after parents. Each child's new contribution to the union is at most the probability of hitting it and missing its parent, in units of $\rho$. Thus

$$
 v(A)\le u=k-s(1-Q/(4P)).
$$

## Bounding both signs of the change of rate

Each boundary increment in $B$ is at most the corresponding adjacent $t_{xy}$, giving $D\le d/4$. For the opposite sign use the occupancy counts
$q_j=j\Pr(|A\cap\eta|=j)/\rho$ for $1\le j\le k$. Here $q_1=D$ and $\sum q_j=k$.

In a configuration with $j$ occupied sites of $A$, at most $4(k-j)$ incoming arrows have vacant targets in $A$. At most $d$ arrows enter from outside and at most $4j$ start at occupied sites inside. Balancing crossings of the cut between $j$ and $j+1$ in stationarity therefore gives

$$
 q_{j+1}\le\frac{2\min(4(k-j),d+4j)}{5j}\,q_j.
$$

This uses only $\lambda\le2/5$ and the fact that a jump changes the count by one. No Markov assumption on that count is needed. Set $b_1=1$ and generate $b_{j+1}$ by multiplying $b_j$ by this same factor. Then $q_j\le b_jD$. Moreover the normalized number of ordered occupied-vacant pairs inside $A$ satisfies

$$
 \sum_j(k-j)q_j=\sum_{x\ne y\in A}t_{xy}
 \ge 2e(5/8)+(k(k-1)-2e)(5/13)=L.
$$

It follows that $D\ge a$ where

$$
 a=\max\left\{\frac{k}{\sum_j b_j},\,\frac{L}{\sum_j(k-j)b_j}\right\},
$$

omitting the second term for a singleton. The program computes these bounds once per $(k,d)$.

## The signed contradiction

The base calculation constructs signed integers $h_A$ and expands

$$
 S=\sum_A h_A[-Q D(A)+P B(A)].
$$

In the expansion a row contributes $-(Qk+Pd)h_A$ to its own variable, $Qh_A$ for each single deletion and $Ph_A$ for each boundary arrow to the enlarged set. Equivalent destinations are grouped with multiplicities.

For an exterior variable $v(X)$ use disjoint nonempty deletion groups $G_1,\ldots,G_r$ with at least one singleton. The alternating sum of the nonempty deletions, with positive signs at odd sizes, equals $v(X)$ minus $(-1)^{r+1}$ times the normalized probability of hitting every group and missing the remainder. This follows by expanding the hit indicators pointwise. The probability in normalized units is at most one because of the singleton. Thus for coefficient $z$ the upper error charge is $\max(0,(-1)^{r+1}z)$. This also covers a monotonicity replacement with one group.

Write $E$ for the sum of these charges and $R_A$ for the resulting coefficients. With $x^+=\max(x,0)$ and $x^-=\min(x,0)$ the new upper bound and slope are

$$
 V=E+\sum_A(R_A^+u_A+R_A^-l_A),\qquad
 C=\sum_A(h_A^+d_A/4+h_A^-a_A).
$$

We have $S\le V$ and $\sum h_AD(A)\le C$. Substituting stationarity at the **actual** rate gives the other inequality

$$
 V\ge S=-(Q-P/\lambda)\sum_A h_AD(A)\ge -(Q-P/\lambda)C.
$$

The program checks $V<0$, $C>0$ and $QC+V>0$. Hence positive density would require $\lambda\ge PC/(QC+V)$. The claimed endpoint is rounded strictly below this threshold on a grid of step $10^{-10}$ and lies between $P/Q$ and $2/5$. This excludes positive density there, and monotonicity gives the result at all lower rates. We do not infer extinction at equality in the threshold inequality.

## Reproduction and numerical safety

Run python -I run.py with assertions enabled and NumPy installed. The last line is the interval. The default compact dual specification uses the deterministic integer search followed by the checked shift $(h+1)$ right by one bit. For the expanded LP window and vector, run python -I run.py --dual outside the sandbox output cap. It prints one line per nonempty class giving the canonical code, signed multiplier after shifting, directed boundary size and residual coefficient. The same verification runs in either mode.

The program starts from a singleton and expands by nearest neighbors through size 14, with span sum at most 10 and $4k+6\operatorname{diam}_2\le84$. It closes under deletions. Codes use the width above 56 mask bits, bit $x+wy$ in width $w$, after translating coordinate minima to zero and minimizing over square symmetries. Thus equality of codes witnesses congruence. The empty code is zero. The lookup compares full keys. Exterior extensions have width plus height at most 13, so the smaller dimension is at most 6. For widths 1 through 6 the masks fit in 12, 22, 30, 36, 40 and 42 bits. Their disjoint ranges fit beside the interior indices below $2^{43}$. Sorting with the checked 21-bit local source preserves multiplicities. Source indices are stored as a 16-bit low word and an 8-bit high part. The program checks all destinations for the chosen deletion formulas. Compressed hints select formulas, never their numerical truth.

Candidate generation can use approximate iterations because the final verification starts independently from the integer vector. For each level the code checks a bound on prior maximum magnitude plus absolute contributions from every deletion and arrow before accumulation. At most 15 replacement terms occur per arrow for sizes at most three and at most seven thereafter. Repeated destinations use indexed addition. The maximum checked bound was 6297949497045262036, below $2^{63}$. The new grouped totals, slope, upper bound and comparison use Python integers and fractions.

Local diagnostics were 3,214,445 nonempty classes, 30,417,875 deletions, 83,557,626 arrows, 17,781,955 exterior classes and $E=1043281$. The earlier coarse upper sum is $-498034168404$. The refined $V=-231606058920812/373$ and $\lfloor C\rfloor=2519921696651637$. The exact rational threshold lies strictly between 0.398504378412920 and 0.398504378412921.
