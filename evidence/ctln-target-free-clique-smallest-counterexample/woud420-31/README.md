# A uniform 21-vertex CTLN and a sharp change of minimum order

Call a counterexample **uniform** if all positive activities are equal. Count vertices on the support. A degree cap $D$ means that every irreducible factor over $\mathbb Q$ of the characteristic polynomial of the missing adjacency has degree at most $D$. Multiplicities are unrestricted.

Write $t=1+\delta/\varepsilon$ and $s=1/\varepsilon-1$. Legality is equivalent to $t>2$ and $s>1/(t-2)$. All results at a given $t$ hold for **every** legal real $s$. Define
$$
 P(X)=X^{10}-3X^9+13X^8-25X^7+48X^6-57X^5+58X^4-39X^3+20X^2-6X+1,
 \qquad T=\frac1{\max_{P(z)=0}\Re z}.
$$
We certify $3.13319157512<T\le3.13319157513$.

**Theorem.** The following are exact minimum orders of uniform counterexamples.

| Condition | Ratio | Minimum |
|---|---|---:|
| Degree cap $10\le D\le15$ | $3\le t<T$ | 21 |
| Degree cap $10\le D\le12$ | $T\le t\le33/10$ | 22 |
| An equitable partition into 5 to 16 cells | $3\le t<T$ | 21 |

Equitable means that for every ordered pair of cells, the number of incoming missing arcs from the source cell is constant across vertices in the target cell. Equivalently we can count present arcs. The new graph attaining 21 has a **unique** proper nontrivial equitable partition, into 11 cells. It has no nonidentity automorphism. Requiring exactly 11 cells also gives minimum 21 for $3\le t<T$ and forces at least 22 vertices for $t\ge T$. The graph itself works at all $2<t<T$. Its activity at the standard weights is $2/41$ at every vertex.

The exact interval $[1,1]$ answers **part (b)**, existence at $(\varepsilon,\delta)=(1/4,1/2)$. Smaller unrestricted examples are known, including [PR #54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) and [PR #138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138). The minimum without the added conditions on uniform examples stays open. We make no claim on the five-vertex Lean question.

The lower bound uses the auxiliary-polynomial method of [#2605, woud420-21](https://github.com/woud420/left-to-solve-biology/tree/9bd9de1ae18544e06cb62618f5a319aa7dbeb16f/evidence/ctln-target-free-clique-smallest-counterexample/woud420-21), the coefficient enumeration of [#3341, woud420-29](https://github.com/woud420/left-to-solve-biology/tree/37ab14315d05d652a2a90e7310c6a95979751edc/evidence/ctln-target-free-clique-smallest-counterexample/woud420-29), and the factor classification of [#3446, woud420-30](https://github.com/woud420/left-to-solve-biology/tree/e61ae83d35a25f09bb9a921ae0a125dd096e09e5/evidence/ctln-target-free-clique-smallest-counterexample/woud420-30), reproduced below with the necessary computations. The last supplied order 22 and obtained its optimality with cap 9 at $t=3$ and with cap 12 at $16/5\le t\le33/10$. Here we attain order 21, identify the precise transition for caps 10 to 12, and give the equitable-partition result.

## 1. Reduction and notation

Restrict to the support, which suffices for lower bounds and retains stability on the induced graph. A clique support would have equal activities by subtraction of the equations. Any outside target would then have input equal to $\varepsilon$ times that positive activity, impossible. Thus the support is a nonclique. Normalize drive to 1, since changing the positive drive just scales the solution.

Let $N_{ij}=1$ for $i\ne j$ with missing arc $j\to i$, zero otherwise. Then
$$
 I-W=\varepsilon(I+tN+sJ)
$$
with $J$ all ones. Uniform activity requires a common row sum $d>0$ of $N$. Conversely, given that row sum the full-support equations have the solution
$$
 x_i=(1+s)/(1+td+sn).
$$
Under stability the matrix is nonsingular, so in particular regularity forces uniform activity. The uniform line contributes a positive eigenvalue of $I-W$, and $J$ vanishes on the quotient by it.

The roots $z=x+\mathrm i y$ of the monic integer polynomial
$$
 C(X)=\det(XI+N)/(X+d)
$$
are the eigenvalues of $-N$ on that quotient. Strict stability is exactly $x<1/t$ for all these roots. Each has $|z|\le d$ by the row sums. Set $m=n-1$. From the zero diagonal and nonnegativity,
$$
 \sum_C x=d,\qquad m>td,\qquad
 \sum_C(y^2-x^2)=d^2-\operatorname{tr}N^2\le d^2. \tag{1}
$$
All root sums include multiplicities.

For any monic integer factor $P=X^h-aX^{h-1}+c_2X^{h-2}+\cdots$ call $a$ its trace and put
$$
 L(P)=\sum_P(y^2-x^2)=2c_2-a^2.
$$
For linear factors take $c_2=0$. These quantities add under multiplication. Trace is integral and $h>ta$.

## 2. Exact analytic and polynomial tools

### Bounds in vertical strips

Use the nonnegative integer weights $w_f$ and the monic polynomials $f$ of `AUX` in `run.py`, listed by descending coefficients. Define
$$
 H(z)=y^2-x^2-10^{-6}\sum_{f:w_f>0} w_f\log|f(z)|.
$$
Take $+\infty$ at a pole. For every monic integer factor $P$ of $C$ after removing zero roots, if $t\ge3$,
$$
 L(P)\ge\sum_P H(z). \tag{2}
$$
Indeed, each $f$ is irreducible over $\mathbb Q$, checked modulo its listed prime by testing all possible monic divisors through half its degree. Except for $X$, each has at least one root with real part at least $1/3$, by the trace or by the exact Hurwitz test for the quartic. Thus it cannot divide $P$. The absolute product of $f$ on the roots of $P$ is the absolute value of a nonzero integer resultant and is at least one.

The following are strict lower bounds on the entire indicated lines. All decimals in this proof are exact.

| $x$ | $H$ |
|---:|---:|
| $-3$ | $-14.74$ |
| $-7/3$ | $-10.21$ |
| $-2$ | $-8.19$ |
| $-1$ | $-2.93$ |
| $-2/3$ | $-1.40$ |
| $-1/3$ | $-0.18$ |
| $1/3$ | $1.402$ |

Between any two listed lines we may interpolate the lower bounds linearly. Subtract the interpolating affine function of $x$. The difference is harmonic except at poles where it tends to $+\infty$, and tends uniformly to $+\infty$ as $|y|\to\infty$ in the strip. Apply the minimum principle to a sufficiently tall rectangle with small disks about the poles removed.

Here are details of the certificate for those lines. Put $u=y^2$. For $u\ge64$ and $|x|\le4$ each $|f(z)|\le64(2u)^{\deg f/2}$ from the absolute coefficient sums. The total scaled weight is at most 3 and the degree-weighted total at most 6. Hence
$$
 H\ge u-16-3\log64-3\log(2u)>2
$$
by monotonicity from 64. For $0\le u\le64$, `norm_poly` expands $|f(x+\mathrm i\sqrt u)|^2$ by the binomial theorem, clearing denominators. `vertical` uses interval Horner evaluation on closed intervals, with subdivision until the lower bound on $u$ and upper bounds on the logarithms of those squared moduli suffice. Each interval has nonnegative endpoints, so for a current range $[a,b]$ the minimum product uses $a$ and the maximum uses $b$. A failed subdivision at the finest grid would raise an error.

To bound logarithms, reduce by powers of two to $1\le v\le2$. Use $2\sum_{k\ge1,\ k\ {\rm odd}} r^k/k$ with $r=(v-1)/(v+1)\le1/3$. The omitted tail starting at 25 is at most $2/(25\cdot3^{25}(1-1/9))<10^{-12}$. Each of the first twelve terms is rounded down after multiplying by $10^{12}$. Adding 13 to the sum of floors thus gives a scaled upper bound. Use an upper or lower bound on $\log2$ according to the sign of its multiplier.

### The finite polynomial tests

The function `factors` enumerates **all** monic integer polynomials $P$ of degree $h$ with specified trace $a$, $c_2\le B$, and every root of real part $<1/\tau$. Trailing zeros are allowed. For $\tau=u/v$ in lowest terms, test the strictly Hurwitz polynomial $u^h P((X+v)/u)$ with descending coefficients
$$
 q_k=\sum_{j=0}^k\binom{h-j}{k-j}u^j v^{k-j} c_j,
 \qquad c_0=1,\quad c_1=-a. \tag{3}
$$
A Hurwitz polynomial with positive leading coefficient has all coefficients positive by real factorization. At step $k$ the only unknown in (3) is $c_k$, with multiplier $u^k$. For $k=2$ use $B$. For $k=3$ use $q_3<q_1q_2$ from the second Hurwitz determinant. For $k\ge4$, putting $r=k\bmod 2,\ i=\lfloor k/2\rfloor,\ b=\lfloor(h-r)/2\rfloor$, Newton's inequalities give
$$
 q_k\le\frac{(b-i+1)(i-1)q_{k-2}^2}{(b-i+2)i q_{k-4}}
$$
because the list $q_r,q_{r+2},\ldots,q_{r+2b}$ has only negative roots when used as polynomial coefficients. This gives a finite complete range of integers.

For completeness, the alternating-root argument from #3341 also justifies the prefix test. Write the transformed polynomial as $X^{h\bmod2}E(X^2)+X^{1-(h\bmod2)}O(X^2)$, where the exponents are the parity bit and its complement. The roots of $E,O$ are simple negative and strictly alternate in increasing order starting with $E$. Indeed on $X=\mathrm i y$ as $y$ increases from 0 to infinity the continuous argument increases from zero to the limit $h\pi/2$. A root $\zeta$ contributes the positive derivative $-\Re\zeta/|\mathrm i y-\zeta|^2$ and pairing conjugates gives the limit. Crossings of successive multiples of $\pi/2$ strictly below the limit account for all the roots, ordered by reversing $y$ to order $-y^2$. Conversely, these alternating negative roots and positive leading coefficients imply strict Hurwitz stability. Interpolate ordered roots and leading coefficients to the corresponding pair for $(X+1)^h$. No root can cross the imaginary axis during the deformation.

For a prefix ending at $k$, multiply by $X^\eta$ with $\eta=(h-k)\bmod2$. The new pair still strictly alternates, appending a zero root if $\eta=1$. Differentiate both members in their common variable $(h+\eta-k)/2$ times and divide by the factorial of this order. Differentiation preserves strict alternation starting with $E$. To see this, $O/E$ has simple poles with residues all positive if $\deg O=\deg E-1$ and all negative for equal degrees. Therefore $E'O-EO'$ has that strict sign. At consecutive roots of $E'$, $E$ alternates signs, forcing roots of $O'$ between them. For equal degrees the largest root of $E'$ has $E<0$ and hence $O'<0$, giving the extra root to its right. Rolle's theorem gives simplicity and strict negativity after one differentiation. The degree-one case has no roots after differentiation. Thus recombination in degree $k$ gives a Hurwitz polynomial with coefficients
$$
 \binom{\lfloor(h+\eta-j)/2\rfloor}{\lfloor(k-j)/2\rfloor}q_j,
 \quad 0\le j\le k.
$$
Only the prefix is used. At $k=h$ this is the original Hurwitz test.

The program obtains the following counts at $\tau=3$.

| $\tau$ | $h$ | $a$ | $B$ | Count |
|---:|---:|---:|---:|---:|
| 3 | 7 | 1 | 3 | 0 |
| 3 | 10 | 2 | 7 | 0 |
| 3 | 13 | 3 | 11 | 0 |
| 3 | 13 | 4 | 18 | 0 |
| 3 | 10 | 3 | 13 | 3 |

Padding by powers of $X$ preserves the tests on trace, $c_2$ and real parts, so each row also controls smaller degrees. We use exact Routh first-column tests, multiplying each new row by the positive pivot and removing a positive common divisor when possible. Positive rescalings preserve all subsequent signs. A nonpositive pivot, including zero, fails strict stability.

## 3. Small orders for $t\ge3$

Suppose $n\le21$, so $m\le20$ and $1\le d\le6$. We first exclude $d\le4$. Apply (2) to all nonzero roots, of count $m'\le20$. The sum of their deficits $1/3-x$ is $m'/3-d$.

If $d\le3$ then $x\ge-d$. The table and interpolation give $H>4x$ for $x\ge-1$, $H>4x-0.2$ for $x\ge-2$, and $H>4x-2.75$ for $x\ge-3$, always with $x\le1/3$. For $d=3$ there are at most two roots with $x<-1$, at most one of them with $x<-2$, by the deficit sum. Thus $\sum H>12-2.75-0.2>9$. For $d=2$ at most three roots have $x<-1$, giving $\sum H>8-0.6>4$. For $d=1$ the first bound suffices. Each contradicts (1).

If $d=4$, then $13\le m'\le20$ and $x\ge-7/3$ by the other real parts. At most one root has $x<-1$. Interpolating on either side of $-1$ gives
$$
 H>3.25x+0.315-2.21\max(0,-1-x).
$$
The last maximum is at most $\max(0,m'-16)/3$ by the deficit sum. Hence $\sum H>13+0.315m'-2.21\max(0,m'-16)/3>16$, another contradiction.

### The possible factorizations

Factor $C$ over $\mathbb Q$ into monic integer irreducibles, counting multiplicities. Let $A$ be the sum of the positive traces, and $r$ the number of those factors. Then $A\ge d$ and $3A+r\le m\le20$. For $d=5$ or $6$, either there is a factor of trace at least 5 and degree at least 16, or exactly one of the following cases occurs.

* For $d=6$, two factors of degrees 7 and 13, with traces 2 and 4.
* For $d=6$, two factors of degree 10, each of trace 3.

To prove this, first suppose $A=6$. If $d=5$, a negative-trace factor takes at least one degree, forcing $r=1$. If $d=6$ we have $r\le2$. With two factors the degrees must be exactly $3a+1$ for their respective traces, giving the alternatives above or a factor of trace 5.

This leaves $A=d=5$ with $r\ge2$. Any remaining trace-zero factors together have degree at most 3 and contribute $L\ge0$ by (2) after removing zero roots, since each $x\ge-2/3$ and $H>4x$. For a positive trace $a$ the degree is at most $20-3(5-a)-1=3a+4$. The first three empty rows of the enumeration give
$$
 L\ge7,12,15\qquad\text{for }a=1,2,3,\ \text{respectively}.
$$
For $a=4$ the possible degrees are 13 to 16. Degree 13 gives $L\ge22$ by the fourth empty row. For degrees $14,15,16$ respectively each $x$ is at least $-1/3,-2/3,-1$, by the trace. Interpolation gives, respectively,
$$
 H>1.402-2.4(1/3-x),\qquad
 H>1.402-2.9(1/3-x),\qquad
 H>3.25x+0.315 .
$$
In each case summation gives $L>18$, so $L\ge20$ by parity. Every partition of 5 into two or more positive traces now costs at least 27 in total $L$, contradicting (1).

Thus every uniform example of order at most 20 requires a factor of degree at least 16. At order 21 with cap 15 we must have $d=6$ and the split $7+13$ or $10+10$. With cap 12 only the latter is possible.

### Locating the transition

In the $10+10$ case each factor has trace 3. By the final enumeration row, each has $c_2\ge13$ and costs $L\ge17$. They cannot both have $c_2\ge14$, since $19+19>36$. At least one factor must therefore be in the following exhaustive list, given by descending coefficients.

$$
\begin{array}{c|rrrrrrrrrrr}
 P&1&-3&13&-25&48&-57&58&-39&20&-6&1\\
 Q&1&-3&13&-25&51&-63&71&-52&30&-10&2\\
 R&1&-3&13&-25&51&-63&72&-53&32&-11&2
\end{array}
$$

The exact Hurwitz tests using (3) show that $P$ passes at $t=3.13319157512$ and fails at $3.13319157513$. Both $Q$ and $R$ fail at the lower test point. Each has a positive maximum root real part by the trace. Stability strictly requires $t$ smaller than the reciprocal of that maximum. This gives the asserted enclosure of $T$ and rules out the split $10+10$ at every $t\ge T$, including equality.

### Equitable partitions

The rational subspace of vectors constant on the $k$ cells is invariant under $-N$ by equitability and contains the uniform line. Hence $C$ is a product of rational monic polynomials of degrees $k-1$ and $n-k$, the latter induced by passing to the quotient by the cell-constant subspace. For $n\le20$ and $5\le k\le16$ both degrees are at most 15, impossible. For $n=21$ and $k=11$ both are 10, so the transition argument applies. These conclusions prove all lower assertions in the theorem.

## 4. Graphs and full-matrix certificates

### The new order-21 graph

Use vertices numbered 0 through 20. Bit $j$ of mask $i$ in `M21` in `run.py` is $N_{ij}$. Include every off-diagonal arc $j\to i$ for which this bit is zero. There are six missing incoming arcs at each vertex. Partition the vertices consecutively into cells of sizes
$$
 1,1,1,3,3,2,2,2,2,2,2.
$$
The program checks equitability directly. Every cell-to-cell incoming count is zero or one. Let $B$ be this matrix of counts. The program calculates, by Newton identities from the traces of all needed powers,
$$
 \det(XI+B)=(X+6)P(X),\qquad
 \det(XI+N)=(X+6)P(X)^2 .
$$
Thus the reduced characteristic polynomial is $P^2$ and strict stability holds exactly for $t<T$ in the legal range. In the search we first sought a quotient with the desired factor, then matched the second copy by choosing individual source vertices inside each cell. Only the final integer masks enter the proof.

For uniqueness of the partition, $P$ is irreducible over $\mathbb Q$. Indeed any splitting of either copy would contradict the factor classification for the verified order-21 graph at $t=3$. The fourth column of $(6I-N)P(-N)$ is nonzero by direct evaluation. On the quotient by the uniform line the operator $A$ induced by $-N$ therefore satisfies $P(A)\ne0$, since $6I-N$ kills the uniform line. By Cayley–Hamilton, $P(A)^2=0$.

Choose $v$ in the rational quotient space with $P(A)v\ne0$. Its monic annihilator divides $P^2$ but does not divide $P$, so it equals $P^2$. Hence $v,Av,\ldots,A^{19}v$ form a basis. Identifying this space with $\mathbb Q[X]/(P^2)$ via evaluation on $v$, the invariant subspaces are the ideals. There is exactly one proper nonzero ideal, generated by $P$. Thus there is exactly one proper invariant subspace strictly containing the uniform line upstairs. A partition is recovered from its cell-constant subspace by identifying coordinates equal on every vector of that space. This proves uniqueness.

For asymmetry, start with all vertices the same color. Twice refine each color using its previous color and the two multisets of colors of incoming and outgoing missing neighbors. The program checks all 21 colors are then distinct. Every automorphism preserves each color at each step, so fixes all vertices.

### Order 22 above the transition

We replay the order-22 construction from woud420-30. In `M22` use vertices $7a+i$ with $0\le i<7$ and $a$ modulo 3, plus vertex 21. Bit $h$ of entry $(i,j)$ means row $7a+i$ has missing source $7((a+h)\bmod3)+j$. Vertex 21 is an additional missing source for every row with $i=4$, and its own row reads all vertices of types 0 and 5. The program obtains row sum six and
$$
 \det(XI+N)=(X+6)(X^7-2X^6+8X^5-10X^4+14X^3-9X^2+5X-1)^3,
$$
giving a degree cap of seven. The full stability test at $33/10$ suffices for all legal $t\le33/10$ by the reduction in Section 1.

### Verification

Run `python3 -I run.py` with Python 3.12 and assertions enabled. Only the standard library is needed. In each case the program checks the missing graph is simple, loopless and has the required row sum. Both examples use drive one and full support. There are no off-support inequalities. A missing arc certifies that the support is a nonclique.

For order 21 use $\varepsilon=1/4$ with $t=3$ and $t=3.13319157512$. For order 22 use $\varepsilon=1/4$ and $t=33/10$. The program sets $\delta=(t-1)\varepsilon$, checks legality and builds the **entire** Jacobian $-I+W$ scaled by a positive common denominator. It solves the drive-one system on the uniform line and checks strict positivity and every equation by exact substitution. It computes the characteristic polynomial of the full scaled matrix from power traces and checks positivity of all leading Hurwitz determinants by fraction-free elimination with checked exact divisions. Positive scaling preserves stability, which also proves nonsingularity and hence uniqueness of the solution. All numerical certifications use unbounded integers or exact rationals.
