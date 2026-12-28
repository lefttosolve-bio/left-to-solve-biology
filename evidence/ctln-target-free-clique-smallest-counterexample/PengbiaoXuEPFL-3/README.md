# A sharp minimum, two spectra and the full symmetry group for uniform CTLN counterexamples with a derangement

**Catalog answer.** The interval $[1,1]$ answers [part (b)](https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample) only. A counterexample **exists** at $(\varepsilon,\delta)=(1/4,1/2)$. [PR 54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) already gave a nine-vertex witness. [PR 222](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/222) and [PR 138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138) report the corresponding minimum. The general conjecture was refuted by [Geneson](https://arxiv.org/abs/2607.21396).

**Additional theorem.** Impose two conditions on a stable nonclique support.

1. Its positive coordinates are all equal.
2. Its induced digraph has a derangement, meaning an automorphism moving every vertex. Its cycles may have different lengths.

Write $t=1+\delta/\varepsilon$ and restrict to legal parameters with $t\ge3$. Every such support has at least **24 vertices**. At order 24 its entire automorphism group is **cyclic of order three**. Each generator moves all 24 vertices, in eight triples. The matrix $N$ of missing arcs has row sum six, no reciprocal pair, and exactly two possible characteristic polynomials for $-N$ at standard parameters. They are $(X+6)X^2h(X)^3$, with

$$
\begin{aligned}
f(X)&=X^7-2X^6+8X^5-10X^4+14X^3-9X^2+5X-1,\\
g(X)&=X^7-2X^6+8X^5-10X^4+15X^3-10X^2+5X-1
\end{aligned}
$$

and $h=f$ or $g$. Let $T_h$ be the reciprocal of the largest real part among the roots of $h$.

| Legal parameter range | Realizable $h$ at order 24 | Minimum support size in this class |
|---|---|---|
| $3\le t<T_g$ | $f$ and $g$ | 24 |
| $T_g\le t<T_f$ | $f$ | 24 |
| $T_f\le t$ | none | at least 26 |

Here $T_g\approx3.07336910923929134647$ and $T_f\approx3.30472728467803835589$. We certify both thresholds to width $10^{-45}$. Strict stability fails at the corresponding endpoint. We give two explicit networks and prove exhaustiveness of the spectra. We do not count isomorphism classes or claim attainment at order 26.

The number 24 is specific to the two conditions above. The minimum with uniformity alone is left open here. This is a finite mathematical result under the strict stability and support conditions of the question.

**Prior work.** [woud420's PR 343](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/343) gives a 21-vertex uniform example with trivial automorphism group, a different 22-vertex example M22 with an order-three symmetry fixing a vertex, and sharp results under degree or equitable-partition restrictions. We use its M22 data, auxiliary polynomial table and several polynomial bounds, with the earlier sources credited there. The checker recomputes every bound it uses. The derangement argument combines a rational decomposition by orders of roots of unity, two Fourier estimates, determinant parity and a separate enumeration over the Eisenstein integers.

## 1. Spectral reduction and a 24-vertex witness

Restrict to the active support. A clique support cannot have an outside target, since the outside input there would equal $\varepsilon$ times the common positive activity. Thus a counterexample must have a missing arc in the support. Set $\theta=1$ by scaling and write

$$
s=1/\varepsilon-1,\qquad t=1+\delta/\varepsilon,\qquad
I-W=\varepsilon(I+tN+sJ).
$$

Here $N_{ij}$ is 1 for a missing arc $j\to i$ with $i\ne j$, and 0 otherwise. The matrix $J$ is all ones. Uniformity forces a common row sum $d\ge1$ of $N$, and the activity on all $n$ vertices is $(1+s)/(1+td+sn)$. The uniform line contributes a positive eigenvalue of $I-W$. On the quotient by this line, $J$ acts as zero. Strict stability is therefore equivalent to $\Re z<1/t$ for every root of

$$
C(X)=\det(XI+N)/(X+d).
$$

For the upper bound, take the seven triples of M22 and replace its single fixed vertex by three vertices. Denote positions by $(i,a)$ with $0\le i<7$ and $a$ modulo 3, and the last three by $u_a$. The array BASE gives missing sources in the seven triples. A set bit $b$ of entry $(i,j)$ means that $(i,a)$ reads the missing source $(j,a+b)$. In addition, $(4,a)$ has missing source $u_a$. Each $u_a$ has as missing sources all six vertices of types 0 and 5. Thus simultaneous increment of $a$ is a derangement. The row sum is six. The code prints masks in the order $7a+i$, followed by $21+a$ for the last three vertices.

At the standard weights all coordinates are $4/91$. There are no inactive inequalities. The program checks the full fixed-point equations and all 24 Hurwitz determinants of the characteristic polynomial of $4(-I+W)$. It also checks

$$
\det(XI+N)=(X+6)X^2 f(X)^3,\qquad
f=X^7-2X^6+8X^5-10X^4+14X^3-9X^2+5X-1.
$$

The leading Hurwitz determinants of $33^7 f((X+10)/33)$ are positive. This proves the required upper bound up to $t=33/10$ by the root test above. At the standard weights the scaled matrix $I+3N+3J$ is the identity modulo three, so every principal determinant and every principal determinant with one column replaced by ones is nonzero as well. The real parameter extension only uses the support conditions in the question.

## 2. Rational factors from a permutation

Assume a counterexample satisfying both restrictions has $n\le23$ and $t\ge3$. A single cycle of the automorphism would make $N$ circulant. A nonzero loopless circulant has a nonconstant Fourier eigenvalue with real part at most $-1/2$. Indeed the symmetric part has Rayleigh quotient at most $-1/2$ on a difference of unit vectors across an arc. Its eigenvalues on the orthogonal complement of the constants are the real parts of the nonconstant Fourier eigenvalues. This contradicts stability.

Let $\ell_1,\ldots,\ell_k\ge2$ be the cycle lengths, with $k\ge2$. The matrix $N$ commutes with the permutation. Each primitive $r$-th root of unity has an eigenspace of dimension $k_r=\#\{j:r\mid\ell_j\}$ for the permutation. The direct sum over roots of exact order $r$ is rational, being the kernel of its cyclotomic polynomial evaluated at the permutation. For $r=1$ also remove the uniform line. These spaces give monic rational factors of $C$, hence integer factors by Gauss's lemma, of degrees

$$
h_r=\varphi(r) k_r-\mathbf{1}_{r=1}.
$$

Only orders occurring in the permutation spectrum are used. For a factor $P$ of degree $h$, write its roots as $z=x+iy$ and put

$$
a=\sum x,\qquad L=\sum(y^2-x^2)=2c_2-a^2,\qquad
P(X)=X^h-aX^{h-1}+c_2X^{h-2}+\cdots .
$$

Take $c_2=0$ at degree one. Both $a,L$ are integers, $L\equiv a\bmod 2$, and $h>3a$. Row regularity gives $|z|\le d$. The zero diagonal and the trace of $N^2$ give

$$
\sum_r a_r=d,\qquad
\sum_r L_r=d^2-\operatorname{tr}(N^2)\le d^2 .
$$

In particular $d\le7$. Each reciprocal pair in $N$ costs two units of the last budget.

## 3. Bounds on the cost of a factor

### Auxiliary potential

We recheck the auxiliary data from PR 343. Use the polynomials and integer weights in AUX, and define

$$
H(x+iy)=y^2-x^2-10^{-6}\sum_f w_f\log|f(x+iy)|.
$$

For a factor with zero roots deleted, no auxiliary polynomial can share a root with it. Each is irreducible by reduction modulo the indicated prime and exhaustive testing of monic divisors through half its degree. Each except $X$ has a root with real part at least $1/3$ by the shifted Routh test. The product of $f$ over the remaining roots is a nonzero integer resultant. Consequently $L\ge\sum H$ on the nonzero roots.

Use the coordinate $u=1-3x$. The table gives strict lower bounds on $1000H$ on the entire indicated vertical lines.

| $u$ | 0 | 2 | 3 | 4 | 7 | 8 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|
| bound | 1402 | −180 | −1400 | −2930 | −8190 | −10210 | −14740 |

Linear interpolation is valid. Subtract the interpolating affine function from the harmonic potential on each strip. At its logarithmic singularities the difference tends to positive infinity. It also tends uniformly to positive infinity as $|y|$ grows. The minimum principle on a tall rectangle with small disks removed around singularities gives the result. The program checks the successive slopes are decreasing.

For $Y=y^2\ge64$ the absolute coefficient sums of the auxiliary polynomials give $|f|\le64(2Y)^{\deg f/2}$. The scaled weight and scaled degree-weight sums are at most three and six respectively. Hence $H\ge Y-9-3\log64-3\log(2Y)>2$, increasing in this lower bound. For $0\le Y\le64$ the code computes $9^{\deg f}|f|^2$ as an integer polynomial in $Y$. On each closed interval it uses interval Horner evaluation for an upper bound on each squared modulus and the lower endpoint for $Y$. Intervals that fail the test are bisected. For logarithms of positive rationals it extracts powers of two and uses the expansion $2\sum_{j\text{ odd}} v^j/j$ for $\log b$ where $1\le b\le2$ and $v=(b-1)/(b+1)$. The omitted tail starting at 21 is bounded by $18/(8\cdot21\cdot3^{21})<10^{-10}$. Ten downward roundings and the tail cost at most eleven units of $10^{-10}$. The sign of the extracted exponent determines which endpoint of the bracket for $\log 2$ to use.

### Summing the bounds

If $m$ nonzero roots remain, their $u$ values sum to $m-3a$. For a cap $u\le b$ the minimum sum of the concave interpolant is attained by filling as many entries with $b$ as possible, one with the remainder if needed, and the others with zero. This follows by moving mass between any two interior entries until one hits the boundary. The code rounds interpolated values down, uses strict inequality and integer parity, and minimizes over all possible $m$. An all-zero factor is allowed at trace zero.

For $d\le3$ apply this to $C$ with cap $1+3d$. The lower bounds on $L$ are respectively 5, 10 and 11, each exceeding $d^2$. For $d=4$, with at most 20 nonzero roots their total deficit is at most eight, and even cap ten gives $L\ge18$. With 21 or 22 nonzero roots, every Fourier factor has degree at most 20, checked for all the partitions below. There are therefore at least two or three factors with nonzero roots, respectively. For 22 nonzero roots we must have $n=23$. If the only permutation eigenvalue orders were $1$ and $r$, every cycle would have length $r$, since all cycle lengths exceed one and each length is itself an order. Moreover $r$ would be prime since all its divisors occur. This would partition 23 into two or more equal parts of size at least two, which is impossible. Thus there are at least three factors, each containing a nonzero root. Each nonempty group of nonzero roots has strictly positive integral deficit. Thus each individual deficit is at most eight. Again $L\ge18$.

### Additional integer polynomial bounds

For $5\le d\le7$ the total deficit $n-1-3d\le7$, so the table applies to every factor. We supplement it with the following lower bounds.

| trace $a$ | maximum degree | lower bound for $L$ |
|---:|---:|---:|
| 1 | 7 | 7 |
| 2 | 10 | 12 |
| 3 | 10 | 17 |
| 4 | 16 | 20 |

For the first three rows the program excludes every integer polynomial at the maximum degree with $c_2\le3,7,12$ respectively. For the fourth it excludes degree 13 with $c_2\le17$. Multiplication by powers of $X$ covers smaller degrees. For 14 to 16 nonzero roots at trace four, the interpolant gives $L>18$, hence $L\ge20$ by parity.

Here is the enumeration in integer_factors. For a degree $h$ monic polynomial put $Q(X)=3^hP((X+1)/3)$, with descending coefficients $q_j$. Then

$$
q_k=3^kc_k+\sum_{j<k}\binom{h-j}{k-j}3^jc_j .
$$

A real strictly Hurwitz polynomial with positive leading coefficient has positive coefficients by real factorization. This supplies a lower bound at each step. The upper bound at step two is given. At step three $q_3<q_1q_2$ by the second Hurwitz determinant. For subsequent steps the even and odd lists are coefficients of polynomials with only negative real zeros by the Hermite–Biehler theorem, or by the argument in Section 6 applied to $i^{-h}Q(iY)$. Newton's inequalities for the relevant list give

$$
q_k\le \frac{(b-j+1)(j-1)q_{k-2}^2}{(b-j+2)j q_{k-4}},
\qquad j=\lfloor k/2\rfloor,\quad b=\lfloor(h-(k\bmod 2))/2\rfloor .
$$

For a prefix ending at $k$, the derivative of order $h-k$ of $Q$ divided by $(h-k)!$ is already known. Its strict stability is necessary by Gauss–Lucas. Exact Routh elimination tests it, including the entire polynomial at the last step. All row rescalings are positive.

## 4. The finite orbit search

The program enumerates the 1,232 nondecreasing partitions of orders through 23 with all parts at least two and at least two parts. Each factor has positive integral deficit $h_r-3a_r$, and their sum is at most seven when $d\ge5$. A trace below $-1$ would consume at least seven units by itself, impossible with another factor. We therefore test all integers from $-1$ to $\lfloor(h_r-1)/3\rfloor$. Precisely 206 trace vectors pass the dimension and total trace tests, and 31 pass the cost bound. For each define its budget as $d^2$ minus the sum of the proved lower bounds on its costs.

If the only even orbits have length two, the trace $a_2$ is the number of such orbits having an internal missing arc, since their alternating lines pick up $-1$ apiece in $N$. Each costs a reciprocal pair, forcing $2a_2$ to fit the budget.

For an odd prime $p$ such that every orbit divisible by $p$ has length $p$, let $k$ be the number of those orbits. At $p$-th roots $\xi\ne1$ the trace of the $N$ block is a sum of monomials $\xi^b$ for the internal offsets $b$ of the $k$ orbits. There are exactly $a_p$ offsets in total, by summing over $\xi\ne1$. When $k=1$ and $a_p>0$, the circulant argument in Section 2 excludes the block. Otherwise set $h_b$ to the combined multiplicity of offsets $b,-b$ for $1\le b\le(p-1)/2$. Put $v(\xi)=k/3+\sum_b h_b\Re(\xi^b)$. Strict stability requires $v(\xi)>0$ for all $\xi\ne1$. Fourier orthogonality gives

$$
p\left(k^2/9+\tfrac12\sum_b h_b^2\right)-(k/3+a_p)^2
=\sum_{\xi\ne1} v(\xi)^2
\le\left((p-1)k/3-a_p\right)^2 .
$$

The smallest sum of integer squares for fixed total occurs at entries differing by at most one. Even with that relaxation, the only remaining cases are

| cycles | $d$ | $(r,a_r)$ | budget |
|---|---:|---|---:|
| $11,11$ | 5 | $(1,0),(11,5)$ | 2 |
| $2,3,3,3,3,3,3,3$ | 6 | $(1,2),(2,0),(3,4)$ | 4 |

## 5. Two cycles of length eleven

The inequality in Section 4 forces all five $h_b$ equal to one, since any imbalance gives sum of squares at least seven. Write the two-by-two Fourier matrix of $N$ as $\left(\begin{smallmatrix}A&B\\C&D\end{smallmatrix}\right)$, with entries sums of their offsets as monomials in $X$ modulo $X^{11}-1$. Set $F=(A-D)^2+4BC$.

At $X=1$ the block eigenvalues are 5 and 0, so $F(1)=25$. At nontrivial eleventh roots $\xi$, the real part of the trace is $-1/2$. Both real parts must exceed $-1/3$, hence writing $\sqrt{F(\xi)}=u+iv$ gives $|u|<1/6$ and

$$
(\Im F(\xi))^2=4u^2v^2 \le (1/36-\Re F(\xi))/9 .
$$

The constant coefficient of $(A-D)^2$ modulo $X^{11}-1$ is zero because the diagonal blocks have no zero offset and no pair of opposite offsets occurs. That of $4BC$ is nonnegative. Thus the sum of $\Re F$ on nontrivial roots is at least $-25$. The sum of squared imaginary parts is at most $(25+10/36)/9<11/2$.

For integer coefficients $f_j$ of $F$ modulo $X^{11}-1$, Parseval gives this same sum as $(11/4)\sum_j(f_j-f_{-j})^2$. Any asymmetry costs at least $11/2$, so $F$ is symmetric. But modulo two, $F=(A+D)^2$. Squaring doubles all offsets, permuting the five opposite pairs. With one occurrence in each pair this cannot be symmetric.

## 6. One pair and seven triples

The alternating line of the pair has zero trace. Thus $N$ has no internal arc on that pair, so both directions are present in the original graph. Rows from another orbit read either both members of the pair or neither because 2 and 3 are coprime. The two rows within the pair are identical. In the order-one quotient $B$ on eight orbit values, the pair column is even and all row sums are six. Modulo two the corresponding unit vector and the all-ones vector are independent kernel vectors. Thus $4\mid\det B$, also seen by adding the other columns to any column distinct from the pair column, leaving two even columns.

Write $\det(XI+B)=(X+6)P(X)$ with $P$ monic integral of degree seven and trace two. The pair factor costs zero. The triple factor costs at least 20, so $12\le L(P)\le16$ and $8\le c_2(P)\le10$. The checker enumerates 53 possible $P$, of which 2, 18 and 33 have $c_2=8,9,10$ respectively. Both at 8 have odd constant term, impossible since $4\mid6P(0)$.

Every reciprocal pair involving a triple has orbit size at least three. With budget four there is no such pair. Thus $\operatorname{tr}N^2=0$, and the triple factor has cost $36-L(P)$, either 20 or 22.

Let $\omega=(-1+i\sqrt3)/2$. On the $\omega$ eigenspace of the permutation, the $N$ block is a seven-by-seven matrix $T$ over $\mathbb Z[\omega]$, since entries are sums of powers of $\omega$. Put $R(X)=\det(XI+T)$. The other Fourier factor is its complex conjugate. The coefficient $c_1$ of $R$ is a sum of four terms from $\{\omega,\overline\omega\}$ since $a_3=4$. Thus $c_1=-2+ih\sqrt3$ where, up to conjugation, $h=0,1,2$. For coefficients $c_j=(A_j+i\sqrt3 B_j)/2$ with $A_j,B_j$ integers of equal parity, the cost $\ell$ of both conjugate blocks satisfies

$$
\ell=2\Re(2c_2-c_1^2),\qquad A_2=4-3h^2+\ell/2.
$$

Each root $z=x+iy$ of $R$ has $0<x<1/3$ since the real parts sum to two. Hence $\sum |z|^2=\ell/2+2\sum x^2\le37/3$. Maclaurin's inequalities on the absolute root values, followed by the quadratic mean bound, yield

$$
|A_j|, |B_j|\le2|c_j|\le 2\binom7j(37/21)^{j/2}.
$$

The code tests these integer ranges with a derivative filter. Write

$$
2\,3^7 i^{-7} R((1+i\sqrt3 Y)/3)=\sqrt3\,E(Y)-i\,O(Y).
$$

The polynomials $E,O$ have real integer coefficients, degrees 7 and 6 and leading coefficient 54. The left side has all roots in the upper half-plane. For a polynomial of degree $k$ with real positive leading coefficient and roots strictly in the upper half-plane, the continuous argument on the real axis increases strictly from $-k\pi$ to zero. Indeed each root contributes $\Im z/|Y-z|^2$ to the derivative. The real and imaginary parts therefore have simple strictly alternating roots, with a root of the real part first and last. The same applies to all derivatives by Gauss–Lucas. In Section 3 the parity of the real and imaginary parts of $i^{-h}Q(iY)$ gives opposite pairs of real roots and a possible zero, so the associated coefficient lists have only negative roots after the change of variable $-Y^2$.

At step $j$, the derivatives of order $7-j$ of $E,O$ divided by $(7-j)!$ are known through their constant terms once $A_j,B_j$ are chosen. The routine interlace checks strict alternation using signed Euclidean remainders. For positive leading coefficients and interlacing polynomials $p,q$ of consecutive degrees, $-\operatorname{rem}(p,q)$ has positive leading coefficient, degree one less than $q$ and roots strictly between the roots of $q$, by evaluation at those roots. This necessary condition iterates. We also check each polynomial against its own derivative by Rolle's theorem. All multipliers clearing denominators are positive. The surviving prefix counts are

| $\ell$ | $j=2$ | 3 | 4 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 3 | 92 | 757 | 885 | 96 | 0 |
| 22 | 4 | 83 | 500 | 413 | 27 | 0 |

Neither block can occur. This rules out the last partition and proves the lower bound.

## 7. The 24-vertex orbit search

Keep the notation of Sections 1 to 4. The single-orbit obstruction still applies. At order 24 the total degree of the rational factors is 23. Their positive integer deficits sum to $23-3d$, so $d\le7$. For $d\le3$ the potential argument on all 23 roots with cap $1+3d$ again gives lower costs strictly exceeding $d^2$.

For $4\le d\le7$ the total deficit is at most 11. There are at least two rational blocks. Consequently **each block** has deficit at most ten, even if $d=4$. Deleting zero roots only decreases that deficit. Use the potential table on each block, with the improvements of Section 3. Extend the trace-three bound of 17 to degree 11 by the same integer enumeration, which now gives no polynomial of degree 11, trace three and $c_2\le12$.

Each block has $-3\le a_r\le\lfloor(h_r-1)/3\rfloor$. Enumerating all 319 partitions as before gives 1,176 trace vectors with sum at least four. Apply the cost and Section 4 filters. The following seven exceptions and five rows on eight triples remain. The orders in the trace column are the divisors of the cycle lengths in increasing order, starting with one. The budget is $d^2$ minus the sum of the lower costs. It bounds $\operatorname{tr}(N^2)$ from above.

| Cycle lengths, using exponents for multiplicity | $d$ | Traces | Budget |
|---|---:|---|---:|
| $2^{10},4$ | 6 | $3,3,0$ | 2 |
| $2^8,4^2$ | 6 | $2,3,1$ | 0 |
| $2^4,4^4$ | 6 | $2,2,2$ | 0 |
| $2^3,3^4,6$ | 6 | $2,1,3,0$ | 0 |
| $2^2,4^5$ | 6 | $1,2,3$ | 0 |
| $2,11,11$ | 5 | $0,0,5$ | 2 |
| $2,22$ | 6 | $0,0,3,3$ | 2 |

Only internal offsets on an orbit can contribute to these traces. For the first row at most one length-two orbit can have an internal missing pair. In a length-four orbit offset two alone costs four and both odd offsets together cost eight. Thus at most one odd offset there can contribute to the alternating eigenline. This gives $a_2\le2$, a contradiction. In rows two, three and five there are no reciprocal pairs. The contribution of either odd offset to the sum over primitive fourth roots vanishes, forcing $a_4=0$, another contradiction.

In the fourth row no length-two orbit contributes to $a_2$ and the length-six orbit cannot use offset three. For offsets one and five the contributions to $(a_2,a_6)$ are $(1,-1)$, and for offsets two and four they are $(-1,1)$. Hence $a_2+a_6=0$. Finally, for either of the last two rows, the square of the permutation fixes each vertex of the length-two orbit and has only length-eleven orbits outside. That vertex reads zero or at least eleven missing sources from outside, inconsistent with its row sum even allowing the other vertex inside.

The permutation therefore has eight orbits of length three. Let $B$ be the matrix of $N$ on orbit-constant vectors in the basis of orbit indicators. Let $P$ and $R$ be defined by
$$
 \det(XI+B)=(X+d)P(X),\qquad R(X)=\det(XI+N|_{\omega}),\qquad
 \omega=(-1+i\sqrt3)/2,
$$
where the last restriction is to a primitive Fourier space. The factors of $C$ are $P$ of degree seven and $R\overline R$ of degree sixteen. Put $a=a_1$, $\tau=a_3$ and $\ell=L(R\overline R)$. The remaining rows are

| $d$ | $a$ | $\tau$ | Lower bound on $L(P)$ | Lower bound on $\ell$ | Budget |
|---:|---:|---:|---:|---:|---:|
| 5 | 0 | 5 | 0 | 23 | 2 |
| 6 | 1 | 5 | 7 | 23 | 6 |
| 5 | 2 | 3 | 12 | 13 | 0 |
| 6 | 2 | 4 | 12 | 20 | 4 |
| 7 | 2 | 5 | 12 | 23 | 14 |

Every reciprocal pair in $N$ has an orbit of size three, so the trace of $N^2$ is a multiple of six. In particular, the fourth row permits no reciprocal pair.

## 8. Classification of the Fourier blocks

The coefficients of $R$ belong to the Eisenstein integers. Write $c_j=(A_j+i\sqrt3 B_j)/2$ in descending degree with $A_j,B_j$ integers of the same parity. Each internal offset one or two contributes $-1/2\pm i\sqrt3/2$ to $c_1$. There are $\tau$ such offsets by the order-three trace, so $A_1=-\tau$. Up to conjugation $0\le B_1\le\tau$ and $B_1\equiv\tau\bmod2$. The identity $\ell=2\Re(2c_2-c_1^2)$ yields
$$
 A_2=(2\ell+\tau^2-3B_1^2)/4 .
$$

Reduction modulo $1-\omega$ sends each offset multiplier to one and the coefficient ring to $\mathbb F_3$. Thus $R$ reduces to $(X+d)P$. As $i\sqrt3=1+2\omega$ vanishes in this quotient, $A_j$ is twice the corresponding coefficient of $(X+d)P$ modulo three. The search can retain all $P$ consistent with a prefix together.

For the roots $z$ of $R$, the real parts $x$ are less than $1/3$ and sum to $\tau/2$. Concentrating their deficit from $1/3$ on one root maximizes the sum of squares. Hence

$$
\sum x^2\le 7/9+(\tau/2-7/3)^2,\qquad
\frac18\sum|z|^2=\frac18\left(\ell/2+2\sum x^2\right)
\le M=\frac{9\ell+28+(3\tau-14)^2}{144}.
$$

By the triangle inequality, Maclaurin's inequality on the magnitudes and the quadratic mean bound, both $|A_j|$ and $|B_j|$ are at most $2\binom8j M^{j/2}$. The checker uses the exact integer floor.

### Interlacing and a faster interval test

As in Section 6, expand
$$
 2\cdot3^8 R((1+i\sqrt3 Y)/3)=E(Y)-i\sqrt3 O(Y).
$$
The leading coefficients of $E,O$, of degrees eight and seven, are $162$ and $27(16-3\tau)$, respectively. Both are positive. At depth $k$ use derivatives of order $8-k$ divided by $(8-k)!$. Each new pair $A_k,B_k$ specifies just the two new constant terms. The transformed polynomial has roots in the open upper half-plane. Thus each real polynomial must interlace its derivative and the two real polynomials must strictly alternate.

The routine centered shortens the search for each constant term. Suppose $p(Y)=aY^m+bY^{m-1}+cY^{m-2}+\cdots$ with $m\ge3$ and $a>0$ has simple real roots. Their mean is $\mu=-b/(ma)$ and their variance is $V/(ma)^2$ with $V=(m-1)b^2-2mac>0$. Bounding the product of the distances to the mean by their root mean square raised to the power $m$ gives
$$
 \left|(ma)^m p(\mu)\right|\le a\,V^{m/2}.
$$
The left side is the absolute value of an integral affine function of the candidate coefficient. Taking an integer square root gives a necessary interval. No approximation of a root is used.

### Exhaustion

First take $\tau=5$ and $\ell\le31$. The costs have the parity of the traces, so the only costs to test are $23,25,27,29,31$. Even dropping the congruence with $P$ entirely leaves no solution. In particular this eliminates the first two rows, since $25-0=25$ and $36-7=29$.

For $d=7$ the remaining costs are $33,35,37$. Since $L(P)\ge12$, the trace of $N^2$ is at most $49-33-12=4$. Being divisible by six, it is zero. For $d=5,\tau=3$ or $d=6,\tau=4$ the budget already forces zero. In each remaining case $a=2$, so
$$
 2c_2(P)-4=L(P)=d^2-\ell .
$$
For $d=5$ this gives $\ell=13$ and $c_2(P)=8$. For $d=6$ it gives $\ell=20,22,24$ and $c_2(P)=10,9,8$ respectively. The same three $c_2$ values occur for $d=7$. Thus the list of 53 polynomials from Section 3 is sufficient in all three cases.

Here are the surviving coefficient-prefix counts. Conjugates have been identified at the first coefficient, and each prefix is counted once even if compatible with several $P$. The dash means the congruence was omitted.

| $d$ | $\tau$ | $\ell$ | $k=2$ | 3 | 4 | 5 | 6 | 7 | 8 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| – | 5 | 23 | 2 | 30 | 119 | 138 | 22 | 0 | 0 |
| – | 5 | 25 | 2 | 40 | 416 | 1157 | 408 | 2 | 0 |
| – | 5 | 27 | 2 | 53 | 405 | 567 | 36 | 0 | 0 |
| – | 5 | 29 | 2 | 62 | 1095 | 4513 | 1923 | 21 | 0 |
| – | 5 | 31 | 2 | 80 | 1040 | 3976 | 852 | 6 | 0 |
| 5 | 3 | 13 | 7 | 100 | 644 | 285 | 7 | 0 | 0 |
| 6 | 4 | 20 | 7 | 237 | 2999 | 6790 | 2748 | 36 | 0 |
| 6 | 4 | 22 | 7 | 167 | 3692 | 12049 | 3793 | 40 | 0 |
| 6 | 4 | 24 | 8 | 210 | 4492 | 12147 | 4884 | 96 | 2 |
| 7 | 5 | 33 | 2 | 60 | 638 | 1438 | 74 | 0 | 0 |
| 7 | 5 | 35 | 2 | 38 | 868 | 568 | 131 | 0 | 0 |
| 7 | 5 | 37 | 2 | 47 | 771 | 146 | 7 | 0 | 0 |

The only surviving pairs $(P,R)$ are **$(f,Xf)$ and $(g,Xg)$**. In both cases $d=6$, with no reciprocal missing pair, and $\det(XI+N)=(X+6)X^2P^3$.

## 9. Realization and sharp cutoffs

The first network is in Section 1. For the second take vertices $(i,a)$ with $0\le i<8$ and $a$ modulo three. Entry $(i,j)$ in the following array, called SECOND in the program, has bit $b$ set exactly when the arc from $(j,a+b)$ to $(i,a)$ is missing for every $a$. As throughout, there are no self-loops and the missing matrix has zero diagonal.

~~~
4 0 0 1 1 7 0 0
0 4 6 1 4 0 2 0
4 0 2 4 0 6 1 0
0 4 0 2 6 6 0 0
6 0 6 0 0 0 1 1
0 7 1 0 0 0 6 0
2 1 2 4 4 1 0 0
6 1 5 0 0 0 2 0
~~~

As in the first network, simultaneous rotation is a derangement, the missing row sum is six, and the standard fixed point has all coordinates $4/91$. We check all 24 leading Hurwitz determinants at the standard weights, and compute the full characteristic polynomial of $-N$ by Newton identities. This yields the $g$ spectrum.

For either $h$, the sum of the real parts of its roots is two, so the largest real part is positive. At positive rational $t=A/B$, the inequality $t<T_h$ is exactly strict Hurwitz stability of $A^7 h((X+B)/A)$. The integer tests give
$$
 L_h/10^{45}<T_h\le (L_h+1)/10^{45}
$$
with

~~~
Lf = 3304727284678038355885812834461068784962503863
Lg = 3073369109239291346466925678069310334578317010
~~~

At $t=T_h$ a root has real part exactly $1/t$ and strict stability fails. For each $h$ the entire legal range $3\le t<T_h$ is attained by its graph by Section 1. This proves the table in the introduction, including the endpoint conventions.

## 10. The whole automorphism group

The restriction on an arbitrary derangement can be strengthened. Let $G$ be the automorphism group of the induced graph and fix the derangement $\sigma$ from the hypothesis. We prove $G=\langle\sigma\rangle$.

The polynomials $f,g$ are irreducible over $\mathbb Q$. The program excludes every monic divisor through degree three modulo 19 and 7 respectively. Write $h$ for the one in the spectrum. The three Fourier restrictions of $-N$ have characteristic polynomials $(X+6)h$, $Xh$, $Xh$. Each is square-free, so $-N$ is diagonalizable over $\mathbb C$. Take a real root $\alpha$ of the odd-degree polynomial $h$. Its eigenspace $V$ is three-dimensional over $F=\mathbb Q(\alpha)\subset\mathbb R$. Every graph automorphism commutes with $N$ and acts on $V$.

**Faithfulness.** The kernel $K$ of this action fixes pointwise the seven conjugate eigenspaces, since its permutation matrices are rational and we can apply each embedding of $F$ to an eigenbasis. It also fixes the constant line. Its fixed subspace thus has dimension at least 22. In a permutation action this dimension is the number of orbits, so the sum of the orbit sizes minus one per orbit is at most two.

If $K$ is nontrivial it has at most two nonsingleton orbits. Normality makes $\sigma$ permute these orbits. Its order is three, so it preserves each individually. Since $\sigma$ has only 3-cycles, there must be a single nonsingleton orbit, consisting of one of its triples. Every outside vertex is fixed by $K$, and consequently the rows on this triple agree off the triple, as do the columns. Within the triple, rotation and the absence of reciprocal missing pairs allow either no missing arc or a directed missing cycle. The cycle would give the factor $X^2-X+1$ of $\det(XI+N)$ on the invariant space of zero-sum vectors supported there, contradicting the spectrum.

Hence the diagonal entry of the orbit matrix $B$ at this triple is zero. All entries in its corresponding column are multiples of three, since an outside vertex reads the whole triple or none. For the row, each outside triple contributes either zero or three as well, by equality of the three rows off the triple and simultaneous rotation. Each nonzero determinant term uses different entries from that row and column. Consequently $9\mid\det B$, impossible because $\det B=6h(0)=-6$. This proves faithfulness.

**Orders of elements.** An involution has a rational negative eigenspace spanned by differences across its transposed pairs. The trace of $-N$ on it is zero. Indeed the two missing entries between transposed vertices must be equal and thus both zero, and the diagonal entries vanish. The characteristic polynomial of the restriction divides $(X+6)X^2h^3$. The factor $X+6$ occurs only on the constant line. As $h$ has trace two, zero trace forces the polynomial of the restriction to be a power of $X$. Thus the involution acts trivially on $V$, a contradiction.

If an element has prime order $r\ge5$ or order nine, its faithful action on $V$ has a primitive $r$-th root of unity as an eigenvalue, taking $r=9$ in the latter case. The possible primes are at most 23 because there are only 24 vertices. For each such $r$, the cyclotomic degree $\varphi(r)$ exceeds three and is coprime to $[F:\mathbb Q]=7$. By the tower law the degree over $F$ is still $\varphi(r)$, impossible in dimension three.

By Cauchy's theorem $G$ is a 3-group. A group of order at least nine of this type has a subgroup of order nine, necessarily $C_3^2$ since order-nine elements were excluded. A real representation of $C_3^2$ of dimension three cannot be faithful. After complexification it is a sum of characters, and the nonreal ones occur in conjugate pairs, so at most one such pair occurs. Every real character is trivial and the pair has a common nontrivial kernel. This excludes the subgroup and proves the assertion.

## 11. There is a gap at order 25

Suppose there were such a support of order 25 at $t\ge T_f$. In particular $t>33/10$. We first work with the weaker inequality $t\ge33/10$.

### A sharper cost estimate

The single-cycle argument still applies. For $d\le3$ the Section 3 bounds with at most 24 nonzero roots still give 5, 10 and 11. Every root now satisfies $u=1-3x>1/11$. For $m$ nonzero roots with trace $a$ we need $10m>33a$. Write $J$ for the concave piecewise linear interpolant of the integer lower bounds on $1000H$. By the same extremal argument as before,
$$
 1000 L>(m-1)J(1/11)+J\big(m-3a-(m-1)/11\big)
$$
provided the last argument does not exceed ten. For $d=4$ on the whole quotient this last argument is at most $109/11$ at $m=24$. Taking the minimum over $m$ gives $L\ge18$, impossible. In loss33 both interpolations are rounded down before applying strictness and parity. The all-zero case with cost zero is included when the trace is zero.

For $5\le d\le7$ the total deficit is at most nine and each block has deficit at most eight. Hence the interpolation is valid in every block. Apply the additional Section 3 bounds, extended to trace three and degree eleven in Section 7. For trace three and degree at most ten at the improved parameter use $L\ge19$. Indeed, in degree ten the enumeration with $c_2\le13$ leaves just three polynomials under the old bound $x<1/3$ and all fail the shift to $x<10/33$. Padding by powers of $X$ covers smaller degrees.

Enumerate traces from $-2$ through $\lfloor(10h_r-1)/33\rfloor$, since $h_r-3a_r\le8$. Out of 382 partitions and 448 trace vectors of total at least five, the budgets and Section 4 filters leave the following rows.

| Cycles | $d$ | Traces in increasing order of $r$ | Budget |
|---|---:|---|---:|
| $2^3,3,4^4$ | 6 | $2,2,0,2$ | 0 |
| $2^2,3^7$ | 5 | $1,0,4$ | 0 |
| $2^2,3^7$ | 6 | $2,0,4$ | 4 |
| $3^7,4$ | 6 | $2,0,4,0$ | 4 |
| $3,11,11$ | 5 | $0,0,5$ | 2 |
| $5^5$ | 5 | $-1,6$ | 0 |
| $5^5$ | 5 | $0,5$ | 2 |
| $5^5$ | 6 | $0,6$ | 8 |
| $5^5$ | 6 | $1,5$ | 6 |
| $5^5$ | 7 | $1,6$ | 14 |

The first row is excluded by $a_4=0$ exactly as in Section 7. In the fifth row the cube of the permutation fixes each vertex in the triple and is transitive on each orbit of length eleven. The missing row sum cannot be five.

In the three rows with seven triples, the order-three factor again has degree fourteen and trace four. Its cost is at least 20. Section 6 excluded 20 and 22 using only the dimension, trace, cubic Fourier form and root bound. Those tests apply unchanged, so the cost is at least 24. All trace-zero blocks here have nonnegative lower cost by the table. For $d=5$ this is impossible since the orbit-constant quotient alone costs at least five. For $d=6$ that quotient has degree seven or eight, trace two and cost at most 12. Thus $c_2\le8$. The only surviving polynomial with $x<10/33$ is $f$ in degree seven or $Xf$ in degree eight. Both require $t<T_f$, a contradiction.

### Five orbits of length five

Let $A(Z)$ be the five by five matrix representing $-N$ by orbit offsets. Its entries are negatives of sums of distinct $Z^j$ with $0\le j<5$. Let $h_j$ count occurrences of internal offset $j$ over the five diagonal entries, with $h_0=0$. Write $\zeta=\exp(2\pi i/5)$ and $A_k=A(\zeta^k)$. The trace $a_5$ on the rational block is $\sum_j h_j$. Put $u=h_1+h_4$ and $v=h_2+h_3$. The two real parts of $\operatorname{tr} A_k$ for $k=1,2$ are
$$
 (u+v)/4\ \pm\ \sqrt5\,(u-v)/4 .
$$
Each must be below $50/33$. If $u+v=5$ their maximum is at least $(5+\sqrt5)/4$, impossible. If $u+v=6$, necessarily $u=v=3$.

For the latter case write the five eigenvalues of each $A_k$ as $x+iy$, with multiplicities. Each block has $\sum x=3/2$ and $x<10/33=3/10+1/330$. Concentrating the entire deficit in one entry gives $\sum (x-3/10)^2\le20/330^2$ per block. The combined sum of $x^2$ over the two representatives is below one. The total cost on the four primitive spaces is at most 42 by subtracting the orbit-constant lower cost from $d^2$. By conjugation the sum of $y^2$ over the two representatives is therefore less than 22. Put
$$
 D_k=\Im\big(\operatorname{tr}(A_k^2)-(3/5)\operatorname{tr}A_k\big)
     =2\sum(x-3/10)y .
$$
Cauchy–Schwarz gives $D_1^2+D_2^2<80\cdot22/330^2<1/10$.

On the other hand write $\operatorname{tr}(A(Z)^2)=\sum_{j=0}^4 s_j Z^j$ modulo $Z^5-1$, with all $s_j$ integers. Then
$$
 D_k=b_1\sin(2\pi k/5)+b_2\sin(4\pi k/5),\qquad
 b_j=s_j-s_{5-j}+(3/5)(h_j-h_{5-j}).
$$
Since both offset-pair totals equal three, both differences belong to $\{-3,-1,1,3\}$. It follows that $|b_1|,|b_2|\ge1/5$. Orthogonality of the two sine columns gives $D_1^2+D_2^2=(5/4)(b_1^2+b_2^2)\ge1/10$. This final contradiction excludes order 25 throughout $t\ge T_f$.

## Reproduction and arithmetic

Run the single file with Python 3.12 in isolated mode using the standard library. It reads no files or network data. All final checks use integers, with explicit rational enclosures for the logarithms. Bit masks, polynomial tests, modular divisibility checks and Hurwitz minors incur no rounding. The positive witness alone proves the exact catalog interval. The lower bound and the spectral classification for the restricted class additionally use the arguments above and the finite checks in the program.
