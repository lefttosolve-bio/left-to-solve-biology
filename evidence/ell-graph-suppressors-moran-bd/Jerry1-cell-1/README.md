# Two sharp quadratic bounds for selection on balanced ℓ-graphs

In the Birth–death Moran model with one uniformly placed mutant, the finite certificate covers **every even order from 6 through 1,048,576** and every real fitness $r>1$. It gives an exact fixation function at each order as two indexed polynomial sums and verifies the sign using nonnegative coefficients. The interval `["1048576","1048576"]` specifies the end of this replay. The resulting bound is $N_{\max}\ge1{,}048{,}576$.

The new comparison argument gives **both** sharp quadratics proposed in [panzxf2, PR #1444, Part II](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1444), where the pair was checked through order 30. The first ingredient is a harmonic extension on the first three mutant layers. The second is a quintic polynomial with a product correction that controls the drift in the reverse direction. They give common symbolic certificates for all larger sizes. This is a computer-assisted argument for review under the certified contract. There is no Lean submission or claim about treatment.

## Result

Put $N=2n+2$ with $n\ge2$, $m=n+1$, $s=r-1>0$, $R=r^{N-1}$ and $S=\sum_{j=0}^{N-1}r^j$. Let $\Phi$ be uniform singleton fixation on $\ell_N$, and define

$$
\Delta=R/S-\Phi,\qquad F=\frac{R(S-N)}{S^2\Delta}.
$$

The bounds are

$$
\boxed{\displaystyle
0<\frac{R(S-N)}{S^2P_+}<\Delta<\frac{R(S-N)}{S^2P_-}}
\qquad \text{or equivalently}\qquad
P_-<F<P_+.
$$

Use the endpoint coefficients $F=K+Ls+C_2s^2+O(s^3)$ at zero and $F=Ms^2+Ts+O(1)$ at infinity. Then

$$
P_-=K+Ls+\min(C_2,M)s^2,\qquad P_+=K+\max(L,T)s+Ms^2.
$$

These choices are sharp. Fixing $K,L$ in a lower quadratic forces its quadratic coefficient to be at most $C_2$ at zero and at most $M$ at infinity. Fixing $K,M$ in an upper quadratic forces its linear coefficient to be at least $L$ at zero and at least $T$ at infinity.

In explicit form,

$$
K=\frac{(2n+1)(3n^3+22n^2+51n+20)}{6(n-1)^2},\qquad
M=\frac{4n(n+1)^2(4n^2+n-1)}{3(n-1)^3}.
$$

For $L$ take the ratio of the two ascending coefficient lists `LNUM` and `LDEN` in `run.py` evaluated at $n$. Use

$$
T=\frac{4n\,p(n)}{9(n-1)^5(2n-1)^2(3n+1)(3n+2)(6n^2+n-3)}
$$

where the coefficients of $p$ in ascending powers are

```text
78, -183, -1093, 2468, 5091, -11140, -12177,
24256, 19703, -24721, -22482, 1224, 2592.
```

For $n=2,3$ the upper slope is $L=1495481/8425,\ 595854311/4385907$ respectively. For $n\ge4$ it is $T$. The quadratic coefficient of $P_-$ is $C_2$ for $2\le n\le8$, computed by exact series division in section 6, and $M$ for $n\ge9$. Sections 2 through 4 prove suppression and the upper bound for $n\ge5$, and section 5 proves the lower bound for $n\ge9$. Section 6 handles all smaller cases.

## 1. Exact fixation polynomials

Each half of a clique of $2n$ vertices has a tip adjacent to every vertex in that half. The tips are adjacent. Use states $z=(i,j,a,b)$ consisting of the two mutant counts in the clique halves and the two mutant tip indicators. Let $k=i+j+a+b$. Scale one-step rates by total fitness times $2n(n+1)$ and discard holding events. The parent weight per discordant edge, before fitness, is $n+1$ in the clique and $2n$ at a tip. The rates to increase or decrease coordinate $q$ are $rU_q,D_q$ with

| $q$ | $U_q$ | $D_q$ |
|---|---|---|
| $i$ | $(n-i)((n+1)(i+j)+2na)$ | $i((n+1)(2n-i-j)+2n(1-a))$ |
| $a$ | $(1-a)((n+1)i+2nb)$ | $a((n+1)(n-i)+2n(1-b))$ |

Exchange $(i,a)$ and $(j,b)$ for the other two rows. Summed rates to each destination orbit are invariant under within-half permutations and simultaneous exchange of the halves and tips. Equal destinations retain all their multiplicities.

Let $\mathcal L$ sum the rates times the corresponding increments. The fixation probability $f$ is harmonic with boundary values zero and one. Every mixed state has a positive-rate path to each boundary by connectedness. Hence absorption occurs almost surely and the solution is unique. If a function with the same boundary values has nonpositive drift, it bounds $f$ from above. Otherwise a negative minimum of the difference would propagate to a boundary.

### Random access to the two sums

Give each half code $2i+a$ or $2j+b$. Sort the two codes as $x\ge y$ and use rank $x(x+1)/2+y$. The two roots have ranks $0$ and $e=N(N+1)/2-1$. The transient ranks are $1,\ldots,h$ with $h=e-1$. The singleton weights are $w_1=1$ for a tip and $w_3=n$ for the core. The total is $m$.

For every word $u\in\{0,\ldots,7\}^h$, select the outgoing slot $u_{i-1}$ at rank $i$. Bits 2, 1, 0 select the half, core versus tip target, and loss versus gain. `ell_arc` returns the destination, integer coefficient and exponent of $r$. Drop any word selecting an empty slot or containing a cycle. Each remaining word is a directed forest rooted at the two absorbing states. Write $c_u$ for the product of integer coefficients, $d_u$ for the number of gains, and $b_u$ for the sum of the singleton weights whose paths end at fixation. Then the exact rational function is

$$
\Phi(r)=\frac{\sum_u b_uc_u r^{d_u}}{m\sum_u c_u r^{d_u}}.
$$

`forest_term` specifies any summand without storing a transition matrix. `--function N` returns its index set and weights, and also gives expanded coefficients in $s$ of an equivalent quotient for even orders 6 through 18. The high-order sums are given in indexed form. Their explicit expansion would require an impractical number of terms.

To verify the formula, let $H$ be the transient outgoing Laplacian (positive diagonal) and $b_*$ the column of rates to fixation. Expand $\det H$ by row multilinearity. Selecting an outgoing edge leaves a difference of unit vectors with root columns deleted. A directed cycle makes the rows dependent. For a forest, sorting by distance to the roots gives determinant one after removing the weights. Replacing one column by $b_*$ preserves cycle cancellation and gives an extra indicator for whether the corresponding state reaches fixation, by substitution along the paths. Cramer's rule and averaging now give the displayed formula. Choosing only losses or only gains gives forests of degree zero and $h$, so the denominator is positive and has degree exactly $h$.

## 2. A certificate of the sign for all $n\ge5$

Use $X=n/5-1$. For sections 2 through 4 take $P=P_+$ and write $B_z$ for the polynomial witness. Its 658 integer entries are stored as `WITNESS` in `run.py`. Write

$$
\begin{aligned}
B_z={}&n^4(n+3)V+s n^3(n-1)V(X,0)(i+j-n(a+b))\\
 &+ n^3 W((n+1)(i+j)+2n(a+b))\\
 &+\sum n^{4-u-v}P_{uvef}(i^u j^v a^e b^f+j^u i^v b^e a^f).
\end{aligned}
$$

The 22 keys $(u,v,e,f)$ are in lexicographic order, with nonnegative entries, $e,f\le1$, total degree 1 through 4, and $(u,v,e,f)\le(v,u,f,e)$ lexicographically. For each power $\ell=0,\ldots,6$ of $X$, read the following coefficients.

1. If $\ell<6$, read three entries in the order $[s^0]V,[s^1]W,[s^1]V$. The constant term in $W$ is zero.
2. For each $j=2,\ldots,5$, read $[s^j]V$ if $\ell<6$, then $[s^j]P_{uvef}$ for all 22 keys.

Every coefficient above refers to $X^\ell$. Others are zero. Set $C=B_0$, $E=B_N-C$, $A=nB_{\rm core}+B_{\rm tip}-mC$, where the last two subscripts denote singleton states. Define

$$
J_z=\sum_q \left[U_q(B_{z+e_q}-rB_z)+D_q(r B_{z-e_q}-B_z)\right],\qquad
Z=sSC-E.
$$

The verifier proves coefficientwise nonnegativity in $s$ at every admissible state for

$$
J_z,\quad C,\quad A,\quad 2A-E,\quad NsC-E,
$$

with $C(0)>0$, $[s]A>0$ and $[s](NsC-E)>0$. In particular $Z=(NsC-E)+s(S-N)C>0$.

For fixed tips, $J_z$ has total degree at most five in $(i,j)$. Differences in a core count reduce the quartic degree by one, and the ordinary rates have degree at most two. Tip rates are linear. For the part proportional to $s$, write $D_q B_{z-e_q}-U_q B_z=D_q(B_{z-e_q}-B_z)+(D_q-U_q) B_z$. Each $D_q-U_q$ has degree at most one. `controls` also checks all mixed forward differences of degree six on the triangular stencil. Polynomial evaluations extending past the count range at $n=5$ are used only for interpolation.

Let $d_{uv}$ be the mixed forward differences of $J$ at the origin. Sample five distinct vertices in each half independently and write $Y_1,Y_2$ for the counts in those samples. For $u\le5$,

$$
\mathbb E\binom{Y_1}{u}=\binom5u\binom iu/\binom nu .
$$

Thus $(5!)^2 J$ is the expectation of
$\sum_{u+v\le5}d_{uv}\binom{Y_1}u\binom{Y_2}v w_u w_v$,
where $w_u=(5-u)!\,u!\binom nu$. The checker tests every sample-count pair and tip slice $00,10,11$. Exchange covers $01$. The 108 resulting polynomials have 5,285 positive coefficients in $(X,s)$, all others zero. This is a finite polynomial identity, with no statistical sampling in the sign proof.

### Why this certifies a polynomial numerator

Put $y_z=r^N C-r^{N-k}B_z$. Its boundary values are $0,Z$ and $-\mathcal L y_z=r^{N-k}J_z$. Consequently $y/Z$ dominates $f$. More explicitly, with $D_0=\det H$, $v_z=r^{N-k}J_z$ and singleton vector $w$,

$$
\Delta=
\frac{R\big((S-N)A+m(2A-E)\big)D_0+S w^\top\operatorname{adj}(H)v}
     {m S Z D_0}.
$$

This follows by solving $Hy=Zb_*+v$ and averaging the two singleton values. Each adjugate entry is a polynomial with nonnegative coefficients in $r$. To see this, replace column $i$ of $H$ by a unit column at $j$. Expanding along that unit column deletes row $j$. The resulting signed minor is unchanged if we first replace row $j$ of $H$ by $e_j^\top$ and then use right-hand side $e_j$ in Cramer's rule for coordinate $i$. The expansion now has an additional root $j$ and counts forests for which $i$ reaches $j$. This also covers $i=j$.

Every factor in the displayed quotient has nonnegative coefficients in $s$ after the indicated grouping. The factor $(S-N)A$ is strictly positive for $s>0$, as are $D_0,S,Z$. This is a coefficient certificate with a common positive polynomial multiplier. It can also be read in Bernstein form by putting $s=t/(1-t)$ and clearing a common power of $1-t$. Each monomial becomes a positive multiple of a Bernstein basis function on $0<t<1$.

## 3. Tightening the bound on the first three layers

Replace $B_z$ by $\widehat B_z$ only at $1\le k\le3$. Require the new $J_z$ to vanish there, retaining the original data at $k=0,4$. There are 13 interior orbits. On them define the matrix $L_*$ with diagonal $\sum_q(rU_q+D_q)$, off-diagonal entries $-U_q$ for gains and $-rD_q$ for losses, summing repeated entries. Let $b$ contain the corresponding positive boundary weights times the old witness values. Then $L_*\widehat B=b$.

$L_*$ is similar to the corresponding principal block of $H$ by conjugation with the diagonal $r^k$. Its determinant $D$ is positive, and its inverse is entrywise nonnegative by the absorbing-chain minimum principle. Since $b-L_*B=J\ge0$, the correction $\widehat B-B$ is nonnegative. The new drift stays nonnegative on layer 4 as each change to an incoming neighbor value contributes with a positive sign. Higher layers are unchanged. Thus $\widehat y/Z$ still dominates $f$, and $\widehat A=n\widehat B_{\rm core}+\widehat B_{\rm tip}-mC\ge A$.

`low_solve` computes $W_*=D\widehat A$ by bordering the matrix with column $b$ and row $(-w^\top,0)$, then subtracting $mCD$ from its determinant. Put

$$
a=6-4ns,\qquad b_1=6+(2n+3)s.
$$

We have $N/S\ge a/b_1$. In $Nb_1-aS$ the coefficients through degree two vanish. For $j\ge3$ the coefficient is $4n\binom Nj-6\binom N{j+1}\ge0$ by the ratio of adjacent binomial coefficients.

Write $P=p_*/d_*$ using the positive common denominator in `envelope`. The verifier checks $D,W_*$ and

$$
G=(b_1p_*+a d_*)W_*-d_*b_1msCD
$$

coefficientwise in $(X,s)$. There are 832 positive coefficients in $G$, including $X^0s^2$, and none negative. Thus with $Q=P+N/S$ we get $Q\widehat A>ms C$. Also $Q>1$ since $K>1$, $M>0$ and $T>0$ for $n\ge5$. The program verifies the last sign by expanding $8n\,p(n)$ at $n=5+x$.

Averaging the bound on fixation gives

$$
\Delta\ \ge\ \frac{R(S\widehat A-mE)}{m S Z}.
$$

The following identity avoids any assumptions about the sign of $E$.

$$
P S(S\widehat A-mE)-m(S-N)Z
=S\left[(S-N)(Q\widehat A-ms C)+m(Q-1)(2\widehat A-E)\right]>0.
$$

This proves the claimed strict inequality.

### Degree bounds and exact reconstruction

The interpolation nodes are integers. `interpolate` uses forward differences divided by factorials and expands the falling factorials. Every division in this procedure and in the fraction-free determinant calculations has its remainder checked. The bounds below refer to degrees in $(X,s)$ separately.

* At fixed counts, or at the full state, $B_z$ has degrees at most $(10,5)$. At fixed counts $J_z$ has degrees at most $(12,6)$. The two sample weights together add at most five to the first degree. The four scalar terms in `controls` also fit $(17,6)$.
* Each of the 13 interior rows has matrix entries of degrees at most $(2,1)$. The boundary column can add $(10,5)$ once. The singleton weights add $(1,0)$. Thus $D$ fits $(26,13)$ and $W_*$ fits $(37,18)$. The polynomial $p_*$ fits $(13,2)$ and $d_*$ has degree 11. Hence $G$ fits $(51,21)$.
* The grids include zero and the last degree in both coordinates. Polynomial interpolation therefore gives identities. Nonnegative coefficients apply at every $X\ge0$ including fractional values of $n/5-1$.

## 4. The two endpoints and sharpness

**Near neutrality.** The checks give $J_z=O(s^3)$, $2A-E=O(s^3)$, $C(0)>0$ and $[s]Z>0$. The three-layer matrix and the full transient matrix are invertible at $s=0$. Thus $\widehat A-A=O(s^3)$ and the difference between the original $y/Z$ and $f$ is $O(s^2)$ for each fixed size. From $G=O(s^2)$ we obtain

$$
A=\frac{m C(0)}{K+1}s+O(s^2),\qquad
Z=\frac{N C(0)K}{K+1}s+O(s^2).
$$

Using $S-N=\binom N2s+O(s^2)$ and $SA-mE=(S-N)A+m(2A-E)$ now gives
$\Delta=(N-1)s/(2NK)+O(s^2)$. Hence $F(0)=K$ by continuation.

**Large fitness.** The checks give exact $s$-degrees $5,13,17$ for $C,D,W_*$ at every $X\ge0$, and $\deg_s G\le18$. Dividing the identity for $G$ by $d_*b_1W_*$ shows $msC/\widehat A=P+O(1)$ as $s\to\infty$. The bounded term includes $a/b_1$. Since $E=O(s^5)$, $\widehat A$ has growth of order $s^4$, and $S$ has degree $N-1$, replacing $\Delta$ in $F$ by the tightened comparison gap gives

$$
\frac{m(S-N)Z}{S(S\widehat A-mE)}
=\frac{msC}{\widehat A}
 \frac{(1-N/S)(1-E/(sSC))}{1-mE/(S\widehat A)}
=P+O(1).
$$

To transfer this to the true gap, at layer 4 the comparison function differs from one by $O(r^{-4})$ directly from its formula. Extinction from that layer also has probability $O(r^{-4})$. Indeed divide the harmonic equations by $r$ and put $x=1/r$. At zero the transient system is triangular by mutant count with positive diagonal, giving analyticity there. The constant extinction term is zero on all nonempty states. Inductively the coefficient of $x^j$ vanishes at counts greater than $j$, by descending count substitution since losses carry $x$. This proves the assertion. On layers 1 through 3 the two functions are harmonic and agree at zero. The maximum principle bounds their difference by the largest layer-4 error. The gaps thus differ by $O(r^{-4})$. The comparison gap has leading term $1/(Ms^2)$, so taking the normalized reciprocal changes it by only $O(1)$. This proves $F=Ms^2+Ts+O(1)$.

The upper inequality forces $L\le T$ here by taking the initial slope. In fact $T>L$ for $n\ge4$. With the formula for $L$ verified in sections 5 and 6, `lower_certificate` checks the cleared numerator of $T-L$ at $n=4+x$. It has degree at most 26 and all 27 coefficients are positive. With constant $K$ and leading term $M$ fixed, a smaller slope would fail for sufficiently large $s$.

## 5. The reverse comparison for $n\ge9$

We now need a witness with $J\le0$. Write $X=n/9-1$ in this section. Set $h=i+j$ and $t=a+b$ locally, and let

$$
\rho=1+s/2,\qquad \sigma=1+s/m,\qquad
B_z=U_z+\alpha\,\rho^h\sigma^t .
$$

Here $U_z$ is a quintic polynomial in the counts, distinguished from the upward weights $U_q$ by its state subscript. Both terms are symmetric. The product term supplies negative drift in states with many mutants. Only a few binomial terms of this product are needed to prove the signs.

### Reading the table

Each row of `LOWER_DATA` is an integer polynomial in $X$ with the constant first. The first three rows give $w,g_2,g_3$. Put $\alpha=m^3 w(g_2s^2+g_3s^3)$. For each $j'=0,\ldots,7$ in turn read one row for a constant and then one for each symmetric key from section 2, now of total degree 1 through $j'$ if $j'\le3$, or 1 through 5 otherwise. There are $1,3,8,14,33,33,33,33$ rows in the eight groups, including the constant in each. For every group multiply the constant row by $n^5$ and each other row by

$$
n^{5-u-v}(i^u j^v a^e b^f + j^u i^v b^e a^f).
$$

Sum within the group and multiply by $s^{j'}$, with an additional factor $w$ if $j'\ge4$. Adding the groups gives $U_z$. This specifies every term of the second witness independently of its discovery.

### A polynomial test of the drift

The contribution of the geometric term to $-J$ is exactly

$$
\alpha s^2\left(
\frac{H_1}{4}\rho^{h-1}\sigma^t+
\frac{H_2}{m^2}\rho^h\sigma^{t-1}\right)
$$

with

$$
H_1=m h(2n-h)+2n(i(1-a)+j(1-b)),\qquad
H_2=nm((n-i)a+(n-j)b)+2n^2t(2-t).
$$

For example, a mutant core vertex adjacent to a resident tip contributes
$m(r-\sigma)+2n(1-r/\rho)=ns^2/(2\rho)$ after removing the product factor. Reversing their types gives $ns^2/(m\sigma)$. Core-core and tip-tip edges give $ms^2/(4\rho)$ and $2n^2s^2/(m^2\sigma)$ per discordant pair. Summing proves the identity. At $h=0$ the first term is zero, and at $t=0$ the second is zero.

Put $T_d(k)=\sum_{j'=0}^d\binom{k}{j'}(s/2)^{j'}$ for $k\ge0$. It is a lower bound on $\rho^k$. In the expression above replace the two powers of $\rho$ by $T_4(h-1)$ and $T_4(h)$, omitting zero terms. At $h=0$ the first factor $H_1$ vanishes, so the resulting polynomial agrees with the falling-factorial extension there. In code `truncation` returns $2^d T_d(k)$.

The sum of this lower bound and $-J(U)$ has count degree at most six by the difference argument in section 2 and the degree of $H_1,H_2$. `lower_controls` adds the two at each state and checks the size-six version of the same sample identity. All 147 controls are coefficientwise nonnegative. In total 32,648 coefficients are positive. The checks also show

$$
\alpha\ge0,\qquad U_0>0,\qquad NsU_0-(U_N-U_0)>0.
$$

Consequently $J(B)\le0$. With $C=B_0$, $E=B_N-C$ and $Z=sSC-E$, the polynomial part of $Z$ is strictly positive and the other part is $\alpha(r^N-\rho^{2n}\sigma^2)\ge0$. Hence $Z>0$. The same first-three-layer solve now gives $\widehat B\le B$ on those layers, retains $J\le0$ everywhere, and gives $\widehat y/Z\le f$.

### Scalar comparison and slope

Use $P=P_-=K+Ls+Ms^2$ and $Q=P+N/S$. Write $P=p/d$ with $d=(n-1)L_{\rm den}$ from `lower_parameters`. The sign checks include $d>0$ and $p-d>0$. The code checks $L_{\rm den}(1)=L_{\rm den}^{\prime}(1)=0$. Thus $(n-1)^3$ divides $d$ and clearing the denominators of $K$ and $M$ produces a polynomial. Let

$$
b_2=6+3(N-1)s+(N-1)(N-2)s^2,\qquad
E_* = U_N+\alpha T_5(2n)\sigma^2-C.
$$

The first three terms of $S$ give $N/S\le6/b_2$ and $E_*\le E$ follows from the binomial expansion. Using the exact product values on layers 0 and 4, let $D$ be the low-layer determinant as before and $W_*=D\widehat A$. The checker verifies

$$
D E_*-2W_*\ge0,\qquad
G_-=d b_2 m s C D-(b_2p+6d)W_*>0.
$$

The second expression has 1,494 positive coefficients including $X^0s^3$, with none negative. Thus $2\widehat A\le E$ and $Q\widehat A<msC$. The latter uses the bound on $N/S$ when $\widehat A\ge0$ and follows immediately from $Q,C>0$ otherwise. Both signs in the last identity of section 3 are now reversed. Since the lower fixation comparison gives
$\Delta\le R(S\widehat A-mE)/(mSZ)$, we obtain $\Delta<R(S-N)/(S^2P_-)$ and hence $F>P_-$.

These checks also verify the claimed linear coefficient $L$ without assuming a formula for a derivative of fixation. At fixed size the controls are $O(s^4)$ and the omitted drift terms are $O(s^4)$ or smaller, since $\alpha=O(s^2)$. Also $Z$ has a simple zero since the checked linear term of $NsU_0-(U_N-U_0)$ is positive. Thus the difference between the corrected comparison gap and $\Delta$ is $O(s^3)$ by invertibility at neutrality. The two scalar checks give $E-2\widehat A=O(s^4)$ and $msC-Q\widehat A=O(s^3)$. Indeed $E-E_*=O(s^8)$, $6/b_2-N/S=O(s^3)$, and $\widehat A$ is bounded at zero. The identity in section 3 now gives

$$
P_- S (S\widehat A-mE)-m(S-N)Z=O(s^4).
$$

The comparison gap has a simple zero by section 4 and the $O(s^3)$ error, so $S\widehat A-mE$ has a double zero. Dividing shows that the normalized reciprocal of the comparison gap differs from $P_-$ by $O(s^2)$. Replacing the gap by $\Delta$ also changes this reciprocal by $O(s^2)$. This proves $F=K+Ls+O(s^2)$. Its quadratic coefficient at zero is at least $M$ by the strict lower comparison.

### Degree bounds for the second table

* The degrees in $(X,s)$ are at most $(31,7)$ for $U$ at fixed counts or at the full state, and $(30,3)$ for $\alpha$. The polynomial part of the drift has degrees at most $(33,8)$. In the truncated product part, at fixed counts the factors $H_1,H_2$ cost at most three powers of $X$, and the powers of $\sigma$ have numerator and denominator of equal degree in $X$. The divisions cancel against the explicit factor $m^3$ in $\alpha$. The coefficients of $g_2,g_3$ are divisible by $64\cdot 5!$, which clears the binomial and power-of-two denominators. The bound before sample weights is $(33,11)$ and after the weights it is $(39,11)$.
* At the two low-layer boundaries the product has at most four powers of fitness, so $B$ there fits $(31,7)$. Thus $D$ fits $(26,13)$ and $W_*$ fits $(58,20)$. We have $E_*$ within $(35,10)$, $d$ of degree 14 and $p$ within $(16,2)$. The endpoint grid through $(76,24)$ therefore suffices for both signs. As before all interpolation nodes are integers and divisions are exact.

## 6. Small orders and full-chain checks

For $N=6,8,\ldots,18$ we verify both comparisons directly. `DEN` stores trial integer denominators $q(r)$, one per size, constant coefficient first and reflected to save space. The original denominators were obtained by interpolating the determinants in section 1, then removing a common factor of all state numerators and the determinant. The check needs no assumption about how they were found or whether they are minimal.

Let $q_j=[r^j]q(r)$ and write $v_{z,j}$ for a proposed coefficient of the state numerator. At the two roots use zero and $q_j$. Start at $j=0$ with the coefficients of index $-1$ zero. In increasing order of mutant count solve

$$
\left(\sum_q D_q\right)v_{z,j}
=\sum_q D_q v_{z-e_q,j}+\sum_q U_q(v_{z+e_q,j-1}-v_{z,j-1}).
$$

Here the subscript $q$ in the sums denotes a target class. Each divisor is positive, and every division is checked for zero remainder. At the last index every nonempty state has coefficient $q_{\deg q}$, so the gain differences at the next index all vanish. This verifies every coefficient of the polynomial harmonic equations. All $q_j$ are positive. By uniqueness, the state quotients give exactly the fixation functions. The equivalent singleton quotient $U/V$ uses the weighted numerator $n v_{\rm core}+v_{\rm tip}$ and denominator $m q$. We shift both to powers of $s=r-1$ by the binomial theorem.

Form $g=RV-SU$, $a_0=RV(S-N)$ and $b_0=Sg$. The program verifies $V(0)>0$, $g(0)=0$, $g'(0)>0$ and nonnegative coefficients of $V,g$. From $F=a_0/b_0$ it reads $K,L,C_2$ and $M,T$ by exact series division at the two ends. It checks the formulas above, $L>T$ for the first two orders and $T>L$ for the others, and $0<C_2<M$. Both $P_+ b_0-a_0$ and $a_0-P_- b_0$ are nonzero and coefficientwise nonnegative after clearing positive denominators.

For every even $N=6,\ldots,14$, `labelled_checks` builds the undirected graph from individual vertices, enumerates all $2^N$ masks and scores each directed discordant edge by the actual degree of its parent. A solve on representatives proposes values. For each of three seeded distinct rational fitnesses per size, the program lifts the solution to all masks, clears denominators and checks **every original labelled equation** and the boundary values. By uniqueness this certifies a full-chain solution. The average over all labelled singleton masks agrees with a separate exact elimination of the indexed forest system. This also checks the expanded polynomials where available. These test points are cross-checks only.

## 7. Finite sweep and reproduction

Run `python3 -I run.py` under Python 3.12. Only the standard library is used. Run `python3 -I run.py --function 1048576` for the top-order polynomial descriptor. Assertions must be enabled. The two integer witnesses were found by solving linear inequalities with HiGHS and working exactly on the active constraints with python-flint. A symbolic neutral expansion in SymPy gave a trial formula for $L$. The coefficient checks prove this formula independently. The submitted verifier reconstructs all signs from the final integers. No optimizer, external package, random success assumption or error tolerance enters the proof.

The finite sweep takes every even order whose half codes fit in 20 bits, starting at 6. It instantiates the polynomial index bounds and checks the transient count two ways. For one fixed side the numbers of core and tip gains on ordered pairs are $2nN-2$ and $(n+1)(N-1)$, respectively. On the diagonal they are $2n-1$ and $n$. By exchange and complementation the number of nonempty slots on unordered pairs is twice the sum of these four numbers. The sweep checks that identity and both cumulative counts. It covers 524,286 orders and 96,077,204,366,819,319 transient orbits in compressed form.

For each $n\ge5$ in the sweep it also specializes the witness at that exact order. The two neutral coefficients $C(0)$ and $[s]A$ share the factor $n^4(n+3)$ and reduce to $V(X,0)$ and $[s]W$. Clearing $5^5$, `certify_range` verifies positivity, the sign of $[s]Z$ and the exact neutral slope identity $(K+1)[s]A=m C(0)$. The global coefficient checks supply all fitnesses for every one of these orders. The sweep neither enumerates the exponentially many forests nor stores one row per orbit.

## Sources and credit

* [Alcalde Cuesta, González Sequeiros and Lozano Rojo (2017)](https://doi.org/10.1371/journal.pone.0180549) define the graph just before Figure 2 and analyze the first three sizes. The [project brief](https://lefttosolve.com/biology/p/ell-graph-suppressors-moran-bd/agent.txt) specifies the uniform singleton law.
* [#7](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/7), [#162](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/162) and [#433](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/433) are earlier certified contributions. In particular mt211211 and mrcoven94 supplied the polynomial comparison and sample-control strategy. [#97](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/97) reports a separate Lean treatment.
* [#726](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/726) and [#1231](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1231) give earlier finite ranges, the latter claiming 262,144. The present verifier uses an indexed forest expansion and new quartic and quintic witnesses.
* sturdy4days (desk #20844), Tysxnj (#21875, #22257, #23049, #23050) and [panzxf2, #1444](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1444) developed the endpoint questions, coupled comparison and neutral matching. The three-layer extension and the product correction give the two quadratic comparisons. The certificate is independent of the correctness of their numerical tables.
* Developed with OpenAI Codex (gpt-6.3-astra). The verification concerns the specified finite stochastic model only.
