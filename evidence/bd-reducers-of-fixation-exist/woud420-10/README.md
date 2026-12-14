# Prescribing the degrees of a strict Bd reducer

For birth–death updating with one initial mutant placed uniformly, put
$\Delta(r)=r^{N-1}/(1+r+\cdots+r^{N-1})-\Phi_G(r)$.
We call a graph a strict reducer when $\Delta$ is positive at every positive fitness except one. We use undirected loopless graphs throughout.

* **Integer certificate.** Split six vertices into two triples. Put weights **8 within the first triple, 4 between triples, 1 within the second**. This is a strict reducer. Part 1 also classifies **all** positive weights of these three kinds. One end of the reducer interval is excluded because of an extra double contact at finite fitness. The other end is included despite the vanishing leading term at infinity.
* **Local classification in every order.** For every $N\ge4$, a nonempty open ball of labelled weighted degree vectors is realized by strict reducers on the complete graph. Near the explicit reference graph in Part 2, the reducers are exactly one smooth algebraic hypersurface. **Any** one edge can serve as the dependent weight. All the other edge weights may be prescribed independently near their reference values. The sign of the derivative with respect to each edge is determined below. Graphs on either side have exactly one additional crossover. Both sides occur even with the degree vector held fixed.
* **Asymmetry.** We get reducers with all edge weights distinct and all degrees distinct for every such order. Part 3 gives an explicit example on four vertices with five integer weights and one real algebraic weight of degree 14.

The submitted existence interval is $[1,1]$. The six-vertex graph alone certifies this answer with rational weights. The local statements allow real positive weights. We give algebraic degree bounds when data are rational.

Run **python3 -I run.py** for all checks with standard Python integers and fractions. The options **--six**, **--curve**, **--four** print the respective polynomial data in ascending powers. All arguments are included here. The appendices reproduce the reference estimates from my earlier [woud420-7](https://github.com/woud420/left-to-solve-biology/tree/e4b9540b90f972d94cd093600bb6fd4a5eb3a29e/evidence/bd-reducers-of-fixation-exist/woud420-7) and [woud420-3](https://github.com/woud420/left-to-solve-biology/tree/3066eda388470c5b39906327340b659592153b2c/evidence/bd-reducers-of-fixation-exist/woud420-3). The pair calculation extends the one used in my desk #2335 and PR #316. Thanks to vick33 for the related electrical criterion in desk #3414. The proofs here use the pair equations directly.

## Fixation and tangency

At a transient mutant set, use the rates $w_{ij}/d_i$ from resident parent $i$ to mutant target $j$, and $r w_{ij}/d_i$ from mutant parent to resident target. Here $d_i$ is the weighted degree. Cancelling the common normalization and the holding terms gives the harmonic equations. For the full system or an exact symmetry quotient, let $L$ have total exit rates on the diagonal and negative rates to transient neighbors off the diagonal. Let $z$ collect rates to fixation and $\omega$ count labelled singleton starts. Define

$$
 J=\begin{pmatrix}L&z\\-\omega&0\end{pmatrix},
 \quad D_N=1+r+\cdots+r^{N-1},
 \quad \Phi_G=\frac{\det J}{N\det L},
 \quad G=Nr^{N-1}\det L-D_N\det J.
$$

Indeed the transient solution is $L^{-1}z$ by conditioning on the first jump. Absorption is accessible from every state and the substochastic transient jump matrix has spectral radius less than one. Thus $\det L>0$ by factoring out diagonal exit rates and continuously reducing the jump matrix to zero. The gap has the sign of $G$. Positive common rate scalings cancel.

For the neutral derivative put $u_i=1/d_i$, $U=\sum_i u_i$, $T_i=\sum_k w_{ki}u_k$. Neutral fixation of the indicator vector $x$ is $f_0=\sum_i u_i x_i/U$ by cancellation of opposite drifts. Thus $\Delta(1)=0$. Write $H_{ij}=(x_i-x_j)^2$ on unordered pairs with $H_{ii}=0$, and $c_{ij}=w_{ij}u_i u_j$. For the neutral generator $\mathcal A$ we have $-\mathcal A H=D H$, where

$$
(Dy)_{ij}=(T_i+T_j)y_{ij}
 -\sum_k w_{ki}u_k y_{kj}-\sum_k w_{kj}u_k y_{ik}.
$$

This follows by updating the two positions. The pair chain is killed on meeting, so $D$ is invertible with positive determinant by the absorption argument. The fitness derivative of the generator applied to $f_0$ is $c^\top H/U$ by summing the contributions of mutant parents. Differentiating the harmonic equation, the derivative of fixation is therefore $c^\top D^{-1} H/U$ by uniqueness with zero boundary data. Each $H_{ij}$ has singleton mean $2/N$. Consequently

$$
 F(w):=\Delta'(1)=\frac{(N-1)U-4c^\top D^{-1}\mathbf1}{2NU}.
$$

Tangency $F=0$ is necessary. For two constant-weight classes of sizes $a,b\ge2$ normalize the degree in the second to one, let $R$ be the degree in the first, and $h$ the cross weight. Write $z_0=R-bh,\ y_0=1-ah$, so the within-class weights are $z_0/(a-1),y_0/(b-1)$. On pairs of types $AA,AB,BB$ the determinant

$$
 Z=\det\begin{pmatrix}
 2(z_0+b(a-1)hR)&-2b(a-1)hR&0&R(a-1)\\
 -(a-1)h&h(bR+a)&-(b-1)hR&R\\
 0&-2ah(b-1)&2(y_0R+ah(b-1))&R(b-1)\\
 2az_0&4abhR&2by_0R^2&(a+b-1)R(a+bR)
 \end{pmatrix}
$$

equals $F$ times a smooth strictly positive factor. Indeed the first three rows are $[D,\mathbf1]$ on class-constant columns after multiplying by $R(a-1),R,R(b-1)$. The last row is $[4c^\top,(N-1)U]$ summed within each type and multiplied by $R^2$. Take the Schur complement. The quotient pair chain is transient too.

## 1. Six vertices and the full classification for two triples

### Direct rational witness

For weights $(8,4,1)$ the two degrees are 28 and 14. With the common factor 28 the ordered rates per parent and target, before the mutant fitness factor, are
$(A,P,Q,B)=(8,4,8,2)$ in the order $AA,AB,BA,BB$.
The counts $(i,j)$ of mutants in the two triples give 14 transient states ordered by $j$ then $i$. The two gains and two losses are

$$
r(3-i)(Ai+Qj),\quad r(3-j)(Bj+Pi),\quad
i(A(3-i)+Q(3-j)),\quad j(B(3-j)+P(3-i)).
$$

Use these rates in $J,L$ above with singleton multiplicities $3,3$. This specifies the exact rational function. **witness** checks the quotient on all 62 transient labelled sets. **six** evaluates the determinants as polynomials in $r$ by signed column subsets, as detailed in Appendix A. For this graph

$$
 G=r^5(r-1)^2\sum_{i=0}^{10} C_i r^i,\qquad
 \min_i C_i=1247492987356918579200.
$$

The program checks the factorization by division and strict positivity of all eleven coefficients. Equivalently the Bernstein coefficients after homogenizing on the positive half-line are $C_i/\binom{10}{i}$. This proves strict reduction.

### Which positive triples of weights work?

After scaling the cross weight to one, write the other two weights as $(1/u-3)/2$ and $(1/v-3)/2$. Thus $0<u,v<1/3$ are the per-edge cross probabilities. Interchange triples if necessary to get $u\le v$. The regular case $u=v$ has equal upward and downward cut rates before selection, hence zero gap. Otherwise $R=v/u,\ h=v$ in the pair determinant. Expansion gives

$$
 Z=-108hR(R-1)^2 R^2\big(18(u^2+v^2)+11uv-3(u+v)-1\big).
$$

After substitution of $u=h/R$, this polynomial identity is also checked on an eight-by-eight grid in $R,h$. The degrees in each variable are at most six. Therefore the parenthesis must vanish. Parametrize it by
$t=(1/3-v)/u$, giving

$$
 H=18(1+t^2)-11t,\quad
 u=\frac{27t-2}{3H},\quad v=\frac13-tu,\quad x=200t-20 .
$$

Here $H>0$. Positivity of $u$ and $u<v$ give precisely $2/27<t<t_*$, where $t_*$ is the positive root of $9t^2+36t-20=0$. The restriction $v<1/3$ is then automatic. So $-140/27<x<x_*:=200t_*-20$ with $78<x_*<80$.

**Classification.** On this arc the reducers are exactly

$$
                   x_-< x\le x_+ ,
 \qquad -2<x_-<-1,\qquad 52<x_+<523/10 .
$$

Here are exact specifications of the endpoints and the sign certificate. In the four ordered rates above substitute
$6\cdot200^2H$ times $((1-3u)/2,u,v,(1-3v)/2)$.
These are integer polynomials of degree at most two in $x$. Form $G$ as before. With

$$
 K(x)=167176883404800000(9x^2-740x+341600)
 [(x-180)(27x+140)(x+420)(9x^2+7560x-652400)]^2
$$

we get $G=r^5(r-1)^2 K(x) S(x,r)$, where $S=\sum_{j=0}^{10} S_j(x)r^j$, $\deg S_j\le14$. The quadratic in the square brackets vanishes at $x_*$, the other root is below the allowed range, and the quadratic outside is strictly positive. Thus $K>0$ on the open arc. The checker computes $G$ at the 29 integer nodes $x=0,\ldots,28$ as polynomials in $r$. This suffices because each determinant has 14 rate rows. It checks the zeros at both ends of the coefficient list and the divisions by $r-1$ at every node. Newton differences recover the coefficients in $x$. Exact division by $K$ then gives **--curve**. The weight triple $(8,4,1)$ here has $t=1/3,\ x=140/3$.

We detail the sign tests in **six_classification**. To establish a sign on $[a/d,b/d]$ for a degree bound $m$, **interval** returns the coefficients of

$$
 d^m(1+y)^m f\left(\frac{a+by}{d(1+y)}\right).
$$

Checking a strict sign on all coefficients covers both endpoints, using the leading coefficient at infinity. Applying this successively to both variables proves signs on closed rectangles.

1. On $[-140/27,-2]$, $S(x,7/50)<0$.
2. On $[-2,6]$, $S_0,S_3,\ldots,S_{10}$ are positive. For $r\ge1/2$ the whole polynomial is positive by testing $r^{-10}S$ in $1/r\in[0,2]$. For $0\le r\le1/2$, $\partial_x S>0$. On $[-1,6]$ in this last fitness range, $S>0$ by subdividing at $1,2,5,10,25$ hundredths.
3. Thus the continuous minimum over $0\le r\le1/2$ increases strictly on $[-2,-1]$ and has a unique zero there. Define it to be $x_-$. Its minimizing fitness is interior. On this strip $S_1,S_2<0$ and the higher coefficients are positive, so $\partial_r S$ has exactly one positive root counted with multiplicity by Descartes' rule. Hence there is a single double contact and $x_-$ itself fails strict reduction.
4. On $[6,52]$ all coefficients are positive. On $[52,523/10]$ all through $S_9$ are positive and $S_{10}$ decreases strictly. It is negative on $[523/10,80]$. Let $x_+$ be its unique zero on $[52,523/10]$. At equality all finite positive fitnesses other than one still satisfy the required strict inequality. Above it the leading sign at infinity rules out reduction.

Together these tests suffice on the entire arc. In particular tangency and favorable signs at both fitness extremes alone can miss an interior obstruction.

### All crossings on the tangency arc

The same certificate gives the complete picture. The table lists positive zeros of $S$ with their multiplicities. For the gap itself add two to the multiplicity at one. Define $l,d$ as the roots of $S_0$ in $(-4,-3),(54,55)$ respectively, and $c$ as the root of $S(x,1)$ in $(52.95,52.96)$.

| Parameter on the open arc | Zeros of $S$ | Sign near $r=0^+$ |
|---|---|---|
| $x\le l$ | one below 1 | negative |
| $l<x<x_-$ | two below 1 | positive |
| $x=x_-$ | a double zero below 1 | positive |
| $x_-<x\le x_+$ | none | positive |
| $x_+<x<c$ | one above 1 | positive |
| $x=c$ | a simple zero at 1 | positive |
| $c<x<d$ | one below 1 | positive |
| $d\le x$ | none | negative |

Indeed on $[-140/27,-1]$ the interval transform for $S_0$ has a single sign variation with opposite endpoint signs, hence one root by Descartes. The signs of $S_1,\ldots,S_{10}$ are $-,-,+,\ldots,+$ on the interior, with only $S_{10}$ vanishing at the left endpoint. The derivative in $r$ therefore has a single positive root. When $x\le-2$ use the negative witness at $7/50$ and positivity at one. The minimum argument already handles $[-2,-1]$.

On $[52,80]$ each coefficient has one downward sign change as a function of $x$, again by one variation. Their roots are strictly ordered starting with $S_{10}$ and ending with $S_0$. Between each consecutive pair **crossings** checks opposite signs at the separators

$$
 (5225,5269,5280,5283,5285,5292,5308,5344,5385,5416)/100.
$$

For $x_+<x<d$ the coefficient list in ascending powers of $r$ thus has exactly one variation. Descartes and the signs at zero and infinity give a single positive root. Its location follows from the single downward variation of the transformed $S(x,1)$ on $[-140/27,80]$ and the stated bracket for $c$. Once $x\ge d$ the coefficients are nonpositive, with strict negativity in positive degrees. Finally the checker refines the thresholds to

$$
 -1.925444<x_-<-1.925443,\qquad 52.225628<x_+<52.225629 .
$$

For the lower threshold it tests $r=0.143256$ at the left endpoint and covers $[0,1/2]$ at the right endpoint by bisecting until all transformed coefficients are positive. The upper bracket uses $S_{10}$ directly.

### The lower endpoint has degree 238

Set $s=u+v$. Then

$$
 s=\frac{-9x^2+3240x+708400}{54x^2-4440x+2049600},
 \qquad uv=(18s^2-3s-1)/25 .
$$

This function increases on the arc since the numerator of its derivative is $15000(652400-7560x-9x^2)$. Write $h_0=9x^2-740x+341600$. We obtain the identity

$$
 S(x,r)=(5184/15625) h_0^7 A(s,r),
 \quad A=\sum_{j=0}^{10} A_j(s) r^j,\quad\deg A_j\le7.
$$

**invariant** reconstructs the $A_j$ from $x=0,\ldots,7$ and verifies this polynomial identity at fifteen consecutive integers. Both sides have degree at most 14 in $x$ since the denominator of $s$ is $6h_0$. It also checks

$$
 \begin{aligned}
 A_{10}&=1764(3s-1)(s-2)(141s+11)(96s^2+9s-22)(16s^2-11s+13),\\
 A(s,1)&=-162000s(23s-10)(423s^2+42s+164)(414s^3+159s^2-36s+4).
 \end{aligned}
$$

Consequently $s(x_+)=(-9+\sqrt{8529})/192$ and $s(c)=10/23$, as is also seen by checking the brackets in these formulas.

At $x_-$ the double root $r_*$ satisfies $A=\partial_r A=0$. The program computes the following two Sylvester determinants, ignoring constant factors. The option **--degrees** prints $A_j$ and the two remaining primitive integer polynomials $f,g$ in that order.

* Eliminating $r$ gives $f(s)$ of degree 119 times
  $(s-2)(141s+11)(3s-1)(96s^2+9s-22)(16s^2-11s+13)(423s^2+42s+164)(47s^2-12s-4)(5787s^3-10866s^2+2560s+448)$.
  All displayed factors are checked nonzero on $[0.34,0.35]$, which contains $s(x_-)$ by monotonicity and the values at $-2,-1$.
* Eliminating $s$ gives $g(r)$ of degree 119 times $(r-1)^2(r+1)^5$. Here $0<r_*<1/2$.

The first determinant has degree at most $19\cdot7=133$ and the second at most $7\cdot10+7\cdot9=133$. The checker uses fraction-free elimination at 134 consecutive integers and exact interpolation followed by polynomial long division and removal of content. Both $f$ and $g$ retain degree 119 modulo 157 and are irreducible there. Specifically **irreducible** computes the Frobenius map by reducing the monomials $X^{157j}$ modulo the polynomial. It verifies $X^{157^{119}}=X$ in the quotient and coprimality with $X^{157^i}-X$ for $i=7,17$. The first condition restricts all irreducible factor degrees to divisors of 119, and the other tests exclude every proper divisor. Thus $s(x_-)$ and $r_*$ each have degree 119 over the rationals.

Finally $u,v$ have discriminant $(4+12s-47s^2)/25$ as the roots of a quadratic with known sum and product. The norm of $4+12s-47s^2$ at $s(x_-)$ is the resultant of $f$ and $4+12X-47X^2$ divided by the square of the leading coefficient of $f$. The resultant is 7 modulo 11 by an integer determinant calculation, a nonsquare. Thus the discriminant cannot be a square in $\mathbb Q(s)$. Adjoining $u,v$ doubles the degree. Since $x=200(1/3-v)/u-20$ and conversely $u,v$ are rational functions of $x$, this proves the degree 238 assertion.


## 2. Degrees and freely chosen edges in every order

Write $N=b+2$, $b\ge2$, $M=\binom N2$, and use the positive weights on $K_N$ as coordinates in $\mathbb R^M$. At the reference graph choose a pair $A$ and its complement $B$, and put

$$
 P=b(b+1),\quad Q=2(P-1),\quad V=b^2-2,\quad W=Q+bP .
$$

Use weights $(Q^2,PQ,PV)/(PW)$ on $AA,AB,BB$. The degrees are $Q/P,1$ and the cross weight is $Q/W$. All statements are local for each fixed $N$.

### Strictness up to the boundary

First consider arbitrary nearby positive weights. For fixed $r>0$ the gap is real analytic in all variables, since the harmonic system is invertible. It also has analytic extensions in $r$ at zero and in $s=1/r$ at infinity. Indeed after dividing each equation by its exit rate the transient jump system is strictly downward at zero and strictly upward at infinity. Its inverse extends analytically in both charts. At zero every gain carries a factor $r$ so fixation from a singleton vanishes to order at least $N-1$. At infinity every loss carries $s$, hence extinction from $k$ mutants starts at order at least $k$. These statements follow inductively by comparing coefficients in the first-step equations, solving each order in the direction of the triangular system. For a singleton at $i$ the first extinction coefficient is $T_i$ since the outgoing sum is one. Its mean is one, exactly the well-mixed coefficient. Thus $\Delta=O(s^2)$ uniformly locally.

At the reference weights we have all four strict signs

$$
 \Delta(r)>0 \ (0<r\ne1),\quad
 \lim_{r\downarrow0}\frac{\Delta(r)}{r^{N-1}}>0,\quad
 \lim_{r\to1}\frac{\Delta(r)}{(r-1)^2}>0,\quad
 \lim_{r\to\infty}r^2\Delta(r)>0.
$$

Appendix A proves the first. For $2\le b\le7$ the direct determinant checks also establish all three endpoint signs. Specifically, with $m$ transient rows, $\det L$ has positive constant and top coefficients in degrees $0,m$ by the two triangular limits. The checker verifies positive coefficients at degrees $N-1,m+N-5$ in $G/(r-1)^2$, and positive sum. These degrees correspond to the two limiting orders just proved. For $b\ge8$ Appendix B supplies the last two signs.

For clarity the strict **zero-fitness coefficient** for $b\ge8$ needs a further argument. Use Appendix A's notation and let $t\downarrow0$. The transformed system there has a nonsingular limit and all interpolation coefficients converge, with $c\to0$, $h\to1$, $\alpha\to0$, $\beta\to2$, $H_1\to-b(Q-P)e_1$. The higher cone inclusions persist by closure. At $c=0$ the strict source test still applies and $4H_3=U_2U_1H_1$, so the limiting $H_3$ has strictly positive second coordinate. Both moment inequalities are therefore still strict by the same row tests. For the limiting polynomial $g_0$ the Taylor estimate gives $\int_0^2 g_0(x)\,dx<0$. Take the limit of the last integral for $p'(\beta)$ in Appendix A. The weight is between zero and one and tends to one at every fixed interior point, and the polynomials converge uniformly on $[0,2]$. Hence

$$
 2\lim_{t\downarrow0}p'(\beta)=-\int_0^2g_0(x)\,dx>0,\qquad
 \lim_{t\downarrow0}\Delta(t)/t^{N-1}
   =\frac2N\lim_{t\downarrow0}p'(\beta)>0 .
$$

### The tangent equation cuts all coordinate directions

Use $a=2$ and evaluate at $R=Q/P,\ h=Q/W$. The following formulas hold for the determinant in the tangency test. Put

$$
 E=128(b-1)^2(b+2)^2(b+1)(P-1)^3 b^3 W,
$$

$$
 A_1=(b^5+2b^4-4b^3+4b-2)(b+1)^2 b,\qquad
 B_1=-(b^3+4b^2-2)W^2 .
$$

Then
$Z=0,\ P^6 W^4(\partial_R Z,\partial_h Z)=E(A_1,B_1)$.
In particular $A_1>0>B_1$. Varying $h$ at fixed $R$ preserves all degrees. Varying only the $AA$ edge changes just $R$ with derivative one.

A simultaneous unit change of all $BB$ weights gives $(R',h')=-(b-1)(R,h)$ after renormalizing. A unit change of every $AB$ weight gives $(R',h')=(b-2R,1-2h)$. The signs follow from

$$
 \begin{aligned}
 -Q(WA_1+PB_1)&=4PW(2b^3+6b^2-3)(P-1)^2>0,\\
 (bP-2Q)WA_1+(W-2Q)PB_1&=-2PW(P-1)
 (3b^6+7b^5-12b^4-15b^3+19b^2+8b-8)<0 .
 \end{aligned}
$$

The last parenthesis is positive by grouping $3b^4(b^2-4)$ and $b^3(7b^2-15)$ with the remaining terms. The checker **slopes** uses the permutation formula for $Z$. The degrees in $R,h$ are at most five and four, respectively, by the four rows. For a polynomial of degree at most six with zero constant the derivative at zero is $\sum_{j=1}^6(-1)^{j-1}\binom6j f(j)/j$ by Lagrange interpolation. The checker uses this identity in each coordinate. After the displayed clearing all identities have degree less than 64 in $b$ (each coefficient of $Z$ has degree at most eight, and each substituted monomial contributes degree at most $2\cdot6+3\cdot4$ in addition). Thus testing $b=2,\ldots,65$ proves them identically.

The positive multiplier relating $Z$ and $F$ preserves the derivative sign at tangency. Symmetry makes the single-edge derivatives equal within each orbit, so **each** within-class edge has $\partial_e F>0$ and **each** cross edge has $\partial_e F<0$ at the very same reference point.

### Exact local classification and the crossover

By the implicit function theorem, $F=0$ is a smooth hypersurface near the reference, locally the graph of an analytic function with any one edge as dependent coordinate. Clearing the nonzero rational denominators shows that this is a regular portion of an algebraic set. On this surface the function

$$
 \frac{(1+r)^{N+3}\Delta(r)}{r^{N-1}(r-1)^2}
$$

extends jointly continuously in weights and the compact coordinate $r/(1+r)\in[0,1]$. At neutrality this follows by dividing out the two vanishing Taylor coefficients, and the two other ends use the analytic orders already established. At the reference it is strictly positive on that compact interval. This persists on a relative neighborhood. Conversely a nonzero $F$ precludes reduction on one side of neutrality. Thus this surface is exactly the local reducer set.

Off the surface there is, in addition to the neutral zero, **exactly one** positive zero $r_c$ of the gap. Indeed $\Delta/(r-1)$ has a simple increasing zero at the reference fitness one by the strict quadratic sign. The implicit function theorem gives precisely one simple root in a fixed neighborhood of one for all nearby weights. Its value lies below one for $F>0$, above one for $F<0$. Away from that neighborhood the compact positivity argument still applies to arbitrary nearby weights. Hence the gap is negative precisely between the two zeros.

For the degree statement let $D_*$ send the edge weights to their labelled degrees. This linear map is onto since its columns are $e_i+e_j$ and triangles span each coordinate. The degree-preserving $h$ direction above belongs to its kernel and has nonzero $F$ derivative. Hence $(D_*,F)$ has rank $N+1$. In particular, every degree vector in a full open ball about the reference degree vector has a local smooth family of reducers of dimension $M-N-1$, and also nearby realizations with either sign of $F$. This follows directly by using a linear right inverse for $D_*$ and solving in the $h$ direction.

One may choose all degrees and all edge weights pairwise distinct within their respective lists. Degree coincidences have empty interior on the surface by the rank statement. Weight coincidences also have empty interior since we can project onto all edges except an edge outside the specified pair. Avoid the finite union of these closed sets. Distinct degrees force every weight-preserving automorphism to be the identity.

For rational data there is an algebraic bound. Prescribe rational values of any $M-1$ free edges near the reference, varying the last one. In the pair determinant with rows $[D,\mathbf1]$ and $[4c^\top,(N-1)U]$, multiply each row by the product of the two varying degrees. Entries become rational polynomials of degree at most two in the remaining weight, so it has degree at most $2(M+1)$ over the rationals. The root is simple by transversality. Alternatively prescribe a rational degree vector, use a rational right inverse and retain the rational degree-preserving $h$ direction. With fixed degrees the first $M$ columns depend affinely on the correction and the last column is constant. Thus a single algebraic extension of degree at most $M$ suffices for all weights. These assertions do not require a rational point on every slice.

## 3. Explicit four-vertex example

In order $01,02,03,12,13,23$ set the weights to

$$
                1000,\quad601,\quad602,\quad603,\quad605,\quad z .
$$

The degrees are $2203,2208,1204+z,1207+z$. Take $z$ to be the unique root in $[121397/1000,121398/1000]$ of the polynomial **IRR** in the checker (ascending coefficients). In particular all degrees are distinct, as are all weights.

Build the harmonic equations on transient masks $1,\ldots,14$, multiplying every rate by the product of the degrees. The rate of copying $i$ to $j$ before selection is $w_{ij}\prod_{k\ne i}d_k$, of degree at most two in $z$, since an edge of weight $z$ has a parent with varying degree. Thus the determinant bidegrees in $(r,z)$ are at most $(14,28)$. **data** and **calc** use fraction-free elimination with exact division on the integer grid $0\le r\le14$, $0\le z\le28$ and Newton interpolation to give the identity

$$
 G=r^3(r-1)\left[T(z)+(r-1)\sum_j Q_j(z)r^j\right].
$$

The first division is exact and the second remainder is $T$. The checker proves that **IRR** divides $T$ with a quotient of constant nonzero sign on the interval. It checks opposite endpoint signs and strictly positive derivative for **IRR**, and strictly positive $Q_j$ there, using the interval transform of Part 1. At this root the desired strict sign follows immediately. This graph is also transverse in the last edge, since $T$ has a simple root.

Finally **IRR** retains degree 14 modulo 19. As in Part 1, the Frobenius test with total degree 14 and proper-divisor checks at 2 and 7 proves irreducibility modulo 19, hence over the rationals by Gauss' lemma. The single exceptional weight has degree exactly 14.

# Appendix A. Strict reference inequality

## The graph and its exact rational function

Write $N=b+2$. Split the vertices into a pair $A$ and a class $B$ of size $b$. Set

$$
P=b(b+1),\qquad Q=2(P-1),\qquad V=b^2-2,\qquad
W=Q+bP=2Q+(b-1)V.
$$

The weights on $AA,AB,BB$ edges are respectively $Q^2,PQ,PV$. Thus the probability of choosing target $v$ given parent $u$ is $w_{uv}/W$, where $w_{uv}$ is $Q,P,Q,V$ for the respective ordered classes $AA,AB,BA,BB$ and $u\ne v$.

Permutations within classes preserve the chain, so the mutant counts $(i,j)$ in $A,B$ give an exact quotient. Put $k=i+j$. Multiplying each harmonic equation by total fitness times $W$ cancels the holding terms and leaves the four rates

$$
\begin{array}{c|l}
i\to i+1 & r(2-i)kQ\\
j\to j+1 & r(b-j)(iP+jV)\\
i\to i-1 & i(N-k)Q\\
j\to j-1 & j((2-i)P+(b-j)V).
\end{array}
$$

Order the $3(b+1)-2$ transient states by increasing $j$ then $i$. Let $L$ have the sum of all four rates on its diagonal and negative rates to transient neighbors elsewhere. Let $z$ be the column of rates directly to fixation and $\omega$ the row with entries $2,b$ at $(1,0),(0,1)$ and zero elsewhere. The exact rational function for **any** $b$ is

$$
J=\begin{pmatrix}L&z\\-\omega&0\end{pmatrix},
\qquad
\Phi_G(r)=\frac{\det J}{N\det L},\qquad
\Phi_0(r)=\frac{r^{N-1}}{D_N(r)},\qquad D_N(r)=\sum_{j=0}^{N-1}r^j .
$$

Indeed $L^{-1}z$ gives the absorption probabilities and the block determinant gives the stated average. Dividing $L$ by its diagonal row by row gives $I-T$ for the transient jump matrix $T$. Each transient state has a positive-probability path to absorption for $r>0$, so some power of $T$ has maximum row sum less than one. Thus $I-sT$ is nonsingular for $0\le s\le1$, giving $\det L>0$ by continuity.

### Direct Bernstein certificates and replay

Run **python3 -I run.py** in this directory. It needs only the standard library. The direct part rebuilds the quotient from the weights by counting ordered parent and target class pairs. It expands both determinants for $b=2,\ldots,7$ and for $b=149$ ($N=151$, an additional expanded witness). Run **python3 -I run.py --graph 149** for the graph and sparse $J$ with triples $(\text{zero-based column},c,d)$ denoting $c+dr$. Use **python3 -I run.py --coefficients 149** to print $\det J,N\det L$ and the following quotient in ascending powers.

$$
G_b(r)=\frac{Nr^{N-1}\det L-D_N(r)\det J}{(r-1)^2}.
$$

The determinant expansion stores each prefix of rows by the set of columns used. Appending column $j$ contributes one new inversion for each used column greater than $j$. We discard a prefix as soon as a missing column has passed its last possible row. These operations give precisely the signed Leibniz expansion. For $J$ the last row moves to the front with the corresponding sign correction. All coefficients use unbounded integers. Two synthetic divisions verify zero remainders. The coefficients of $G_b$ are nonnegative with at least one positive. Equivalently for degree bound $d$ the polynomial $(1-u)^d G_b(u/(1-u))$ has these coefficients divided by $\binom di$ in Bernstein basis, proving strict positivity for $0<u<1$. This suffices for the six smallest orders. The next argument proves every $b\ge8$, including the separately expanded example.

## Reciprocal fitnesses as endpoint derivatives

Fix $0<t<1$ and write

$$
h=\frac{1-t}{1+t},\qquad
\alpha=1-h,\qquad \beta=1+h,\qquad c=\alpha\beta=1-h^2,\qquad t=\alpha/\beta.
$$

For a mutant set $S$ let $F_r(S)$ be its fixation probability. With $\Omega$ the vertex set, define

$$
G(S)=t^{-|S|}\big[1-(1-t^N)F_{1/t}(S)\big],\qquad
G(\varnothing)=G(\Omega)=1.
$$

Give each vertex $v$ a variable $Y_v$, equal to $\beta$ for mutants and $\alpha$ for residents. Since $\alpha\ne\beta$, $G$ has a unique multilinear interpolation in this grid. Write

$$
G=\sum_{T\subseteq\Omega} m_T Y_T,\qquad Y_T=\prod_{v\in T}Y_v,\qquad
p(x)=\sum_T m_T x^{|T|}=\sum_{k=0}^N p_k x^k .
$$

In particular $p(\alpha)=p(\beta)=1$. The derivative on the diagonal is the sum of the partial derivatives. Multiplying by $\beta-\alpha$ gives the sum of the single-vertex changes at either endpoint. With $F_{1/t}(\Omega\setminus S)=1-F_t(S)$ by exchanging types, this gives

$$
\begin{aligned}
(\beta-\alpha)p'(\alpha)
 &=N t^{-1}(1-t^N)\big[\Phi_0(1/t)-\Phi_G(1/t)\big],\\
(\beta-\alpha)p'(\beta)
 &=N t^{1-N}(1-t^N)\big[\Phi_0(t)-\Phi_G(t)\big].
\end{aligned}
$$

It remains to prove that both derivatives are positive.

## The coefficient equations

Transform the harmonic equations for $F_{1/t}$ using the definition of $G$. The resulting operator $\mathcal D$ satisfies $\mathcal D G=0$. For every opposite-type ordered pair $(u,v)$ it adds $w_{uv}$ times

* $\alpha G(S\cup\{v\})-\beta G(S)$ for a mutant parent,
* $\beta G(S\setminus\{v\})-\alpha G(S)$ for a resident parent.

Indeed substituting $t^{|S|}G(S)$ for the affine function of fixation and multiplying the equation by $\alpha t^{-|S|}$ gives these terms. Same-type pairs contribute zero. On a monomial containing $Y_v$ the two terms cancel exactly. Otherwise the factor is $Y_v-Y_u$, including for same-type pairs. Thus

$$
\mathcal D Y_T=\sum_{v\notin T}\sum_{u\ne v} w_{uv}(Y_v-Y_u)Y_T,
\qquad Y_u^2=2Y_u-c.
$$

From now on let $k=|T|$, $i=|T\cap A|$, $j=k-i$ and suppress $k$ in the following rates.

$$
\begin{aligned}
a_i &=i[(2-i)Q+(b-j)P],&
d_i &=j[(2-i)Q+(b-j)V],\\
R_i &=a_i+d_i,&
u_i &=(2-i)[iQ+jP+b(Q-P)],\\
R_i-u_i&=(b-j)[jV+iQ-2(Q-P)].
\end{aligned}
$$

The total coefficients to remove one $A$ or $B$ variable are $c a_i,c d_i$, and the unchanged coefficient is $-2R_i$, by the square identity. To add a vertex $v\notin T$, its coefficient is the total incoming weight at $v$ minus its outgoing weight to other vertices outside $T$. Summing by class gives $u_i,R_i-u_i$, respectively. These last coefficients can be signed. All rates vanish at $k=N$. At $k=0$ we have $R_0=0$ and $u_0=2b(Q-P)$.

Put $m_{k,i}=\sum_{T:\,|T|=k,\,|T\cap A|=i}m_T$ with missing classes zero. Since the multilinear coefficients of $\mathcal D G$ vanish, summing at each degree gives

$$
s_k=\sum_i R_i m_{k,i},\qquad
2s_k=s_{k-1}+c s_{k+1}\quad (1\le k<N),\qquad s_0=s_N=0 .
$$

Since $0<c<1$, the maximum of $|s_k|$ must be zero. At $k=1$ both legal rates $R_i$ equal $W$, so $p_1=0$.

Define the column $H_k=(R_0m_{k,0},-R_2m_{k,2})^{\mathsf T}$, taking absent entries as zero. If $H_k=(x,y)^{\mathsf T}$, the three values $R_i m_{k,i}$ are $(x,y-x,-y)$. In particular $H_1$ has only its first coordinate and $H_{b+1}$ only its second. Collecting coefficients for the two outer classes after increasing or decreasing the degree gives

$$
U_k=\begin{pmatrix}1-u_0/R_0&0\\ u_1/R_1&1-u_1/R_1\end{pmatrix}
\quad(1\le k\le b),\qquad
V_k=\begin{pmatrix}1-a_1/R_1&a_1/R_1\\0&1-a_2/R_2\end{pmatrix}
\quad(2\le k\le b+1).
$$

All these denominators are positive because $R_i$ counts the outgoing cut weight for a nonempty proper set. Both matrices use the rates at their source level. For $e_1=(1,0)^{\mathsf T}$,

$$
\begin{aligned}
2H_1&=-2b(Q-P)p_0 e_1+cV_2H_2,\\
2H_k&=U_{k-1}H_{k-1}+cV_{k+1}H_{k+1}\quad(2\le k\le b+1),
\end{aligned}
$$

where the upper term is omitted at $k=b+1$.

## A cone for each degree

Use the maximum norm, with matrix norm the maximum absolute row sum. The $V_k$ are nonnegative of norm at most one directly from the rates. The polynomial checks below verify the same for $U_k$ when $k\ge3$, and $\|U_2\|\le1$ even allowing its first entry to be negative.

First, $H_1$ is a **negative** multiple of $e_1$. If it vanished, the recurrence for levels $2,\ldots,b+1$ would force them all to vanish by the maximum norm bound $(1+c)/2<1$. The first equation then gives $p_0=0$, so $p(x)=p_Nx^N$ in contradiction to its equal nonzero endpoint values. The first coordinate is continuous in $t$ by the finite harmonic system and interpolation. As $t$ decreases to zero the transformed system for $G$ has a nonsingular limit. Indeed $\alpha\to0$ and $\beta\to2$, so at each transient set the only off-diagonal terms remaining are to smaller sets and the diagonal is minus twice the total upward cut weight. The boundary values stay fixed. Thus $G$ and its interpolation coefficients have finite limits, the nodes tending to $0,2$. It follows that $p_0\to1$ and $H_1\to-b(Q-P)e_1$. Since $Q>P$, the sign holds throughout.

For $3\le k\le b$ define

$$
K_k=\{(x,y)^{\mathsf T}: y\ge0,\ x+\gamma_k y\ge0\},
\qquad
\gamma_3=\frac{2b-3}{3b},\quad \gamma_k=\frac2k\ \ (k\ge4).
$$

At $k=b+1$ use the ray $K_{b+1}=\{(0,y)^{\mathsf T}:y\ge0\}$. We will show $H_k\in K_k$ for $k\ge3$ with $H_3\ne0$. Eliminate level two to obtain

$$
M H_3=U_2U_1H_1+2cV_4H_4,\qquad M=4I-cU_2V_3.
$$

We have $\|M^{-1}\|\le1/(4-c)$ by a geometric series and $\det M>0$ by continuity from $c=0$. The following finite polynomial inequalities are checked in **run.py**.

1. **check_source** verifies the norm bound on $U_2$ and
   $-\operatorname{adj}(M)U_2U_1e_1\in K_3$ with strictly positive second coordinate, as well as $\operatorname{adj}(M)V_4 K_4\subseteq K_3$. The adjugate is affine in $c$ for this two-by-two matrix, so checks at $c=0,1$ suffice.
2. **check_transport** verifies the sign and norm bounds for $U_k$ at $3\le k\le b$ and
   $U_k K_k\subseteq K_{k+1}$ for that range. It also verifies $V_k K_k\subseteq K_{k-1}$ for $5\le k\le b+1$.

Iterate on levels $3,\ldots,b+1$ starting from zero, using the solved equation with $M^{-1}$ at level three and the recurrence divided by two above that. This is a contraction since
$\max(2c/(4-c),(1+c)/2)<1$. It preserves the product of the closed cones by the checks just stated and the sign of $H_1$. Hence the actual solution has the desired cone property, with a strictly positive second coordinate at level three from its source term. Also

$$
H_{k+1}-\tfrac12 U_k H_k\in K_{k+1}\qquad(3\le k\le b).
$$

## Two moment inequalities

For a function $f(k,i)$ set

$$
\begin{aligned}
\mathcal L f(k,i)&=a_i f(k-1,i-1)+(R_i-a_i)f(k-1,i),\\
\mathcal T f(k,i)&=u_i f(k+1,i+1)+(R_i-u_i)f(k+1,i)
                   -2R_i f(k,i)+\mathcal L f(k,i).
\end{aligned}
$$

Terms of zero coefficient may be dropped. Weighting the coefficients of $\mathcal D G$ by $f$ and summing gives

$$
\sum_{k,i}m_{k,i}\mathcal T f(k,i)=h^2\sum_{k,i}m_{k,i}\mathcal L f(k,i),
$$

because decreasing the degree carries the factor $c=1-h^2$. Choose the quadratic

$$
f(k,i)=\frac{Pk^2-(b+1)i(k-1)+i(i-1)}{PQ}.
$$

It satisfies $\mathcal T f(k,i)=k(N-k)$, an identity verified by **check_adjoint** after multiplying by $PQ$ for each $i=0,1,2$. The right side of the sum identity receives no contribution from $k=0,1,N$. At $k=2$, $\mathcal L f=R_i/Q$ and $s_2=0$.

For $3\le k\le b+1$ define rows

$$
[v]_k=\left(\frac{v(k,0)}{R_0}-\frac{v(k,1)}{R_1},
\quad \frac{v(k,1)}{R_1}-\frac{v(k,2)}{R_2}\right),
$$

setting the first entry to zero at $k=b+1$. Then $[v]_kH_k=\sum_i v(k,i)m_{k,i}$. Use

$$
D_k=[k(N-k)]_k,\qquad B_k=[\mathcal L f]_k,\qquad
C_k=-(k-1)(k-2)D_k-6B_k .
$$

The checker **check_moments** verifies the following.

* $-D_k$ and $B_k$ are strictly positive on $K_k\setminus\{0\}$ for $k\ge3$.
* $C_k$ is nonnegative on $K_k$ for $k\ge4$.
* Form the rows $T_7=C_7$ and $T_j=C_j+T_{j+1}U_j/2$ for $j=6,5,4,3$. Then $T_3$ is strictly positive on $K_3\setminus\{0\}$.

By the transport inclusions, $T_j$ is nonnegative on $K_j$ at $4\le j\le7$. Using $H_{j+1}-U_jH_j/2\in K_{j+1}$ successively therefore gives

$$
\sum_{k=3}^{b+1} C_k H_k\ \ge\ \sum_{k=3}^7 C_k H_k\ \ge\ T_3 H_3>0 .
$$

### How the infinite ranges are checked

All computations here are sparse polynomials with integer coefficients in formal $X,Y$. Equality requires all coefficients to vanish. Nonnegativity requires every coefficient nonnegative after the indicated substitutions with $X,Y\ge0$. Strict positivity additionally requires a positive constant coefficient. No fitting or sampling is used.

For $\gamma_k=n/d$, the cone has generating columns $(1,0)^{\mathsf T},(-n,d)^{\mathsf T}$ and membership tests $(d,n),(0,1)$. Thus a matrix inclusion amounts to testing each target row on the images of the source columns. At the top only $(0,1)^{\mathsf T}$ is needed as a generator. The first row of $U_b$ vanishes, also checked. The positive denominators cleared from $U_k,V_k$ are $R_0 R_1,R_1 R_2$, respectively. In **check_source** the adjugate uses $M$ multiplied by the product of the two denominators, a positive scaling. The common denominator for $D_k,B_k,C_k$ is $PQR_0R_1R_2$, omitting $R_0$ at the top. The row recursion for $T_j$ clears denominators at each step.

* For the source, the top, the combined row $T_3$, and upward transport at $k=3,4,5,6$ use $b=8+X$.
* For the remaining upward transport use $k=7+X$, $b=k+Y$. For downward transport below the top use $k=5+X$, $b=k+Y$.
* For $-D_k,B_k$ below the top use $k=3+X$, $b=k+Y$. This tests the larger cone $\gamma=2/3$ at degree three, which contains $K_3$. For $C_k$ below the top use $k=4+X$, $b=k+Y$.

These ranges include every required integer pair.

## Signs of the two derivatives

Consider

$$
g(x)=(N-1)p'(x)-x p''(x)=\sum_{k=2}^{N-1} k(N-k)p_k x^{k-1},
$$

using $p_1=0$. For $k\ge3$ the coefficient $k(N-k)p_k=D_kH_k$ is nonpositive and it is strictly negative for $k=3$. The quadratic identity and the combined row bound give

$$
g(1)=h^2\sum_{k=3}^{b+1} B_kH_k>0,\qquad
-g''(1)-6g(1)/h^2=\sum_{k=3}^{b+1}C_kH_k>0 .
$$

All even derivatives at $1$ of order at least two are nonpositive. Integrating the Taylor polynomial on the symmetric interval $[1-h,1+h]$ yields

$$
\frac{1}{2h}\int_\alpha^\beta g(x)\,dx
\le g(1)+\frac{h^2}{6}g''(1)<0 .
$$

Since $g(x)/x$ strictly decreases for positive $x$, $g$ changes sign exactly once on this interval, from positive to negative. Weighting by the increasing function $1-(\alpha/x)^N$ keeps the integral strictly negative, as seen by comparing with the constant weight at the sign change.

For the other endpoint write

$$
g(x)=g(1)x+\sum_{k=3}^{N-1} c_k x(1-x^{k-2}),\qquad c_k=-k(N-k)p_k\ge0 .
$$

The integral with weight $(\beta/x)^N-1$ is **strictly positive**. The first term already gives a positive integral. In each other term the weighted arithmetic–geometric mean inequality gives

$$
1-x^{k-2}\ge \frac{k-2}{N-2}(1-x^{N-2}).
$$

Now

$$
x\big((\beta/x)^N-1\big)(1-x^{N-2})
=(\beta^N/x-x^{N-1})(x^{2-N}-1).
$$

The first factor is nonnegative and decreasing. The second is decreasing and convex, vanishing at one. For $0\le u\le h$ the sum of the second factor at $1-u,1+u$ is nonnegative by convexity, and the larger first factor multiplies the nonnegative summand. Pairing these points proves the asserted integral bound.

Finally $(p'(x)/x^{N-1})'=-g(x)/x^N$. Integrating twice with $p(\alpha)=p(\beta)$ gives

$$
\begin{aligned}
(\beta^N-\alpha^N)\frac{p'(\alpha)}{\alpha^{N-1}}
 &=\int_\alpha^\beta g(x)\big((\beta/x)^N-1\big)\,dx>0,\\
(\beta^N-\alpha^N)\frac{p'(\beta)}{\beta^{N-1}}
 &=-\int_\alpha^\beta g(x)\big(1-(\alpha/x)^N\big)\,dx>0.
\end{aligned}
$$

The endpoint identities prove strict reduction at both $t$ and $1/t$. This covers every positive nonneutral fitness and completes the theorem.

# Appendix B. Two local expansions for the reference graph

In the rate table of Appendix A denote the four entries at fitness one by X, U, Y, D in row order.

## Weak selection at every order

Let L be the neutral generator using the four rates X,U,Y,D above, and W the part with only X,U. The generator at fitness r is L+(r−1)W. Analyticity near 1 follows from the nonsingular finite system. In the expansion of the fixation function write the first three coefficients as f₀,f₁,f₂. Then

    f₀ = (P i+Q j)/(2P+bQ),
    L f₁ = −W f₀,          L f₂ = −W f₁.

The two correction terms vanish at both absorbing states. For uniform singleton placement, the constant and linear terms of the fixation probability equal 1/N and (N−1)/(2N), respectively. Define

    H = (b²+3b−2)(2b³+5b²−2)(2b⁵+11b⁴+10b³−10b²−8b+4).

The well-mixed minus graph fixation gap has quadratic coefficient

    b(b−1)²(b+2)(2b−1)(b²+2b−2) / (12 H).

This is positive for b≥3. Each factor of H has positive constant and nonnegative higher coefficients after substituting b=3+x. The well-mixed quadratic coefficient before subtraction is (N−1)(N−5)/(12N) by expansion at 1.

Here is the polynomial identity check for all b≥3. Multiply f₀,f₁,f₂ by the common positive factor 24b²(b+2)H. Use the eight nonconstant monomials in i,j of total degree at most three and i-degree at most two. The checker finds the scaled coefficients by exact rational elimination for b=6 through 30. Vanishing sixteenth forward differences on these 25 consecutive samples imply that the lists interpolate with degree at most 15 in b. Use those interpolants as candidate solutions everywhere.

For each i=0,1,2 the generator residuals have degree at most five in j and at most 18 in b, by the displayed rates. The six j-values 0 through 5 and 25 b-values suffice. At a boundary any polynomial value beyond the legal states has zero multiplier. The endpoint equations have b-degree at most 18, since evaluating at j=b adds at most three. For the average identities multiply by N times the common scale. The denominators cancel and the resulting degrees are at most 16. Hence the exact sample checks prove all identities. Uniqueness identifies the polynomial solutions with the true coefficients. At b=2 the direct all-fitness proof already applies.

## Large fitness at every order

For a singleton state s define a_s=(Y+D)/(X+U). Its extinction probability is a_s/r + O(r⁻²). For a two-mutant state z the leading coefficient at order r⁻² is

    c_z = [Y a_(z−e₁) + D a_(z−e₂)]/(X+U),

omitting zero-rate terms. The second-order coefficient for extinction from a singleton is then

    d_s = [X c_(s+e₁) + U c_(s+e₂)]/(X+U) − a_s².

These are the first-step equations on the jump chain. In the variable 1/r its transient matrix is analytic at zero and strictly upward there, so the inverse system is analytic. Extinction from k mutants starts at order at least k because each downward step contributes a factor 1/r. The well-mixed extinction probability is 1/r + O(r^(−N)) for these orders.

The mean of a_s is one. The mean of d_s, hence the leading gap coefficient at order r⁻², is

    2(b−1)²(b+2)²(b²+2b−2) /
    [b(b²+2b+2)(b³+3b²+2b−2)(2b³+3b²+b−2)].

This is positive for b≥3. For the two identities multiply by N, by the product of (X+U)² over the two singleton states and three two-mutant states, and by the formula's displayed denominator. Each rate has b-degree at most three, so these cleared identities have degree at most 41. The checker tests 61 distinct integers b from 3 through 63 by exact arithmetic.
