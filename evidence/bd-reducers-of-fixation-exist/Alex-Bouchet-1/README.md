# When does a four-vertex star reduce Bd fixation?

[Problem](https://lefttosolve.com/biology/p/bd-reducers-of-fixation-exist) · [Allen et al., 2020, Discussion](https://doi.org/10.1371/journal.pcbi.1007529)

**Result.** With uniform singleton initialization, a four-vertex star can strictly reduce fixation on both sides of neutrality. For arbitrary positive real weights we determine exactly which stars work. The feasible reducers form a closed interval of shapes up to scaling and permutations. Its upper endpoint still gives strict reduction at every finite positive fitness except one.

**What the interval [1,1] certifies.** The problem requests a rational witness. Section 1 supplies an integer-weighted cycle with a separate exact certificate. Section 2 is the additional result on stars, whose weights in our examples are algebraic. Existence was already addressed by [PR #17](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/17). [PR #164](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/164) discusses minimum order. The cycle falls within the families of [desk candidate #1649](https://github.com/thatoneguy006/left-to-solve-biology/tree/18d4aee68046ccbeae8cfded6d1a2a180676dd98/evidence/bd-reducers-of-fixation-exist/thatoneguy006-1) and [PR #284](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/284). A star has a unique center and has no fixed-point-free automorphism. The star calculation uses the full labelled chain and makes no symmetry assumption on the three individual edge weights.

## 1. A rational witness and its independent checks

Use undirected edges $01,13,32,20$ of weights $96,60,5,60$, respectively. There are no other edges or loops. The weighted degrees in vertex order are $156,156,65,65$. Define

$$
P(r)=3042+8788r+17229r^2+16155r^3+17229r^4+8788r^5+3042r^6.
$$

The exact fixation probability and the gap are

$$
\Phi_G(r)=\frac{r^3(6084+17576r+26953r^2+17576r^3+6084r^4)}
                 {2(1+r)P(r)},
$$

$$
\Delta(r)=\frac{r^3}{1+r+r^2+r^3}-\Phi_G(r)
         =\frac{1421r^5(r-1)^2}{2(1+r)(1+r^2)P(r)}.
$$

Every denominator factor is strictly positive on $r>0$. After the displayed positive factors on each open interval are removed, the residual numerator has the degree-zero Bernstein vector $[1421]$. At neutrality the two probabilities are $1/4$.

### Construction shared by the two calculations

In a nonempty proper mutant set, a directed edge $i\to j$ across the cut changes the type at $j$ at rate $w_{ij}/d_i$ times the fitness of $i$. The common fitness normalization and all no-change events cancel in the first-step equations. Put the sum of rates on the diagonal of $M$ and subtract the corresponding rates in columns of transient destinations. Let $b$ contain the rates into the all-mutant state. The all-resident state contributes zero. With $\ell$ the indicator of the four singleton states, define

$$
D=\det M,\qquad
B=\det\begin{pmatrix}M&-b\\ \ell^T&0\end{pmatrix},\qquad
\Phi_G=\frac{B}{4D},\qquad H=4r^3D-(1+r+r^2+r^3)B.
$$

Indeed $Mf=b$ and the bordered determinant equals $D\ell^T f$. For positive fitness each transient state can reach absorption along a finite path of positive probability by connectivity. Finiteness gives a common bound on the number of jumps and a positive lower bound on the chance of absorption within that bound. The transient jump matrix $J$ therefore has spectral radius below one. Factoring out the positive exit rates leaves $I-J$, with positive determinant by continuity of $\det(I-uJ)$ from $u=0$ to $1$ without zeros. Thus $H$ has the sign of $\Delta$.

For the cycle we multiply the rates by the least common multiple of the degrees. Each determinant has at most 14 nonconstant rows, each affine in $r$. Cross-multiplication of the proposed formula has degree at most 21. The program checks it at 22 distinct positive integers, then checks the gap identity coefficient by coefficient. A second implementation solves the full 16-state system with fitness normalization and self-transitions at 20 distinct reproducibly sampled rationals, ten on either side of one. The polynomial identity establishes the universal claim independently of this sampling.

## 2. Classification of three-leaf stars

Normalize the three edge weights to $x+y+z=1$ with $x,y,z>0$. These are exactly the probabilities used by the center to choose a leaf. A reproducing leaf always replaces the center. Set

$$
S=xy+xz+yz,\qquad T=xyz,
$$

$$
A(S,T)=9S^3+3S^2T+24S^2+7ST^2-68ST-3T^3+60T^2-80T,
$$

$$
L(S,T)=S^2-ST-10S+12T+2.
$$

**Criterion.** A positive weighted star is a strict reducer if and only if

$$
A(S,T)=0\quad\text{and}\quad L(S,T)\ge 0.
$$

The equality is exact. Rounding a weight can destroy tangency and change the sign arbitrarily close to neutrality.

### Determinant identity and its degree bounds

Use the center probabilities directly without rescaling rows. The program reconstructs the following identity in $S,T,r$ and checks every coefficient.

$$
H=r^3(r-1)(3r+1)\left[8(3S-T+8)A(S,T)+(r-1)\sum_{j=0}^9 q_j(S,T)r^j\right],
\qquad q_9=16T L(S,T).
$$

To see why reconstruction is exact, temporarily let the three center rates be independent variables. Permuting leaves simultaneously permutes rows and columns, preserving both determinants. The symmetric polynomial $H$ has weight-variable degree at most 14 and fitness degree at most 17. By the fundamental theorem of symmetric polynomials its expression in the elementary invariants has weighted degree at most 14, with weights 1, 2 and 3. After setting the first invariant to 1, the monomials $S^iT^j$ with $2i+3j\le14$ span the answer. The program uses as many evaluation points as monomials, verifies invertibility by exact elimination and interpolates at $r=0,\ldots,17$. Some interpolation points have negative formal weights. The calculations there involve determinants only, without interpreting them as probabilities. The program recovers the coefficients of the $q_j$ by triangular subtraction and checks that every residual coefficient is zero.

Since $0<S\le1/3$ and $0<T\le1/27$, the factor $3S-T+8$ is positive. If $A\ne0$, the gap changes sign at one. If $A=0$ and $L<0$, the gap is negative for all sufficiently large $r$. For sufficiency it remains to show that on the feasible part of $A=0$ where $L\ge0$, all $q_0,\ldots,q_8$ are positive. This will include the case $q_9=0$.

### Locating the feasible part of the curve

For $0<S\le1/3$, the polynomial $A(S,T)$ has a unique root $\tau(S)$ in $(0,1/25)$. Indeed $A(S,0)>0$, and $A(S,1/25)<0$ by bounding each positive term at $S=1/3$ and dropping $-68ST-3T^3$. Also

$$
A_T=3S^2+14ST-68S-9T^2+120T-80<0
$$

even for $-1\le T\le 1/8$ in this $S$ range. Thus $\tau$ is continuous. The only possible weights up to permutation are the roots of $u^3-u^2+Su-\tau(S)=0$. Its discriminant is

$$
C=S^2-4S^3-4T+18ST-27T^2.
$$

Feasibility is equivalent to $C\ge0$. This gives three real roots with multiplicity. Since the product is positive, the only other possibility would be two negative roots $-a,-b$ and a third $1+a+b$, which would give $S=ab-(a+b)(1+a+b)<0$.

The program computes the exact elimination identity

$$
\operatorname{Res}_T(A,C)=-192S^2(S^2+12S+28)\,g(S),
$$

$$
g(S)=3S^5+81S^4-1211S^3+4060S^2-1758S+193.
$$

On $[0,1/3]$, $g''>0$ and the two roots $\alpha,\beta$ lie in $(0.18,0.19)$ and $(0.30,0.31)$. The program checks these brackets and the signs of $C(S,\tau(S))$ at $0.18,0.20,0.31$, respectively negative, positive, negative. Every zero must also be a zero of the resultant. Continuity now proves the feasible interval is exactly $[\alpha,\beta]$, including both repeated-root cases.

### Sharp threshold and all positive fitnesses

Write $T_0=(10S-2-S^2)/(12-S)$, which lies between $-1$ and $1/8$. Then $L=(12-S)(T-T_0)$. Monotonicity in $T$ and the identity

$$
(12-S)^3 A(S,T_0)=-8f(S),
$$

$$
f(S)=2S^6-68S^5+748S^4-2274S^3-5754S^2+16065S-3243
$$

give $L(S,\tau(S))\ge0$ exactly when $f(S)\le0$. The program verifies $f'>0$ on $[0,1/3]$ and a root $\gamma$ in $(0.22,0.23)$. We are left with $S\in[\alpha,\gamma]$, contained in $[0.18,0.23]$.

For each $j=0,\ldots,8$, the program proves $\operatorname{Res}_T(A,q_j)$ is nonzero throughout this larger closed interval. At $S=1/5$ an exact rational bracket for $\tau$ gives a positive lower bound for each $q_j$. A sign change on the interval would hence imply a common root, contradicting the resultant check. Consequently all nine coefficients are strictly positive. Together with $q_9\ge0$ this proves the criterion, including the upper endpoint $\gamma$.

The normalized family up to permutation is therefore the closed interval $[\alpha,\gamma]$, approximately $[0.18279918,0.22073246]$. At $\alpha$ two weights coincide. At $\gamma$ the top coefficient vanishes and $q_8$ remains positive. Above $\gamma$, tangency alone no longer suffices.

### Two examples and the rationality boundary

* Fix $S=1/5$. Take the unique root $T$ in $(0,1/25)$ of $375T^3-7675T^2+11685T-129=0$. The three weights are the roots of $u^3-u^2+u/5-T=0$. They lie respectively in $(0.104,0.105)$, $(0.141,0.142)$ and $(0.754,0.755)$. The cubic for $T$ has no root modulo 29 and retains degree three there, so $T$ is irrational. These weights give a reducer with three edges and three distinct weights.
* With two equal normalized weights $x,x,1-2x$, the tangency polynomial becomes $8x^2(x^2-2)(3x^5-15x^4+19x^3-28x^2+12x-1)$. The quintic changes sign between $0.10$ and $0.11$. Any root there gives $S=2x-3x^2<0.22$ and hence a reducer. The rational root test excludes all four candidates $\pm1,\pm1/3$. Thus a star in this family with a repeated weight cannot be a rational-weight reducer.

There is a second rationality obstruction at the opposite endpoint. A rational root of the primitive integer polynomial $f$ for $\gamma$ would have reduced denominator dividing 2. None lies in $(0.22,0.23)$. Since rational normalized weights give rational $S$, the upper endpoint is also impossible with rational weights. Consequently any rational three-leaf star reducer would have three distinct weights and would lie **strictly inside** $(\alpha,\gamma)$.

The calculation leaves open whether such a rational interior point exists. It makes no statement about biological treatment outcomes.

### Exact arithmetic and audit

Run `python3 -I -S run.py` under Python 3.12. Only the standard library is needed. The last line is the existence interval. All evaluated determinants use integer elimination with checked exact divisions. For a polynomial $p(S,T)$ of degree $n$ in $T$ and degree $m$ in $S$, the Sylvester determinant with $A$ has degree at most $3n+3m$ in $S$ by counting rows. The program interpolates from one more point than that bound and keeps fixed matrix sizes even if a leading coefficient vanishes at a grid point. A nonzero resultant precludes common roots. No converse is required.

For each univariate sign check on $[a,b]$ the program expands $(1+u)^d p((a+bu)/(1+u))$ for $d\ge\deg p$. Coefficients of one strict sign certify that sign on the whole closed interval, including both endpoints. These are Bernstein coefficients times positive binomial factors. Root brackets for $\tau$ use 50 exact bisections followed by outward bounds on individual monomials. Printed approximations are explanatory only.

This contribution was developed with Codex (GPT-6). Exploratory algebra used SymPy and numerical exploration used NumPy. Neither is used by the certificate. The labelled determinant approach follows the earlier submissions linked above.
