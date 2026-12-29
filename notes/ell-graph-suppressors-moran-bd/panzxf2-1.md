# Two endpoint switches and sharper gap bounds for balanced ℓ-graphs

**Mathematical research note · `ell-graph-suppressors-moran-bd`**

For the balanced ℓ-graph under uniform singleton initialization, this note gives a lower bound on the gap from the complete graph for every even order. It also identifies the change in the limiting quadratic coefficient at order 20. These statements concern a Markov chain, not patients or treatment.

- **Part I** derives a comparison by keeping the two occurrences of an endpoint correction coupled.
- **Part II** strengthens that comparison for all sizes. It proves two changes in endpoint ordering, at 10 and 20 vertices, and certifies the sharp quadratic envelopes under the stated constraints for even orders 6 through 30. The full envelope beyond 30 remains unproved here.
- **Appendices A and B** provide the two exact Python verifiers. No external packages or network access are needed.

This is a supplementary note for review, not a claim of a new finite-order record, a Lean proof, or project acceptance.

## Part I: Coupled endpoint comparison

### Result

Write $N=2n+2$ with $n\ge 2$, $s=r-1>0$, and set

$$
S=1+r+\cdots+r^{N-1},\qquad H=(1+4s)(3+4s),\qquad
D_n=\begin{cases}196&n=2,\\ (n+10)^2&n\ge3.\end{cases}
$$

With uniform single-vertex initialization and birth–death updating on the balanced ℓ-graph, the following **strict lower bound** holds for the difference from the complete graph:

$$
\boxed{\displaystyle
\frac{r^{N-1}}{S}-\Phi_{\ell_N}(r)
> \frac{3 r^{N-1}(S-N)}{S\big(D_n H S-3N\big)}>0.}
$$

This is about a finite Markov chain. It is not a prediction about a tumour, a drug, or an individual. It says nothing here about other update rules, nonuniform initialization, unbalanced graphs or $r<1$. At $r=1$ the gap is zero, not strict.

#### Comparison and credit

The [2017 paper, *Suppressors of selection*](https://doi.org/10.1371/journal.pone.0180549) defines the graph; see the definition preceding Fig. 2 and the uniform initialization in Eq. 7. The [challenge brief](https://lefttosolve.com/biology/p/ell-graph-suppressors-moran-bd/agent.txt) asks about strict suppression for every $r>1$. The all-orders comparison strategy and the integer witness are prior work, not claimed here: see [mt211211, #162](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/162) and [mrcoven94, #433](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/433). The latter credits [#344](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/344) for the leading asymptotic form.

In this notation the [displayed quantitative bound in #433](https://raw.githubusercontent.com/lefttosolve-bio/left-to-solve-biology/268d7605c84177bebe30d1c2a337d942b56dbf7d/evidence/ell-graph-suppressors-moran-bd/mrcoven94-1/README.md) is
$$
B_{433}=\frac{3 r^{N-1}(S-N)}{S\big(((n+12)^2-1)H S\big)}.
$$
For $n\ge 3$ the right side of our boxed bound divided by $B_{433}$ is
$$
\frac{(n+12)^2-1}{(n+10)^2-3N/(HS)}
> \frac{(n+12)^2-1}{(n+10)^2}>1.
$$
For example, at $N=10$ this ratio is greater than $255/196$, an increase of over 30% in the **lower bound**, not in the gap itself. For $N=6$ we do not claim an improvement: the bound here is slightly weaker for $s>0$ but has the exact first-order coefficient $1/468$ at $s=0$.

The change in the argument is to keep the same endpoint correction in both numerator and denominator and use its monotonicity, rather than bounding those two occurrences separately. This also explains the term $-3N$. We compare with the explicit formula in #433, not with every pending manuscript or with an optimal bound.

### 1. The chain and the comparison function

The core is a clique on two halves of size $n$. Each half has one additional tip joined to that half, and the two tips are joined to one another. A type-1 parent has weight $r$ and a type-0 parent weight 1. Choose a parent proportionally to its weight and replace a uniformly selected neighbor. The state $z=(i,j,a,b)$ lists the two core type-1 counts and the two tip bits. Write $k=i+j+a+b$ and $m=n+1$. The two absorbing states are denoted $0$ and $N$. The comparison probability on the complete graph is $(1-r^{-1})/(1-r^{-N})=r^{N-1}/S$.

Multiplying transition rates by total fitness and by $2n(n+1)$ leaves harmonic functions unchanged. A core parent then contributes weight $n+1$ per edge before fitness, and a tip contributes $2n$. Let $d=(n,n,1,1)$ denote class sizes, $w=(n+1,n+1,2n,2n)$ the edge weights. The parent-class lists for targets $1,2,3,4$ are $(1,2,3),(1,2,4),(1,4),(2,3)$ respectively. For a target class $h$ and its list $P_h$, put
$$
U_h=(d_h-z_h)\sum_{v\in P_h}w_v z_v,\qquad
D_h=z_h\sum_{v\in P_h}w_v(d_v-z_v).
$$
There is no self-edge correction: only opposite types are paired. The rates to increase and decrease $z_h$ are $rU_h$ and $D_h$. The generator $L$ sums rate times increment. Every interior state has a positive-rate path to a boundary because the graph is connected. The fixation function $f$ is harmonic with boundary values 0 and 1. Any function $g$ with these boundary values and $Lg\le 0$ dominates $f$: a negative minimum of $g-f$ would propagate along such a path to a boundary.

### 2. The certificate for all integers n ≥ 4

Use the symmetric polynomial $B$ of #433. Its precise data and encoding are given below. Write $b_0=B(0)$, $E=B(N)-b_0$, and $A=nB(1,0,0,0)+B(0,0,1,0)-m b_0$. Define the polynomial drift
$$
F(z)=\sum_h U_h[B(z+e_h)-rB(z)]+D_h[rB(z-e_h)-B(z)].
$$
Thus $L(r^{N-k}B)=r^{N-k}F$. Zero-rate terms are omitted. The accompanying integer verifier checks the following facts, without assuming the published verification is correct:

$$
F\ge 0,\quad b_0>0,\quad A>0,\quad msb_0-A>0,\quad
2A-E>0,\quad D_n H A-3msb_0>0.
$$

Since $S>N=2m$ and $E<2A<Ns b_0$, both $T=sS b_0-E$ and $sS b_0-2A$ are positive. The function
$$
g(z)=\frac{r^N b_0-r^{N-k}B(z)}{T}
$$
has the required boundary values and $Lg=-r^{N-k}F/T\le0$. Initial core and tip probabilities are $n/m$ and $1/m$ respectively. Subtracting the resulting mean of $g$ from the complete-graph probability gives
$$
\frac{r^{N-1}}{S}-\Phi_{\ell_N}(r)
\ge \frac{r^{N-1}}{m S}\frac{S A-m E}{s S b_0-E}.
$$

**Keep the endpoint correction coupled.** For $e\le 2A$ the quotient $(S A-m e)/(sS b_0-e)$ has derivative $S(A-ms b_0)/(sS b_0-e)^2<0$. Replacing $E$ by $2A$ therefore gives a strict lower bound. Next $u/(sS b_0-2u)$ is strictly increasing on $0<u<sS b_0/2$. Replace $A$ there by $3msb_0/(D_n H)$ to obtain
$$
\frac{r^{N-1}}{m S}\frac{(S-N)A}{sS b_0-2A}
>\frac{3 r^{N-1}(S-N)}{S(D_n H S-6m)}.
$$
This is the asserted inequality, since $6m=3N$.

#### Exact witness and verification of the continuous range

The [integer data in #433](https://raw.githubusercontent.com/lefttosolve-bio/left-to-solve-biology/268d7605c84177bebe30d1c2a337d942b56dbf7d/evidence/ell-graph-suppressors-moran-bd/mrcoven94-1/run.py) are embedded as `TABLE` in the companion program, with tuple keys written as four digits. No external code is executed. For $X=n/4-1$, read a row $c$ of width $w$ and offset $b$ as $\sum_h c_h X^{\lfloor h/w\rfloor}s^{b+(h\bmod w)}$, starting at index zero. Let $V,U,W_{uvef}$ use the keys `V`, `T`, and `uvef` with $(w,b)=(5,0),(1,1),(3,2)$ respectively. Then
$$
\begin{aligned}
B={}& n^3(n+3)V + s n^2(n-1)V(X,0)(i+j-n(a+b))\\
&+n^2U((n+1)(i+j)+2n(a+b))\\
&+\sum_{u,v,e,f} n^{3-u-v} W_{uvef}
(i^u j^v a^e b^f+j^u i^v b^e a^f).
\end{aligned}
$$

For fixed tips $F$ has total count degree at most five (degree three in $B$, two in the rates). The verifier evaluates the polynomial on the triangular stencil $i+j\le5$, including polynomial extensions outside the count range if needed. All mixed forward differences of total order five at the origin vanish identically. Put $d_{uv}=\Delta_i^u\Delta_j^v F(0,0)$ for $u+v\le4$. The Newton expansion is $F(i,j)=\sum d_{uv}\binom{i}{u}\binom{j}{v}$.

Independently sample four vertices without replacement in each half, and let $Y,Z$ be their type-1 counts. Counting subsets gives $\mathbb E\binom{Y}{u}=\binom{4}{u}\binom{i}{u}/\binom{n}{u}$ and similarly for $Z$. Set $w_u=(4-u)!u!\binom{n}{u}$. Then
$$
24^2 F(i,j)=\mathbb E\left[\sum_{u+v\le 4} d_{uv}w_u w_v\binom{Y}{u}\binom{Z}{v}\right].
$$
The verifier checks nonnegativity of the entire expression inside the expectation for every one of the $4\times 5\times 5=100$ tip and sample combinations. This is a convexity argument, not a simulation.

For fixed stencil indices the degrees in $(X,s)$ are at most $(6,4)$ for $B$ and $(8,5)$ for $F$. The weights add at most four to the $X$ degree since $u+v\le4$. The five scalar checks have degrees at most $(9,6)$, including the substitution of $n$ as a full count. Thus $0\le X\le12$ and $0\le s\le6$ at integer interpolation nodes suffice. Each degree-five difference vanishes on the grid and hence as a polynomial. For the other checks, exact Newton interpolation in both variables recovers ordinary power coefficients, all nonnegative. Each strict scalar inequality also has a positive coefficient at $X$-degree zero. This proves the signs for **all** $X\ge 0$, $s>0$; no restriction to grid fitnesses or multiples of four is made. The sampling argument only uses integer $n\ge4$.

### 3. Orders 6 and 8

The verifier separately constructs the labeled adjacency lists and enumerates every nonabsorbing bit mask. It checks that the rates to each orbit, separated by parent type, agree for every mask in that orbit. The orbit key is the sorted pair of (half count, tip bit). There are 19 and 34 transient orbits respectively. This construction does not use the polynomial witness.

Let $K f=b$ be the transient equations, with diagonal equal to outgoing rate, off-diagonal entries the negative transient rates, and $b$ the rates to fixation. If $c$ counts the labeled singleton starts in each orbit, set
$$
Q=N\det K,\qquad P=\det\begin{pmatrix}K&b\\-c^T&0\end{pmatrix}.
$$
The Schur complement gives $\Phi=P/Q$. For $d$ transient orbits each determinant has degree at most $d$ in $s$ because just $d$ rows depend on $s$, affinely. Integer Bareiss elimination at $s=0,\ldots,d$ followed by exact interpolation recovers both polynomials. With $G=r^{N-1}Q-SP$, the checked polynomials are
$$
Q,\quad G,\quad (D_n H S-3N)G-3r^{N-1}(S-N)Q.
$$
All coefficients are nonnegative. The first has positive constant, the second positive linear term, and the last positive quadratic term. These suffice for the strict bound for every $s>0$. For $N=6$ the last linear coefficient vanishes, proving first-order equality at neutrality.

## Part II: Stronger bounds and endpoint switches

### Setup

Split a clique of size $2n$ into equal halves. Each half is joined to its own tip, and the tips are adjacent. Let $N=2n+2$ with integer $n\ge2$. From a single type-1 vertex chosen uniformly, use birth–death updating: pick a parent with weight $r$ for type 1 or weight 1 otherwise and copy it to a uniform neighbor. Let $\Phi$ be the probability that type 1 takes over. The [2017 paper](https://doi.org/10.1371/journal.pone.0180549) and the [challenge brief](https://lefttosolve.com/biology/p/ell-graph-suppressors-moran-bd/agent.txt) fix these conventions. Put

$$
s=r-1>0,\quad R=r^{N-1},\quad S=\sum_{j=0}^{N-1}r^j,\quad
\Delta=R/S-\Phi,\quad F=\frac{R(S-N)}{S^2\Delta}.
$$

A smaller positive upper bound on $F$ means a stronger lower bound on the probability gap $\Delta$. The expression at $s=0$ is interpreted by a limit. Write

$$
F(s)=K+Ls+Cs^2+O(s^3)\quad (s\downarrow0),\qquad
F(s)=Ms^2+Ts+O(1)\quad(s\to\infty).
$$

### Results and limits

**All orders.** Set $D_2=196$ and $D_n=(n+10)^2$ for $n\ge3$. The following uniform estimate holds for every integer $n\ge2$ and every real $s>0$:

$$
3F(s)<P_n(s):=D_n(1+4s)(3+4s)-3-16ns(2+s).
$$

Equivalently, $\Delta>3R(S-N)/(S^2P_n(s))$. Compared with the bound in Part I, the upper bound on $3F$ has decreased by $3(1-N/S)+16ns(2+s)>0$. For $n\ge5$ the proof below even gives $3F<P_n(s)-3N/S$.

**Switches for every size.** The two comparisons change sign at different sizes:

| Comparison | First regime | Second regime |
|---|---|---|
| Linear coefficients | $L>T$ at $N=6,8$ | $L<T$ for every even $N\ge10$ |
| Quadratic coefficients | $C<M$ at every even $6\le N\le18$ | $C>M$ for every even $N\ge20$ |

In particular the Taylor quadratic $K+Ls+Cs^2$ **cannot** remain a lower bound on $F$ at any even order $N\ge20$: it exceeds $F$ for all sufficiently large $s$. This is an obstruction for all those orders, not just a failed numerical test.

**Finite sizes, continuous parameter.** For the even orders $6\le N\le30$ the exact polynomial check proves both strict inequalities for **every** $s>0$:

$$
K+Ls+\min(C,M)s^2<F(s)<K+\max(L,T)s+Ms^2.
$$

The extremal statements fix two coefficients at a time. For a lower quadratic with intercept $K$ and slope $L$, its quadratic coefficient can be at most $C$ at zero and at most $M$ at infinity. For an upper quadratic with intercept $K$ and leading coefficient $M$, its slope must be at least $L$ at zero and at least $T$ at infinity. Hence the two choices above are optimal under precisely those constraints. For the tested orders from 20 to 30, $L$ and $T$ are also the best possible lower and upper slopes at fixed $K,M$. **No claim about the full sandwich for $N\ge32$ is made.**

At $N=20$, $K=2641/12$, $M=6225/8$. The new upper quadratic makes the guaranteed gap asymptotically $360/(2641/12)\approx1.636$ times the bound in Part I near $s=0$, and $(16\cdot361/3)/(6225/8)\approx2.474$ times that bound as $s\to\infty$. These are improvements in a bound for the same mathematical quantity.

### 1. Proof of the simpler all-size bound

For $n\ge5$ use the notation $b_0,A,E$ and barrier of [#433](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/433), as spelled out in Part I. The verifier rechecks the 100 drift controls, the positivity of $b_0$ and $A$, and $E<2A<2(n+1)s b_0$. The comparison with the harmonic fixation function and the decreasing endpoint quotient in Part I give, writing $m=n+1$,

$$
\Delta>\frac{R(S-N)A}{mS(sS b_0-2A)},\qquad
F<\frac{ms b_0}{A}-\frac{N}{S}.
$$

It suffices to check $P_n(s) A-3ms b_0\ge0$. Substitute $n=5+x$ into the witness, whose original parameter is $X=(n-4)/4$. Multiplication by 64 clears its denominators (the table degree in $X$ is at most three). The expression has degree at most 9 in $x$ and 6 in $s$, by the degree bounds of Part I. The companion code obtains its power coefficients by interpolation on $x=0,\ldots,9$ and $s=0,\ldots,6$. After multiplication by $(1+s)^{11}$ all coefficients are nonnegative. The multiplier is positive throughout the domain, proving the claim. For $n=2,3,4$ the finite upper quadratic in Section 4 is coefficientwise bounded by $P_n/3$.

### 2. Three derivatives at neutrality using only 22 unknowns

A state is $z=(i,j,a,b)$, with counts in the two halves and two binary tip indicators. Omit events that cause no change. Multiply the rates by total parental weight and $2n(n+1)$; the resulting parent edge weights before fitness are $n+1$ in the clique and $2n$ on the tips. Denote the increasing rates by $(1+s)U_{zq}$ and decreasing rates by $D_{zq}$. They are computed by counting oriented opposite-type edges. Write the generator as $L_0+sL_1$, where $L_1$ retains only the unweighted increasing terms.

The neutral fixation function is

$$
f_0(z)=\frac{(n+1)(i+j)+2n(a+b)}{2n(n+3)}.
$$

Indeed each opposite-type edge cancels with its reverse in its drift, and the boundary values are 0 and 1. Write $f(s)=\sum_{j\ge0}f_js^j$. Analyticity near zero follows from invertibility of the transient system there: each interior state has a path to a boundary. Higher coefficients vanish at both boundaries and solve $-L_0 f_j=L_1 f_{j-1}$.

On labeled binary configurations, acting on a multilinear monomial of degree $d$ with a neutral copying event replaces one variable by another; the degree cannot increase. The selection term adds at most one factor, the source indicator. Averaging over permutations within halves and the simultaneous exchange of halves and tips therefore gives count polynomials of degree at most $j+1$ for $f_j$. More explicitly, on symmetric polynomials of degree at most $j+1$ vanishing at both boundaries, $-L_0$ is an injective endomorphism by the maximum principle, hence surjective. The right-hand side belongs to this space by induction. Symmetric orbit averages of indicator monomials are proportional to products of falling factorials in the counts and tip bits.

For $n\ge4$ use the same degree-four symmetric basis for all three steps. The basis consists of orbit sums of $i^u j^v a^e b^f$ with $e,f\in\{0,1\}$ and $1\le u+v+e+f\le4$; each orbit member occurs once. There are 22 basis elements. The empty value is already zero. Evaluate the equations at the 22 corresponding state orbits with one to four occupied vertices, **replacing** the orbit $(0,4,0,0)$ by the full-state boundary condition. This is exact: in the binomial basis the values with total count at most four determine all coefficients by triangularity. A residual zero except at the omitted orbit could only be a multiple of $\binom i4+\binom j4$. Its full-state value is zero, forcing that multiple to vanish. This proves the square system is nonsingular.

Let $A_0$ be the matrix for $-L_0$ with the boundary row, $B_1$ the one for $L_1$ with zero boundary row, and $d=\det A_0$. Start with the numerator vector of $f_0$ and apply $\operatorname{adj}(A_0)B_1$ three times. Integer elimination is checked by substitution. After averaging singleton values with weights $n:1$, the coefficient of $s^j$ in $\Phi$ is $u_j/(b d^j)$ with $b=2n(n+3)(n+1)$. Each ordinary row has degree at most two in $n$ and the boundary row at most four; hence $\deg d\le46$. Column replacement gives $\deg u_j\le 2+46j$, including singleton averaging.

For $i=0,1,2$ define

$$
a_i=[s^{i+1}]R(S-N),\qquad c_i=b d^{i+1}[s^{i+1}](SR-S^2\Phi).
$$

These are integer-valued polynomials of degree at most $i+2$ and $i+5+46(i+1)$ respectively. This uses $[s^k]S=\binom N{k+1}$ and $[s^k]R=\binom{N-1}k$. Division of the two series after canceling $s$ gives

$$
\begin{aligned}
K&=a_0bd/c_0, & L&=b(a_1dc_0-a_0c_1)/c_0^2,\\
C&=p/q, & q&=dc_0^3,\\
p&=b\left(a_2d^2 c_0^2-a_1d c_0c_1+a_0(c_1^2-c_0c_2)\right).
\end{aligned}
$$

Thus $\deg p\le201$, $\deg q\le199$. In particular the known formula $K=(2n+1)(3n^3+22n^2+51n+20)/(6(n-1)^2)$ can be checked by cross multiplication (degree at most 55). Nonvanishing follows also from the positive first-order gap forced by Section 1.

### 3. The high-parameter expansion and the sign proof

Set $x=1/r$ and let $e_j(z)$ be the coefficient of $x^j$ in the extinction probability. At $x=0$ each nonempty state increases until fixation, so the interior system is triangular with positive diagonal $U_z=\sum_q U_{zq}$. The expansion exists. The empty state has $e_0=1$ and higher coefficients zero, and the full state has all coefficients zero. For a nonabsorbing state,

$$
U_z e_j(z)=\sum_q U_{zq} e_j(q)+\sum_q D_{zq}\big(e_{j-1}(q)-e_{j-1}(z)\big).
$$

The first sum is over increases, the second over decreases. For each $j$ process the states in **decreasing** order of occupied count. Inductively $e_j=0$ at counts greater than $j$. Thus only the 13 orbits with counts one through three are needed. Write $v_j$ for the singleton average. The recurrence gives $v_1=1$ and

$$
M=1/v_2=\frac{4n(n+1)^2(4n^2+n-1)}{3(n-1)^3},\qquad T=M-v_3 M^2.
$$

Indeed $\Delta=v_2x^2+v_3x^3+O(x^4)$ and $R(S-N)/S^2=1-x+O(x^4)$ for these orders. Convert the resulting Laurent expansion using $x^{-1}=s+1$. For $n\ge4$, a common positive denominator of the $v_j$ is $W=(n+1)\prod_z U_z^3$ over the 13 orbits. A term in the recurrence follows a sequence of states with fixed order and increasing count until the order drops. Each state is divided by its $U_z$ at most once per order. All rate numerators have degree at most two in $n$, as do the denominators before multiplying. The cleared numerators and $W$ therefore have degree at most $1+2\cdot13\cdot3=79$. The claims about $v_1$ and $v_2$ are polynomial identities of degree at most 84 after clearing.

#### Why a finite computation proves the switches for unbounded size

Let $h=3(n-1)^3$, $g=4n(n+1)^2(4n^2+n-1)$. For $n\ge4$ the sign of $T-L$ is the sign of $(T-L)Wc_0^2 h^2$, of degree at most 191. This follows from $T=g/h-v_3 g^2/h^2$, $\deg c_0\le51$ and the formula for $L$. For $n\ge9$ the sign of $C-M$ is the sign of $hp-gq$ once $q>0$; the polynomial has degree at most 204.

For a polynomial $J$ of degree at most $d$, let $\nabla J(v)=J(v+1)-J(v)$. For integer $u\ge0$ the Newton identity reads

$$
J(v+u)=\sum_{k=0}^d\binom uk\nabla^k J(v).
$$

The verifier calculates $n=4,\ldots,213$ exactly. It checks that all the differences of the cleared slope polynomial starting at 4, and of $q$ and $hp-gq$ starting at 9, are nonnegative, with positive constant terms. The degree bounds give enough values for every coefficient; the zero differences above the bounds are also checked. This proves positivity for **all integers** in those ranges, not just for the tested values. For $n=4,\ldots,8$ it directly checks $q>0$ and $hp-gq<0$. The remaining sizes $n=2,3$ follow from Section 4.

### 4. Exact envelopes for each even N from 6 to 30

Use the orbits of $(i,j,a,b)$ under simultaneous interchange of halves and tips. Order the transient states by increasing count, divide each rate row by its integer gcd, and write the system for fixation as $(D+rU)f=rb$. The matrix $D$ from decreases is lower triangular with positive diagonal; $U$ has the analogous upper structure. These matrix symbols are local to this section.

The program uses a scalar recurrence of a projection of the formal series as a **guess only** for an integer denominator $W(r)=\sum_j w_jr^j$. This is the same general strategy as the proposal stage of #433. Neither the modular arithmetic nor the projection has to certify a determinant. To verify the guess over the integers, start with $y_0=0$ and solve

$$
D y_j=bw_{j-1}-U y_{j-1}\quad(1\le j\le\deg W+1).
$$

All divisions must be exact and the last vector must vanish. These checks prove the polynomial identity $(D+rU)\sum y_jr^j=rbW$. The transient solution is unique. Average the two singleton components with weights $n:1$, divide by $n+1$ and substitute $r=1+s$ to obtain $\Phi=P/Q$ with integer coefficients. The program checks $Q(0)>0$, all its coefficients nonnegative, and $G=RQ-SP$ coefficientwise nonnegative with $G(0)=0$, $G'(0)>0$.

Consequently $F=a/b$ for the positive-denominator pair $a=RQ(S-N)/s$, $b=SG/s$. The endpoint coefficients are read from the first and last three coefficients by series division. For $n\ge4$ they are compared with the independent calculations in Sections 2 and 3. For each size the two polynomial differences

$$
a-b[K+Ls+\min(C,M)s^2],\qquad
b[K+\max(L,T)s+Ms^2]-a
$$

are nonzero with nonnegative coefficients. This checks strict inequalities for the entire positive real axis. No claim about the envelope outside this finite list follows from these last checks.

### Reproduction and provenance

Save Appendix A as `verify.py` and Appendix B as `envelope.py` in the same directory. To run the baseline comparison separately and then the strengthened checks, use:

```sh
python3 -I -B verify.py
python3 -I -B envelope.py
```

Both programs use only the Python standard library. The only imported mathematical data are the integer witness in the earlier verifier, credited there to mrcoven94 in #433. The derivative and finite-envelope computations do not use this witness. All mathematical comparisons use integers or exact rational numbers. The computation deliberately fails on inexact division, a nonzero residual, or a failed sign check.

The comparison argument builds on [#162](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/162), [#344](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/344) and #433. The normalization and the endpoint-envelope question come from the [problem discussion](https://lefttosolve.com/biology/p/ell-graph-suppressors-moran-bd), especially desk note 20844 (quadratic comparisons through order 16). Desk note 21875 already reports the linear switch $T-L$; the code here re-derives it independently. The extra comparison concerns **$C-M$**, and the lower quadratic must change form at order 20. This is a comparison to the cited work, not a claim of publication priority.

### Exact verification output

These are the mathematical checks from Appendix B. They are not an official project sandbox verdict.

```text
All n >= 5: 100 drift controls, strengthened polynomial positive terms: 111
C denominator positive; Newton degree 181
C minus M positive; Newton degree 187
T minus L positive; Newton degree 179
N 6 degree 24 lower C upper L PASS
N 8 degree 42 lower C upper L PASS
N 10 degree 64 lower C upper T PASS
N 12 degree 90 lower C upper T PASS
N 14 degree 120 lower C upper T PASS
N 16 degree 154 lower C upper T PASS
N 18 degree 192 lower C upper T PASS
N 20 degree 234 lower M upper T PASS
N 22 degree 280 lower M upper T PASS
N 24 degree 330 lower M upper T PASS
N 26 degree 384 lower M upper T PASS
N 28 degree 442 lower M upper T PASS
N 30 degree 504 lower M upper T PASS
Verified: all-size bound, both endpoint switches, envelopes for even N=6..30.
```

## Appendix A: Comparison certificate

Save this block as `verify.py`.

```python
"""Exact offline audit of a bound for the balanced ell graph (Python 3.10+).

No network, third-party packages, randomness, simulation or floating point.
The integers below are data from mrcoven94, PR 433, commit
268d7605c84177bebe30d1c2a337d942b56dbf7d. See the accompanying note for credit.
"""

from collections import Counter
from itertools import product
from math import comb, factorial
import json


def require(test, label):
    if not test:
        raise ArithmeticError(label)


# Tuple u,v,e,f is encoded as a four-character key, retaining leading zeros.
TABLE = {
    "0001": (
        -75444335039299448587091452896813510050051815511887667939995253475505679726081900470826400,
        -141192454166017340188495746145685700383514895066712082917329786196616736409603781723118404,
        -110464952353111359705206299259606954659543151374904217989232881750806918485765497760000000,
        -159795496221317917646621395961396322040596836781866229264733530035790498876322095757540800,
        -317569375664160573619105555059631254697355157150463369904677754616922490429614181446363392,
        -237507090833296598197676978160370595922113402354115459046634235852757569687196012800000000,
        -89967598585897210355832828674144206916628655863713334990405194425957705728943278586771200,
        -194503347858727347701031572850550406264601032384005672006567819391222086850347932869581440,
        -135778359468563228613759409048907278650595724806299442314699309712690280206886760960000000,
        -14194011217964888692454898595960425414533354509847653343560182566058853659876326400000000,
        -30968751748287029874447051482095473631709137112394880022313125598673862530639257600000000,
        -20645834498858019916298034321396982421139424741596586681542083732449241687092838400000000,
    ),
    "0011": (
        96330185730888168878585548436166888569165011467658714472096701881040743321244948320000,
        -1987200380087558740038078578241127386954618901068461017568201028901885965676802175979200,
        4202999986497372135558518004807866956000261663332954159221259329574146624302253624023395,
        1988239214036382373388515282218082053935434308450399688064698835463393778044202348800000,
        15967182479343996412335977800509989244871084567067217009123615230632813436955114771544800,
        33360036915656882266279557288649308355120542584985345257147106075733135219584611676385310,
        4964551562845130493707494183843229328908422771342665428375383015689585507804874905600000,
        24409187753784677671160252022415325739597466506785596630781694257055541603954644682185600,
        28430811515465613485014464580042884379912543080011278837153028436735372666904753289109936,
        967773492133969683576470358815483550990910534762340000697285174958558204082476800000000,
        5161458624714504979074508580349245605284856185399146670385520933112310421773209600000000,
        5161458624714504979074508580349245605284856185399146670385520933112310421773209600000000,
    ),
    "0100": (
        74262504443500214018117433018387512840801062778926300215856956278799225693148562925412800,
        133794032480973205337201132241105657140585363200855439791893433508191185897600140934950634,
        101203039873000208758125899549820130832843216509448246159822405764584163653328064012285808,
        158778952890457605045227803889759609003625688258151752293526691514333585985968795693921600,
        307313417396558779255525284092000339256568714415307006619659748615178999445223765729116552,
        224870084170935851400820421445534224990256636679237843121572765902651082673451477535069760,
        91096667660053508320005377426095604392784718154269398324552027130076023633706168186771200,
        193535574366593378017455102491734922713610121849243332005870534216263528646265456069581440,
        133197630156205976124222154758732655847953296713599868979506549246134124996000156160000000,
        14194011217964888692454898595960425414533354509847653343560182566058853659876326400000000,
        30968751748287029874447051482095473631709137112394880022313125598673862530639257600000000,
        20645834498858019916298034321396982421139424741596586681542083732449241687092838400000000,
    ),
    "0101": (
        -10732411996283187086027498645922888781607216413788473460774288186869075055731937224640000,
        -47600625156094665601449265636742263923645940997453556903114775106580618415709889071491200,
        -48341519935936216372539599725611880759417178567661910072349141621688625994570894008539824,
        -32263620107748581708326353594546850061515627109533391299919488467347234318690972686080000,
        -148770796899632640231891423121792170428990616050394306327764167337813897425224529820414400,
        -130675192575258491054075335292867204759415831496580605784560285942757297145350957411983120,
        -27522888007880139213395756139271412847698403672696302002222904027198244288127228492800000,
        -103839977621621499560186629541516477495148656374892423136629516868002137395285479266732800,
        -93092534884793521793224038010500294718995762785615447830285844133529409544345287340208960,
        -4516276296625191856690195007805589904624249162224253336587330816473271619051558400000000,
        -18065105186500767426760780031222359618496996648897013346349323265893086476206233600000000,
        -15484375874143514937223525741047736815854568556197440011156562799336931265319628800000000,
    ),
    "0110": (
        -7767017555312752771189222899529223843733162465038961010506674373047335455448651941120000,
        -37966231914324043520964263821603781371026539768991126027799602858032783675683199311324800,
        -29059532122868608707622524387022335336506722549201990440121214253374494189976243516137972,
        -25782191777538111733916833638556288192617115981878788631060299630329851581091703046400000,
        -112242032220458716539635078075003166274561324800852813713745357893502211340319682126728000,
        -82740144386267369574223433734148968024972516656217310240389737349602263693725638142324800,
        -20258303595997318766068116988270118041826566287731188097257536556306424808332410752000000,
        -70320155155448573275640704240902395852968255640027453844581800966535128541788770901152000,
        -61795980813704019705958842187245078823781323500709506586878396900397472163233755538604800,
        -3225911640446565611921567862718278503303035115874466668990950583195194013608256000000000,
        -11613281905607636202917644305785802611890926417148080008367422099502698448989721600000000,
        -10322917249429009958149017160698491210569712370798293340771041866224620843546419200000000,
    ),
    "0111": (
        -118134955659817220418363094929348814357584039246998289923197855375744468744925034240000,
        2268447864457492415019486346295430320493768641959051004201953126866044887613835832291200,
        -16925681858737193975540524655095288710640761005010991296086239049662269667984634409174512,
        5857317796267782740338014338180415091994491146987325135531203623760522229937994240000,
        -15037384399305746093473979438791752124832829481805592659052286669556553755766268996992000,
        -21155917530481078722939583944770112411969749686945413672339543924799127455183661862223896,
        0,
        14719207112413555046046090174501133752229676438345281784526982312169388470824248960000000,
        51404196772447885301843624931377223224802065136274416142542893958770119283091950196498432,
        0,
        5806640952803818101458822152892901305945463208574040004183711049751349224494860800000000,
        7742187937071757468611762870523868407927284278098720005578281399668465632659814400000000,
    ),
    "0200": (
        10254107564372498794253754010946053295392921071377037592434102968192769876027496170240000,
        36657961585896663503796003564798918045401434877449890561881615229241375865641803958502400,
        31432850040873847924767114472095443678352507950622925961492089340344004572635019790856768,
        25719355654628274094615087122617309732737212813012011733166791238850849326499284266240000,
        89382057666381627716564496553447640798617953830174945955273015517403294150806180706947200,
        83474487943027653505044106748171866410032805579727775381639007407769668573875896850577728,
        18583559738964017332427503152769300679476826338645664092435051537812684664272956044800000,
        64159929989752305500951296173068954762901783334467964782857713853187690525421662703804800,
        60724158956038491070732740280636620830203061347663526543707002276785485910266982659720960,
        3225911640446565611921567862718278503303035115874466668990950583195194013608256000000000,
        11613281905607636202917644305785802611890926417148080008367422099502698448989721600000000,
        10322917249429009958149017160698491210569712370798293340771041866224620843546419200000000,
    ),
    "0201": (
        -54473318137091476618220036168657299198702725202650246943305600095411579989664266560000,
        -9567025676281546923801315440556044369383653596604411685066787436256538332979607382425600,
        -44782938362327296539864823698380172049346830863701812948761579642585681103276750479222976,
        11110283565948107238678882348651750569302717800606837811239323494656852607833419520000,
        -20367635918506586926384331480072737351025420511267246176903138530353773494218272036083200,
        -124131084740324155404626865643869212575442417327757418805185612368531456323340359368809984,
        0,
        -51274160041676421250392460926505059078344769304369508740010052088829219498616947980800000,
        -106392951538860474625871178395563023554136827063892543871792014452414609030844568320000000,
        0,
        -12344488544108857741619866354668612405972947710079625786672037565026942425407592960000000,
        -18170805618712504019074186750625625538468063839638137603473995002045532508148185600000000,
    ),
    "0210": (
        -80942277738724640177622612702255104345584863963918351445751159233887699547118139840000,
        -4846745869094952837198790905892774863715097111701742219773279070066328648015689825932800,
        -32656178834655232243370336443043091822473588063158104740979722027336418417513373440000000,
        5975699101855008838051755274855600748656522137726109661645586085394627837813809920000,
        -18311850145256720724495669581761647676630083597685128698253886835162577235808344320000000,
        -104839422285618055050694337974104311764549852729143794130422362698360660863369748480000000,
        0,
        -36865036693144770043046677524967056088308162488666738357029759387628867180187537523200000,
        -31712884834621250277780122664545588118569992473974020721599830773792545096097341440000000,
        0,
        -8043273023513436925724442537710907734902234222247003561350770120766683740596584960000000,
        -5161458624714504979074508580349245605284856185399146670385520933112310421773209600000000,
    ),
    "0300": (
        -12133955983067283338659425726385119988634866449720309977709468587240274158723658240000,
        7269772706928962195822269282194380177943663617741319686638556883635480646103334400000000,
        22459199518283023454217937468207406513788926044803845424599258418188059028458860800000000,
        -6430135876734310260152192768875899674381791646497580050875459244617212168993786880000,
        21225963163872126834575994092700806929508130995374565362640618427621101865711413760000000,
        38943954025722773337032813269491057010564912371230147969594363768377254271866777600000000,
        3897300392961874464860211997714469196408282233314503838203031018182658530996480000000,
        22774058121020170329888120260160947620675618950062270942344284765731442862969704960000000,
        17071894278773774182184890758913066927950841217007224534234782909649527196438227200000000,
        0,
        3571461921627445888746450666646536672064263454474055209414334804669686576325775360000000,
        587139771334024299370014957629416431174854890580921989239677559460331953030310400000000,
    ),
    "1100": (
        10893792752002167232377526461419243607415635709725890804928728954762032519526826240000000,
        38005908192288865433862903485819658111943090138373140850197004343300878020069397760000000,
        24684925172056536070289719170069932480593572770342168538856154247770434652501460480000000,
        27012125077289421161486700064664150954810638948494837350105003073535281335799909120000000,
        96419323627953103080945646083571929248757441570764805273983345988444240706292129280000000,
        68803554336971264215940638492164210968943666655800142903955417426129605387322653440000000,
        20319058050923558303961373743951667418362209806990080901951619640955759683881454080000000,
        70734492542126320512295606270014545733656600955662510185191604129442138515559162880000000,
        64968527391688902151883576702857406166800290860104685789109082070582924378443927040000000,
        3548502804491222173113724648990106353633338627461913335890045641514713414969081600000000,
        12903646561786262447686271450873114013212140463497866675963802332780776054433024000000000,
        10322917249429009958149017160698491210569712370798293340771041866224620843546419200000000,
    ),
    "1101": (
        83540169776940455310491722689948096085565051247306119630558320029072697178192640000000,
        -12609628066174684068266888404330970781757923262112092533421341218582001353752377600000000,
        -61387829842838545212404888988320878291633192433414494677006306657469508128228016640000000,
        7772904709900814380985485809681333671242653724632823799193680674119354415614720000000,
        -40380608801227120596548092730452237702372342582081454762723781585208227554106900480000000,
        -277691083636916572767253791606912486331425908229350915606990118550643996239720807680000000,
        0,
        -86700634887403854926336617161676860339897515990654225425783048606246049985305978880000000,
        -151285298173613928304200034636351527242568830179092429071979196157003209042989469440000000,
        0,
        -20258725102004432042867446177870789000743060527691650681263169662465818405459847680000000,
        -18431817404342540083876212583521070095990416940826375291015652102657221205732183040000000,
    ),
    "1200": (
        111906076328820304001260115961329616539118563980316840358598605268649439214080000000,
        24143669737816173735438889681037214185480551924909369956584579712026365677096184320000000,
        93569361338542562234727431695638806082895222150686085137907897161754975840119751680000000,
        2948382541643000254400547136858704794938817675481408998019404069425029102558720000000,
        66903223585590878321916790879091707623023737804804392077708739671956060826113635840000000,
        262272006706658594950377471545813617011001596032174977031157437892274019952998872320000000,
        11691901178885623394580635993143407589224846699943511514609093054547975592989440000000,
        76345279363556544635847929271267961951129405773137628897391149071332137187960139520000000,
        78646627823258734187633843556012705515256379041392844719365729388681912905397694720000000,
        0,
        13381139387651498572094514766453386912256632725878391407942190229450420113560151040000000,
        6521150745656343640910002706035687028705429986780994802576770209936552478224604160000000,
    ),
    "T": (
        116520251535865434850691794430672649972453609562447761517086848336949123849319363200000,
        120971686516746210447058794851935443873863816845292500087160646869819775510309600000000,
        0,
    ),
    "V": (
        4567593860205925046147118341682367878920181494847952251469804454808405654893319037440000,
        30512891478052089350002485183849881435516512169290246320767496986409809576039591868045600,
        78038918454140703694225464514195733918343757909494072599638906480182497842545344920568328,
        98623431639536998757659778312839904007230778619720169563088993719957609436594150404444660,
        52602358263386361764383952028384264123591976845192484756777562738479484993221665600000000,
        3248429796028624579685119459317205808988682225691518548073042271353651332134398252800000,
        25520904225051493715512760634748313956083765667746319174582111272261895531875740952292800,
        77963964801464598885354703415526054283444865715866922152238441732287683611058580910780960,
        107324517657199895475736036503386761870506987536106643231425702808139177776194562274790720,
        54985533172495351859193433073580525312085721939651854481385852523564364049010356480000000,
        483886746066984841788235179407741775495455267381170000348642587479279102041238400000000,
        4516276296625191856690195007805589904624249162224253336587330816473271619051558400000000,
        14839193546054201814839212168504081115193961533022546677358372682697892462597977600000000,
        20645834498858019916298034321396982421139424741596586681542083732449241687092838400000000,
        10322917249429009958149017160698491210569712370798293340771041866224620843546419200000000,
    ),
}


def interpolate(samples):
    """Ordinary power coefficients from values at 0..d, with exact divisions."""
    v = list(samples)
    out = [0] * len(v)
    basis = [1]
    for j in range(len(v)):
        c, rem = divmod(v[0], factorial(j))
        require(rem == 0, ("nonintegral Newton coefficient", j))
        for i, b in enumerate(basis):
            out[i] += b * c
        basis = [a - j * b for a, b in zip([0] + basis, basis + [0])]
        v = [b - a for a, b in zip(v, v[1:])]
    return out


def mul(*factors):
    ans = [1]
    for p in factors:
        row = [0] * (len(ans) + len(p) - 1)
        for i, a in enumerate(ans):
            for j, b in enumerate(p):
                row[i+j] += a*b
        ans = row
    return ans


def minus(a, b):
    m = max(len(a), len(b))
    return [x-y for x, y in zip(a+[0]*(m-len(a)), b+[0]*(m-len(b)))]


def det(matrix):
    """Fraction-free elimination on an integer matrix, including the sign."""
    a = [row[:] for row in matrix]
    size = len(a)
    last = sign = 1
    for k in range(size-1):
        if not a[k][k]:
            swap = next((j for j in range(k+1, size) if a[j][k]), None)
            if swap is None:
                return 0
            a[swap], a[k] = a[k], a[swap]
            sign = -sign
        pivot = a[k][k]
        for i in range(k+1, size):
            w = a[i][k]
            for j in range(k+1, size):
                a[i][j], rem = divmod(pivot*a[i][j] - w*a[k][j], last)
                require(rem == 0, "inexact Bareiss step")
        last = pivot
    return sign*a[-1][-1]


def labeled_rows(n):
    """Enumerate all labeled configurations; check every member of each orbit."""
    N = 2*n+2
    half = (1 << n)-1
    def orbit(mask):
        a = (int.bit_count(mask & half), (mask >> (2*n)) & 1)
        b = (int.bit_count((mask >> n) & half), mask >> (2*n+1))
        return tuple(sorted((a, b)))

    adj = [set() for _ in range(N)]
    for v in range(2*n):
        adj[v].update(set(range(2*n)) - {v})
        tip = 2*n + v//n
        adj[v].add(tip)
        adj[tip].add(v)
    adj[-2].add(N-1)
    adj[-1].add(N-2)
    orbit_rows, start = {}, Counter()
    terminal = (1 << N)-1
    for mask in range(1, terminal):
        src = orbit(mask)
        if mask.bit_count() == 1:
            start[src] += 1
        weights = Counter()
        for v in range(N):
            color = (mask >> v) & 1
            for w in adj[v]:
                if color != ((mask >> w) & 1):
                    dst = orbit(mask ^ (1 << w))
                    weights[dst, color] += 2*n*(n+1)//len(adj[v])
        require(weights == orbit_rows.setdefault(src, weights), "orbit disagreement")
    states = sorted(orbit_rows)
    require(len(states) == (n+1)*(2*n+3)-2 and sum(start.values()) == N, "orbit count")
    return states, orbit_rows, [start[t] for t in states], orbit(terminal)


def small_case(n, D):
    N = 2*n+2
    states, rows, singletons, full = labeled_rows(n)
    size = len(states)
    values_p, values_q = [], []
    for s in range(size+1):
        system = []
        for z in states:
            w = Counter()
            for (t, color), count in rows[z].items():
                w[t] += count*(1+s*color)
            system.append([(sum(w.values()) if z == t else 0)-w[t] for t in states]+[w[full]])
        # Schur complement of [[K,b],[-c^T,0]]: det(K) c^T K^{-1} b.
        values_p.append(det(system+[[-c for c in singletons]+[0]]))
        values_q.append(N*det([row[:-1] for row in system]))
    P, Q = interpolate(values_p), interpolate(values_q)
    R = [comb(N-1, i) for i in range(N)]
    S = [comb(N, i+1) for i in range(N)]
    G = minus(mul(R, Q), mul(S, P))
    require(min(Q) >= 0 and Q[0] > 0, "denominator")
    require(min(G) >= 0 and G[0] == 0 and G[1] > 0, "small gap")
    factor = minus(mul([D], [3, 16, 16], S), [3*N])
    lhs = mul(factor, G)
    rhs = mul([3], R, [0]+S[1:], Q)
    margin = minus(lhs, rhs)
    require(min(margin) >= 0 and margin[2] > 0, ("small bound", n, D))
    return {"order": N, "transient_orbits": size, "D": D,
            "tight_at_neutrality": margin[1] == 0}


def barrier(x, s):
    """Return the polynomial witness on the four count coordinates."""
    n = 4+4*x
    def value(key, width, start):
        return sum(c * x**(h//width) * s**(start+h%width)
                   for h, c in enumerate(TABLE[key]))
    V = value("V", 5, 0)
    V0 = sum(c*x**h for h, c in enumerate(TABLE["V"][::5]))
    U = value("T", 1, 1)
    terms = []
    for key in TABLE:
        if len(key) == 4:
            u, v, e, f = map(int, key)
            terms.append((u, v, e, f, n**(3-u-v) * value(key, 3, 2)))

    def B(i, j, a, b):
        z = n**3*(n+3)*V + s*n**2*(n-1)*V0*(i+j-n*(a+b))
        z += n**2*U*((n+1)*(i+j)+2*n*(a+b))
        for u, v, e, f, w in terms:
            z += w*(i**u * j**v * a**e * b**f + j**u * i**v * b**e * a**f)
        return z
    return B


def drift(n, s, B, state):
    # Sum over target classes, deriving rates from oriented edge counts.
    sizes = (n, n, 1, 1)
    weights = (n+1, n+1, 2*n, 2*n)
    parents = ((0, 1, 2), (0, 1, 3), (0, 3), (1, 2))
    base = B(*state)
    r = 1+s
    F = 0
    for h, sources in enumerate(parents):
        up = (sizes[h]-state[h])*sum(state[v]*weights[v] for v in sources)
        down = state[h]*sum((sizes[v]-state[v])*weights[v] for v in sources)
        shifted = list(state)
        if up:
            shifted[h] += 1
            F += up*(B(*shifted)-r*base)
        if down:
            shifted[h] = state[h]-1
            F += down*(r*B(*shifted)-base)
    return F


def triangle(d):
    return [(i, j) for i in range(d+1) for j in range(d+1-i)]


def controls(n, s, B, a, b):
    # A total-degree-five stencil suffices, including at n=4.
    grid = {(i, j): drift(n, s, B, (i,j,a,b)) for i,j in triangle(5)}
    deltas = {}
    for u, v in triangle(5):
        t = sum((-1)**(u+v-i-j)*comb(u,i)*comb(v,j)*grid[i,j]
                for i in range(u+1) for j in range(v+1))
        if u+v == 5:
            require(t == 0, ("total degree exceeds four", u, v, a, b))
        else:
            deltas[u,v] = t
    # For a sample of four, 24*C(n,u)/C(4,u) = (4-u)! u! C(n,u).
    scale = [factorial(4-u)*factorial(u)*comb(n,u) for u in range(5)]
    for y,z in product(range(5), repeat=2):
        yield sum(comb(y,u)*comb(z,v)*scale[u]*scale[v]*t
                  for (u,v),t in deltas.items())


def obligations(x, s):
    n = 4+4*x
    m = n+1
    B = barrier(x, s)
    b0 = B(0,0,0,0)
    A = n*B(1,0,0,0)+B(0,0,1,0)-m*b0
    E = B(n,n,1,1)-b0
    H = (1+4*s)*(3+4*s)
    yield b0
    yield A
    yield m*s*b0-A
    yield 2*A-E
    yield (n+10)**2*H*A-3*m*s*b0
    for a, b in product((0,1), repeat=2):
        yield from controls(n, s, B, a, b)


def general_case():
    # Values on a full unisolvent grid. Bounds proved in the accompanying note.
    grid = [[tuple(obligations(x, s)) for s in range(7)] for x in range(13)]
    count = len(grid[0][0])
    require(count == 105, "missing polynomial")
    nonzero, zeros = 0, 0
    for k in range(count):
        rows = [interpolate([cell[k] for cell in row]) for row in grid]
        # Convert X last: coeff[j][i] multiplies s^j X^i.
        coeff = [interpolate(col) for col in zip(*rows)]
        require(all(c >= 0 for row in coeff for c in row), ("negative coefficient", k))
        if k < 5:
            require(any(row[0] > 0 for row in coeff), ("no strict term", k))
        nz = sum(c != 0 for row in coeff for c in row)
        nonzero += nz
        zeros += int(nz == 0)
    return {"range": "every integer n >= 4, every real r > 1",
            "drift_controls": count-5, "scalar_checks": 5,
            "zero_polynomials": zeros, "positive_coefficients": nonzero}


if __name__ == "__main__":
    report = {"small": [small_case(2, 196), small_case(3, 169)],
              "symbolic": general_case()}
    print(json.dumps(report, indent=2))

```

## Appendix B: Endpoint and envelope certificate

Save this block as `envelope.py`.

```python
"""Exact endpoint envelopes for balanced ell graphs. Standard library only.

For the general comparison this file loads the sibling verify.py of PR 1444.
The finite computations below do not use its witness.
"""
from fractions import Fraction as Rat
from math import comb, gcd, prod
from pathlib import Path
import runpy


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def chain(n):
    """Lower-triangular down block and upper-triangular up block."""
    def key(i, j, a, b):
        return min((i,j,a,b), (j,i,b,a))
    states = sorted({key(i,j,a,b) for a in (0,1) for b in (0,1)
                     for i in range(n+1) for j in range(n+1)}, key=lambda z:(sum(z),z))
    num = {z:k for k,z in enumerate(states[1:-1])}
    size = len(num)
    check(size == (n+1)*(2*n+3)-2, "orbit count")
    num[states[0]] = -1
    num[states[-1]] = size
    rows = []
    for k, (i,j,a,b) in enumerate(states[1:-1]):
        m = i+j
        inc, dec = {}, {}
        def add(row, v, count):
            if count:
                idx = num[key(*v)]
                row[idx] = row.get(idx,0) + count
        for h, (u,bit,other) in enumerate(((i,a,b),(j,b,a))):
            for direction, row in ((1,inc),(-1,dec)):
                p = m if direction==1 else 2*n-m
                t = bit if direction==1 else 1-bit
                t2 = other if direction==1 else 1-other
                c = u if direction==1 else n-u
                dest = [i,j,a,b]
                dest[h] += direction
                add(row, dest, (n-c)*((n+1)*p+2*n*t))
                dest = [i,j,a,b]
                dest[h+2] += direction
                add(row, dest, (1-t)*((n+1)*c+2*n*t2))
        check(min(inc)>k and max(dec)<k, "orientation")
        g = gcd(*inc.values(), *dec.values())
        down, up = sum(dec.values())//g, sum(inc.values())//g
        rhs = inc.pop(size,0)//g
        dec.pop(-1,None)
        rows.append((down,up,rhs,tuple((i,w//g) for i,w in dec.items()),
                     tuple((i,w//g) for i,w in inc.items())))
    return rows, num[key(1,0,0,0)], num[key(0,0,1,0)]


def advance(rows, prev, src, mod=0, inv=None):
    """Solve D new = b src - U prev, modulo mod or with exact division."""
    out = []
    for k,(d,u,b,lo,hi) in enumerate(rows):
        a = b*src - u*prev[k]
        for j,w in hi:
            a += w*prev[j]
        for j,w in lo:
            a += w*out[j]
        if mod:
            out.append((a*inv[k]) % mod)
        else:
            q, rem = divmod(a,d)
            check(rem == 0, ("nonintegral coefficient", k))
            out.append(q)
    return out


def guess(rows):
    """Propose a denominator from the recurrence of a scalar projection.
    The proposed coefficients are subsequently checked over Z, not mod p.
    """
    m = len(rows)
    budget = prod(d+u for d,u,*_ in rows).bit_length() + 1
    # Only the exact coefficient recurrence below certifies the answer.
    mod = ((1 << 607)-1)**((budget+605)//606)
    inv = [pow(row[0],-1,mod) for row in rows]
    seq, v = [], [0]*m
    C, B, jump, length, scale = [1],[1],1,0,1
    for k in range(2*m+2):
        v = advance(rows,v,int(k==0),mod,inv)
        seq.append(sum((j+1)*(j+7)*x for j,x in enumerate(v)) % mod)
        discrepancy = sum(a*seq[k-i] for i,a in enumerate(C)) % mod
        if discrepancy:
            old = C[:]
            factor = discrepancy*scale % mod
            C += [0]*max(0,len(B)+jump-len(C))
            for i,b in enumerate(B):
                C[i+jump] = (C[i+jump]-factor*b) % mod
            if 2*length <= k:
                length = k+1-length
                B, scale, jump = old, pow(discrepancy,-1,mod), 0
        jump += 1
    constant = prod(row[0] for row in rows)
    return [(constant*c+mod//2)%mod-mod//2 for c in C]


def shift(p):
    """Horner substitution r = 1+s."""
    q = [p[-1]]
    for a in reversed(p[:-1]):
        q = [a+q[0]]+[x+y for x,y in zip(q,q[1:])]+[q[-1]]
    return q


def solve(n):
    rows, core, tip = chain(n)
    W = guess(rows)
    v = [0]*len(rows)
    num = [0]
    for w in W:
        v = advance(rows,v,w)
        num.append(n*v[core]+v[tip])
    check(not any(v), ("terminal residual",n))
    P = shift(num[:-1])
    Q = shift([(n+1)*w for w in W])
    check(Q[0] > 0 and min(Q)>=0 and (2*n+2)*P[0] == Q[0], ("neutrality",n))
    return P,Q


def mul(a,b):
    c = [0]*(len(a)+len(b)-1)
    for j,v in enumerate(b):
        if v:
            for i,u in enumerate(a):
                c[i+j] += v*u
    return c


def sub(a,b):
    return [(a[i] if i<len(a) else 0)-(b[i] if i<len(b) else 0)
            for i in range(max(len(a),len(b)))]


def ratio(n):
    N = 2*n+2
    P,Q = solve(n)
    R = [comb(N-1,k) for k in range(N)]
    S = [comb(N,k+1) for k in range(N)]
    G = sub(mul(Q,R),mul(P,S))
    check(not G[0] and G[1]>0 and min(G)>=0, ("gap sign",n))
    a = mul(Q,mul(R,S[1:]))
    b = mul(G[1:],S)
    while not a[-1]: a.pop()
    while not b[-1]: b.pop()
    check(len(a)==len(b)+2 and b[0]>0, ("degree",n))
    return a,b


def endpoints(a,b):
    K = Rat(a[0],b[0])
    L = (a[1]-K*b[1])/b[0]
    C = (a[2]-K*b[2]-L*b[1])/b[0]
    M = Rat(a[-1],b[-1])
    T = (a[-2]-M*b[-2])/b[-1]
    H0 = (a[-3]-M*b[-3]-T*b[-2])/b[-1]
    return K,L,C,M,T,H0


def difference(a,b,coeffs):
    """Numerator of a/b - polynomial, up to a positive integer factor."""
    s = prod(q.denominator for q in coeffs)
    return sub([v*s for v in a],mul(b,[int(q*s) for q in coeffs]))

def swaps(z):
    i,j,a,b = z
    return {(i,j,a,b), (j,i,b,a)}


def points(maximum):
    return sorted({min(swaps((i,j,a,b))) for i in range(maximum+1)
                   for j in range(maximum+1) for a in (0,1) for b in (0,1)
                   if 1 <= i+j+a+b <= maximum}, key=lambda z:(sum(z),z))


def edges(n,z):
    """Individual directed class pairs, before the parameter multiplier."""
    sizes = (n,n,1,1)
    weights = (n+1,n+1,2*n,2*n)
    for source in range(4):
        for target in range(4):
            if not (source<2 and target<2 or abs(source-target)==2
                    or {source,target}=={2,3}):
                continue
            for direction in (-1,1):
                s,t = z[source],sizes[target]-z[target]
                if direction == -1:
                    s,t = sizes[source]-z[source],z[target]
                if s*t:
                    new = list(z)
                    new[target] += direction
                    yield direction,s*t*weights[source],tuple(new)


def high_data(n):
    """Coefficients through x^3 of extinction at x=1/r, ordered by degree."""
    states = points(3)
    rows = {z:list(edges(n,z)) for z in states}
    U = {z:sum(w for h,w,q in rows[z] if h==1) for z in states}
    values = {(0,(0,0,0,0)):Rat(1)}
    avg = []
    for order in (1,2,3):
        # Same-order values on larger configurations must be available first.
        for z in reversed(states):
            if sum(z)>order:
                continue
            rhs = 0
            for h,w,q in rows[z]:
                if h==1:
                    if sum(q)<=order:
                        rhs += w*values[order,min(swaps(q))]
                else:
                    lo = values.get((order-1,min(swaps(q))),0)
                    rhs += w*(lo-values.get((order-1,z),0))
            values[order,z] = Rat(rhs,U[z])
        avg.append((n*values[order,(0,1,0,0)]+values[order,(0,0,0,1)])/(n+1))
    check(avg[0]==1 and 1/avg[1]==leading_M(n), ("strong coefficient",n))
    M = leading_M(n)
    T = M-avg[2]*M*M
    factor = (n+1)*prod(U.values())**3
    check((avg[2]*factor).denominator==1,"uncleared high coefficient")
    return T,factor


def leading_M(n):
    return Rat(4*n*(n+1)**2*(4*n*n+n-1),3*(n-1)**3)


BASIS = points(4)
ORBITS = [swaps(z) for z in BASIS]


def values(z):
    i,j,a,b = z
    return [sum(i**u*j**v*a**e*b**f for u,v,e,f in group) for group in ORBITS]


def neutral_system(n):
    """Rows for -L0 and L1 on the symmetric polynomial subspace."""
    A,T = [],[]
    cache = {}
    def evaluate(z):
        if z not in cache:
            cache[z] = values(z)
        return cache[z]
    for z in BASIS:
        if z==(0,4,0,0):
            continue
        row, sel = [0]*len(BASIS), [0]*len(BASIS)
        for h,w,q in edges(n,z):
            for l,(old,new) in enumerate(zip(evaluate(z),evaluate(q))):
                row[l] += w*(old-new)
                if h==1: sel[l] += w*(new-old)
        A.append(row)
        T.append(sel)
    A.append(values((n,n,1,1)))
    T.append([0]*len(BASIS))
    return A,T


def dot(row,v):
    return sum(a*b for a,b in zip(row,v))


def exact_div(num,den):
    q,r = divmod(num,den)
    check(not r,"fraction-free division")
    return q


def adj_apply(A,v):
    """det(A) and adj(A) v by integer elimination."""
    size = len(A)
    mat = [row+[x] for row,x in zip(A,v)]
    prev = sign = 1
    for k in range(size-1):
        if mat[k][k]==0:
            j = next(i for i in range(k+1,size) if mat[i][k])
            mat[j],mat[k] = mat[k],mat[j]
            sign = -sign
        row = mat[k]
        pivot = row[k]
        for i in range(k+1,size):
            cur = mat[i]
            for j in range(k+1,size+1):
                cur[j] = exact_div(pivot*cur[j]-cur[k]*row[j],prev)
        prev = pivot
    d = sign*mat[-1][-2]
    check(d!=0,"singular system")
    u = [0]*size
    for k in range(size-1,-1,-1):
        right = d*mat[k][-1] - sum(mat[k][i]*u[i] for i in range(k+1,size))
        u[k] = exact_div(right,mat[k][k])
    check(all(dot(row,u)==d*x for row,x in zip(A,v)),"adjugate residual")
    return d,u


def neutral(n):
    """Return scaled numerators of K,L,C and the denominator for C."""
    N = 2*n+2
    A,T = neutral_system(n)
    v = [0]*len(BASIS)
    v[BASIS.index((0,1,0,0))] = n+1
    v[BASIS.index((0,0,0,1))] = 2*n
    avg = [n*i+j for i,j in zip(values((0,1,0,0)),values((0,0,0,1)))]
    b = 2*n*(n+3)*(n+1)
    u = [dot(avg,v)]
    check(N*u[0]==b,"neutral start")
    for _ in range(3):
        D,v = adj_apply(A,[dot(row,v) for row in T])
        u.append(dot(avg,v))
    S = [comb(N,j+1) for j in range(4)]
    R = [comb(N-1,j) for j in range(4)]
    SS, SR = mul(S,S),mul(S,R)
    a0,a1,a2 = mul(R,S[1:])[:3]
    c0,c1,c2 = [b*D**k*SR[k] - sum(SS[k-j]*u[j]*D**(k-j) for j in range(k+1))
                for k in (1,2,3)]
    K = Rat(a0*b*D,c0)
    L = Rat(b*(a1*D*c0-a0*c1),c0**2)
    p = b*(a2*D**2*c0**2 - a1*D*c0*c1 + a0*(c1**2-c0*c2))
    q = D*c0**3
    return K,L,p,q,c0


def forward_signs(xs):
    """Signs of all forward differences at the left endpoint."""
    signs = []
    while xs:
        signs.append((xs[0]>0)-(xs[0]<0))
        xs = [b-a for a,b in zip(xs,xs[1:])]
    return signs


def switch_certificate():
    qlist, crosses, slopes = [], [], []
    check(len(BASIS)==22 and len(points(3))==13, "basis sizes")
    for n in range(4,214):
        K,L,p,q,c0 = neutral(n)
        T, scale = high_data(n)
        kn = (2*n+1)*(3*n**3+22*n*n+51*n+20)
        check(6*(n-1)**2*K==kn, ("neutral constant",n))
        slope = (T-L)*scale*c0**2*(3*(n-1)**3)**2
        check(slope.denominator==1,"uncleared slope")
        slopes.append(slope.numerator)
        diff = 3*(n-1)**3*p-4*n*(n+1)**2*(4*n*n+n-1)*q
        if n<9:
            check(q>0 and diff<0,("low crossover",n))
        else:
            qlist.append(q)
            crosses.append(diff)
    for name,seq,degree in (("C denominator",qlist,199),("C minus M",crosses,204),
                            ("T minus L",slopes,191)):
        coeff = forward_signs(seq)
        check(len(seq)>degree and coeff[0]>0 and min(coeff)>=0, name)
        check(not any(coeff[degree+1:]), "unexpected degree")
        print(name,"positive; Newton degree",max(i for i,x in enumerate(coeff) if x),flush=True)


def universal():
    # Recompute the sign facts of the original comparison; no imported verdict.
    audit = runpy.run_path(str(Path(__file__).with_name("verify.py")))
    report = audit["general_case"]()
    check(report["drift_controls"]==100, "controls")
    interp = audit["interpolate"]
    samples = []
    for x in range(10):
        n = 5+x
        row = []
        for s in range(7):
            # Evaluate the original witness at X=(n-4)/4, scaled by 4^3.
            B = audit["barrier"](Rat(n-4,4),s)
            b0 = B(0,0,0,0)
            A = n*B(1,0,0,0)+B(0,0,1,0)-(n+1)*b0
            t = 64*(polynomial(n,s)*A-3*(n+1)*s*b0)
            check(t.denominator==1,"scale")
            row.append(t.numerator)
        samples.append(interp(row))
    pos = 0
    for coeffs in zip(*(interp(col) for col in zip(*samples))):
        cert = mul(coeffs,[comb(11,j) for j in range(12)])
        check(min(cert)>=0,"universal coefficient")
        pos += sum(v>0 for v in cert)
    print("All n >= 5: 100 drift controls, strengthened polynomial positive terms:",pos,flush=True)


def polynomial(n,s):
    D = 196 if n==2 else (n+10)**2
    return D*(1+4*s)*(3+4*s)-3-16*n*s*(2+s)


def finite_case(n):
    a,b = ratio(n)
    K,L,C,M,T,H0 = endpoints(a,b)
    check(M==leading_M(n),"M mismatch")
    if n>=4:
        kn,ln,p,q,_ = neutral(n)
        check((K,L,C,T)==(kn,ln,Rat(p,q),high_data(n)[0]),"endpoint mismatch")
    check((C<M)==(n<=8) and C!=M and (L>T)==(n<=3) and L!=T,"switches")
    lower = difference(a,b,(K,L,min(C,M)))
    upper = difference(a,b,(K,max(L,T),M))
    check(min(lower)>=0 and max(lower)>0, ("lower",n))
    check(max(upper)<=0 and min(upper)<0, ("upper",n))
    D = 196 if n==2 else (n+10)**2
    simple = (D-1, Rat(16*D-32*n,3),Rat(16*D-16*n,3))
    check(all(p>=q for p,q in zip(simple,(K,max(L,T),M))), ("comparison",n))
    print("N",2*n+2,"degree",len(b)-1,"lower",("C" if C<M else "M"),
          "upper",("L" if L>T else "T"),"PASS",flush=True)


if __name__ == "__main__":
    universal()
    switch_certificate()
    for n in range(2,15):
        finite_case(n)
    print("Verified: all-size bound, both endpoint switches, envelopes for even N=6..30.")
```
