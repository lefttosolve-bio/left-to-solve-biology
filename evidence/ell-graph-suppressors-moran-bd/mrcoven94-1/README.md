# A quantitative suppression bound for every ℓ-graph

For the Birth–death Moran process with one uniformly placed mutant, let
$N=2n+2$, $n\ge2$, $r=1+s>1$, $q=1/r$, and $S=1+r+\cdots+r^{N-1}$.
Put

$$
J_N(q)=\frac{\sum_{i=0}^{N-2}(i+1)q^i}{(\sum_{i=0}^{N-1}q^i)^2}
      =\frac{r^N(S-N)}{s S^2}.
$$

**Theorem.** For every such $n,r$,

$$
\boxed{\displaystyle
\frac{r^{N-1}}{S}-\Phi_{\ell_N}(r)
>
\frac{3s\,J_N(q)}{r(1+4s)(3+4s)\,[(n+12)^2-1]}
>0.}
$$

This is an effective one-sided bound at every fitness, including fitness arbitrarily close to one. Relative to the leading expression in [PR #344](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/344), the factor is exactly $n^2/[(n+12)^2-1]$, which tends to one independently of fitness. The bound itself is proved below without any asymptotic assumption. Its multiplicative constant 1 cannot be increased uniformly. At $n=2$ the ratio of the gap to the bound tends to 1 as $s$ decreases to zero.

**What the interval measures.** The finite replay constructs exact fixation functions and coefficient certificates separately for each even order 6 through 200. The interval is `["200","200"]` for that milestone. The program gives expanded coefficient arrays through 20 and polynomial arithmetic circuits for 22 through 200. A circuit specifies the numerator and denominator by additions and multiplications, including shared intermediate polynomials. The all-orders proof uses two small exact solves and one symbolic check covering every $n\ge4$. There is no finite upper cutoff to the theorem. This is a computer-assisted mathematical proof for review under the certified contract, with no Lean submission.

## Chain and comparison principle

Label the two halves of a clique of size $2n$ by $A,B$. The two tips are adjacent to each other and each is joined to all vertices of its own half. Use counts $i,j$ of core mutants and tip indicators $a,b$. Let $k=i+j+a+b$ and $m_0=i+j$. Permutations in each half and simultaneous interchange of halves and tips preserve all transition probabilities. An opposite-type replacement has probability proportional to parental fitness divided by parental degree. Multiply by total fitness and by $2n(n+1)$. The resulting upward and downward rates are $r U_g,D_g$ for a coordinate $g$. Counting parents for each possible target gives

| $g$ | $U_g$ | $D_g$ |
|---|---|---|
| $i$ | $(n-i)((n+1)m_0+2na)$ | $i((n+1)(2n-m_0)+2n(1-a))$ |
| $a$ | $(1-a)((n+1)i+2nb)$ | $a((n+1)(n-i)+2n(1-b))$ |

Swap $(i,a)$ with $(j,b)$ for the other two rows. Holding events contribute zero drift. Write $L$ for the sum of rates times increments. The common positive rescaling preserves signs and harmonic functions.

The fixation probability $f$ has boundary values 0 and 1 and satisfies $Lf=0$ in the interior by conditioning on the first step. Every nonempty proper mutant set has an edge to a resident, so there is a positive-rate path to fixation. There is also a path to extinction. Finiteness gives almost sure absorption, for instance by taking the minimum probability of reaching a boundary within $N$ steps over all interior states. If $Lg\le0$ and $g=f$ at both boundaries, a negative minimum of $g-f$ would propagate along every outgoing edge to a boundary, an impossibility. Hence $g\ge f$. Applying this to both signs of a harmonic difference gives uniqueness.

## An explicit quantitative barrier for all n at least 4

For a symmetric polynomial $B$ in the counts write $B_0,B_N,B_c,B_t$ for its empty, full, core-singleton and tip-singleton values. Define

$$
A=nB_c+B_t-(n+1)B_0,\qquad E=B_N-B_0,\qquad
T=(r^N-1)B_0-E.
$$

Here $A$ is a scalar, independent of the earlier label for a half. The drift of $r^{N-k}B$ is $r^{N-k}F$, where

$$
F=\sum_g U_g(B_g^+-rB)+D_g(rB_g^--B).
$$

The superscripts evaluate $B$ after the coordinate change. Rates out of range vanish. In particular for constant $B=1$ the defect is just $s\sum_g(D_g-U_g)$. The program certifies the following stronger inequalities for a nonconstant $B$,

$$
\begin{gathered}
B_0>0,\quad A>0,\quad F\ge0,\qquad -2sB_0\le E\le 2A,\quad E\le NsB_0,\\
(n+10)^2(1+4s)(3+4s)A\ge 3s(n+1)B_0.
\end{gathered}
$$

Since $S>N$, we have $0<T\le s S B_0(1+2/N)$. Thus

$$
g=\frac{r^N B_0-r^{N-k}B}{T}
$$

has the required boundary values and $Lg=-r^{N-k}F/T\le0$. Write $\bar g$ for the average under the singleton law, of weights $n/(n+1),1/(n+1)$. Direct subtraction gives

$$
\begin{aligned}
\Phi_0-\Phi_{\ell_N}&\ge \Phi_0-\bar g
=\frac{r^{N-1}[SA-(n+1)E]}{(n+1)ST}\\
&\ge \frac{r^{N-1}(S-N)A}{(n+1)ST}
\ge \frac{3s J_N(q)}{r(1+4s)(3+4s)}
\frac{n+1}{(n+2)(n+10)^2}.
\end{aligned}
$$

The last factor strictly exceeds $1/[(n+12)^2-1]$ by cross multiplication, also checked in the program. The term $S-N$ retains the cancellation needed at neutrality.

### Exact specification of B

Let $X=n/4-1$. The integer data in `TABLE` define polynomials in $X,s$. Read a list of width $w$ and starting exponent $b_0$ by taking entry $h$ (zero based) as the coefficient of $X^{\lfloor h/w\rfloor}s^{b_0+(h\bmod w)}$. The keys `V` and `T` use $(w,b_0)=(5,0),(1,1)$ respectively and define $V$ and $U$ (the latter is local to the following formula). For each tuple key $(u,v,e,f)$ take $(w,b_0)=(3,2)$ to define $V_{uvef}$. Then

$$
\begin{aligned}
B={}& n^3(n+3)V+s n^2(n-1)V(X,0)[i+j-n(a+b)]\\
&+n^2 U[(n+1)(i+j)+2n(a+b)]\\
&+\sum n^{3-u-v}V_{uvef}
  (i^u j^v a^e b^f+j^u i^v b^e a^f).
\end{aligned}
$$

The sum runs over the 13 tuple keys. The extra linear term involving $U$ is proportional to neutral reproductive value. It allows a positive first-order singleton correction while keeping the linear drift zero. In contrast to requiring $B_N\le B_0$, the proof allows an excess $E$ and pays for it using $SA$. This yields the quantitative estimate.

For discovery I used linear inequalities on coefficients with SciPy/HiGHS and exact integer linear algebra with FLINT in scratch work. The sign constraints are linear in the table. Combining feasible numerical solutions, solving the tight equalities exactly and rounding free coordinates gave an integer table after clearing denominators. Neither the search nor its accuracy is part of the proof. The verifier starts from the listed integers.

### Covering the entire state space

The class `Poly` implements sparse integer polynomial addition and convolution in $X,s$, with no truncation. The function `witness` substitutes $n=4+4X$ and checks each scalar inequality above by nonnegative coefficients of the difference. A required strict sign also has a positive term of $X$-degree zero. This covers $X=0$ as well as $X>0$ because $s>0$.

For fixed tip bits, $B$ has count degree at most three. Thus $F$ has degree at most five in each count. For a univariate polynomial $p$ of degree at most four define

$$
C_u(p)=\sum_{j=0}^u {u\choose j}\frac{{n\choose j}}{{4\choose j}}\Delta^j p(0),\qquad 0\le u\le4,
$$

where $\Delta$ is the forward difference. If $Y$ is the number of mutants in a uniform sample of four without replacement from a half with $i$ mutants, counting sampled $j$-subsets gives
$\mathbb E{Y\choose j}={4\choose j}{i\choose j}/{n\choose j}$. The Newton forward expansion therefore gives $p(i)=\mathbb E C_Y(p)$.

For each tip pair the program evaluates the polynomial extension of $F$ on the grid $0,\ldots,5$ in both counts. At each fixed first count it checks that the fifth difference in the second count vanishes, hence the degree there is at most four. This identity extends to all first counts since the fifth difference has degree at most five in the first count and vanishes at six points. The program forms the five controls in the second count. Each is still of degree at most five in the first count. For each it checks the fifth difference in the first count and forms the five controls again. Each transform uses the integer factor $24$, since $24{n\choose j}/{4\choose j}=(4-j)!n(n-1)\cdots(n-j+1)$. All 100 resulting polynomials have nonnegative coefficients. Independent samples in the two halves give $F$ as their convex combination divided by $24^2$. The extra grid point 5 is just polynomial evaluation even when $n=4$.

## Expanded exact functions for orders 6 through 20

The routine `chain` also identifies states related by swapping the halves and tips. There are $m=(n+1)(2n+3)-2$ transient orbits by counting fixed points of the swap and removing the boundaries. Order by decreasing $k$. Divide each row by its gcd. Let $D,L_+$ denote the diagonal totals minus transient transition matrices for decreases and unweighted increases respectively. Let $b_*$ be the unweighted rate column to fixation. Then

$$
(D+rL_+)f=rb_*.
$$

Here $D$ is upper triangular with positive diagonal. The routine `propose` uses a scalar sequence of powers of $-D^{-1}L_+$ modulo $2^{2203}-1$, Berlekamp–Massey and scaling by $\det D$ to suggest an integer denominator $W$. This only needs to find a candidate. A failed proposal would stop the check.

Starting with $f_0=0$, solve exactly for successive coefficient vectors by back substitution,

$$
D f_j=b_* W_{j-1}-L_+ f_{j-1},\quad 1\le j\le\deg W+1.
$$

Every division has zero remainder and the last vector is zero. Thus $(D+rL_+)\sum f_j r^j=rb_*W$ coefficient by coefficient. No modular inference is needed. Taking $P$ equal to $n$ times the core-singleton numerator plus the tip-singleton numerator and $Q=(n+1)W$ gives $\Phi=P/Q$. Horner translation to $s=r-1$ gives strictly positive coefficients of $Q$ and nonnegative coefficients of $G=r^{N-1}Q-SP$ with $G(0)=0$ and positive linear term.

For the stronger theorem the program additionally checks that

$$
[(n+12)^2-1](1+4s)(3+4s)S G-3r^{N-1}(S-N)Q
$$

has nonnegative coefficients and positive quadratic coefficient. Dividing by the positive common denominator proves the displayed bound, in particular for the outstanding $n=2,3$. The linear coefficient vanishes at $n=2$. Since the right-hand term has positive linear coefficient, this proves the limiting equality claimed above.

### Independent labeled check

For $N=6,8,10,12,14$, `labeled` constructs the graph vertex by vertex, enumerates every bit mask, and counts oriented cut edges by the actual parental degree and type. It checks both absorbing rows and compares every other row with the reduced rates, separately for each parental type. It assembles a second system from the labeled rows after checking equality within each orbit. At three distinct seeded random rational fitnesses per order it solves this system by fraction-free elimination and rational back substitution. The lifted vector satisfies every original labeled equation exactly after denominator clearing, so by uniqueness this is a full-chain solve. The average over all labeled singletons agrees with $P/Q$ in each case.

## Exact polynomial circuits through order 200

The following construction solves for the uniform fixation probability by eliminating every transient unknown. It gives a subtraction-free coefficient proof for the gap in a common, possibly unreduced, denominator. This avoids the expense of reconstructing large dense coefficient arrays.

### Gates and output polynomials

For each order, `rows` contains integer edge weights before the fitness multiplier and without gcd scaling. Indices $0,\ldots,m-1$ are transient, $m$ is a new source and $m+1,m+2$ are extinction and fixation. Start the source with edges of weights $n,1$ to the core and tip singletons. In a transient row $i$ multiply the weight to $j$ by $r=1+s$ exactly when $j<i$ or $j=m+2$. Denote these polynomial weights by $w_{ij}$, taking absent entries as zero. Include a reward column $v_i$ initially equal to $r^{N-k_i}F_i$ on transient rows and zero at the source. For the fixation solve alone this column can be omitted.

Eliminate $p=0,\ldots,m-1$ in that order. Put $d_p=\sum_j w_{pj}$. For each surviving row $i$ with an edge to $p$, replace the entire row simultaneously by

$$
w'_{ij}=d_p w_{ij}+w_{ip}w_{pj}\quad(j\ne i,p),\qquad
v'_i=d_p v_i+w_{ip}v_p.
$$

Discard the eliminated column and omit self edges. All other rows stay unchanged. This is a straight-line program with a matrix update at each gate. To check it, substitute the pivot equation $d_p x_p=\sum_j w_{pj}x_j+v_p$ in the row equation for $i$ and multiply by $d_p$. The term returning to $i$ cancels against the diagonal. In the fixation solve take rewards zero and boundary values $0,1$. In the reward solve take both boundary values zero. Each pivot has a positive exit since an original decrease leads to a later row or extinction and remains present until then.

Write $D_*,P_*,V_*$ for the final source weights to extinction and fixation and its reward, and $Q_*=D_*+P_*$. The two source solutions are exactly $P_*/Q_*$ and $V_*/Q_*$. Thus the first is the requested rational fixation function. The circuit may have large common factors. Exact evaluation can cancel a common positive factor in a row, including its reward, at any time. For orders through 20 the verifier additionally evaluates the fixation circuit at $r=2$ and compares with the expanded function.

### Why the circuit gives coefficient positivity

At a fixed order the code uses the same positive scale on every $B$ value to clear the powers of 4 in $X=(n-4)/4$. It extends a $4\times4$ grid for each tip pair by zero fourth differences, valid by cubic degree in each count. It then constructs all six coefficients of every $F_i$ directly from that order's actual transition rows. It verifies that $F_i$, $T$ and $C=SA-(n+1)E$ have nonnegative coefficients, with $[s]T>0$ and $[s^2]C>0$. This separate check runs at every even order from 10 through 200.

Let $h_i=r^N B_0-r^{N-k_i}B_i$. Then $-Lh_i=r^{N-k_i}F_i$, with boundary values $0,T$. By linearity the source value is $T\Phi+V_*/Q_*$. Direct singleton averaging also gives $r^{N-1}(sB_0-A/(n+1))$. Consequently

$$
\boxed{\displaystyle
\Phi_0-\Phi=
\frac{r^{N-1}C Q_*+(n+1)S V_*}{(n+1)S T Q_*}.}
$$

This is a polynomial identity after clearing denominators. In particular the numerator is the usual cross product $r^{N-1}Q_*-SP_*$ multiplied by $(n+1)T$. Every input to the displayed expression and the elimination gates is coefficientwise nonnegative in $s$. The first numerator summand and the denominator are nonzero. Thus this proves coefficient positivity using only sums and products, without assuming cancellation preserves signs. Equivalently, for any common degree $d$ large enough, substitute $s=z/(1-z)$ and multiply by $(1-z)^d$. Each power becomes $z^j(1-z)^{d-j}$, giving nonnegative Bernstein coefficients up to the positive binomial normalization. The same argument applies to the expanded checks.

### Circuit encoding and replay

Run `python3 -I run.py` for the complete proof. Run `python3 -I run.py --function 14` or `python3 -I run.py --function 200` to print one function as JSON. All coefficient lists are constant first in $s$. Through 20 the keys are `numerator` and `denominator` with the order `N`. For higher orders the fields `states`, `rows`, `masks` encode the polynomial gates just given. JSON object keys in rows are decimal target indices. The additional lists `F`, `T`, `C` supply the positivity proof. Bit $i-p-1$ in `masks[p]` selects row $i$ for the gate at $p$. Implicit zero inputs and the diagonal omission are as above. In particular one can recover the functions from the JSON without solving any further linear system.

The verifier constructs the masks by evaluating polynomial support with Boolean OR for addition and AND for multiplication. This is exact since there are no negative coefficients. Only a row with a positive edge to the pivot changes. Its new support is the union of its old support and the pivot support with $p,i$ removed. The source is a final layer at count zero. A pivot in layer $k$ can have surviving neighbors and incoming rows only in layers $k,k-1$ apart from sinks. Initially this follows from single replacements. Eliminating such a pivot adds edges only within those two layers, proving the claim by induction. Thus the scan ends before layer $k-2$. For maximum layer width $w$ the transient and source bits are stored modulo $4w+1$, with two dedicated sink bits. In an update, row indices and their live nonsink targets lie within layers $k,k-1,k-2$, so the encoding is injective there. The checker verifies nonempty pivot support, absence of a self edge and both final sink edges. It generates the gates without expanding their products.

## Scope, prior work and reproduction

* [Alcalde Cuesta, González Sequeiros and Lozano Rojo, PLoS ONE (2017)](https://doi.org/10.1371/journal.pone.0180549) proved orders 6, 8 and 10 by exact algebra and reported simulations at larger orders.
* [PR #162](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/162) by mt211211 gives an earlier all-orders cubic comparison proof and explicit functions through 40. [PR #97](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/97) reports a Lean formalization. These are prior all-orders claims. The cubic ansatz, hypergeometric controls and small-order proposal method here build on #162. The table and quantitative inequalities here were derived separately.
* [PR #289](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/289) gives explicit functions through 54 and the fixed-fitness leading term. [PR #322](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/322) extends the explicit calculation through 58.
* [PR #344](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/344) gives expanded functions through 66, studies the peak and size dependence, and gives the uniform asymptotic including $J_N$. Its asymptotic argument leaves the starting order unspecified. [PR #395](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/395) gives separate core and tip functions through 50 and results about biased initialization. The theorem here concerns uniform placement. It does not assert peak properties or a biased-placement classification.
* The contributions here are the explicit lower bound valid from order 6 with a sharp uniform multiplier, and finite polynomial circuits with coefficient certificates through 200. The expanded-array calculation stops at 20. The circuit representation and the all-orders inequality are separate from any record for expanded arrays. No earlier numerical result, sign claim or Lean build is assumed.

Developed with OpenAI Codex. The verifier uses only the Python standard library, arbitrary-precision integers and exact fractions. It rejects optimized mode. Randomness is seeded and affects only proposals checked by identities and the extra rational test points. There is no numerical error tolerance. The final line of the default run is the finite interval.

On the local Colima host a one-core, network-disabled replay in the official Python 3.12 Docker image took 33.6 seconds wall time with 62,616 KiB peak process RSS, measured by Linux getrusage. The sandbox limits are 600 seconds and 2 GiB. The checker compares the reported interval to the claim. The problem has no machine-readable target, so mathematical acceptance and interpretation of the circuit representation remain for human review.
