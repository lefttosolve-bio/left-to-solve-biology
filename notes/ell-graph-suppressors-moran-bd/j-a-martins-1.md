# Placement sensitivity in the abstract ℓ-graph chain

**Supplementary mathematical result for independent review.** This is a
mathematical generalization, not a new finite-record replay, a formal
verification, or a claim that the original conjecture
was previously unsolved. No physical or clinical inference is intended.

The ℓ-graph has a clique split into two halves of size $n$, plus two
adjacent tips, each joined to its own half. Write $N=2n+2$. In the
Birth–death chain a marked vertex has weight $r=1+s$, an unmarked vertex
weight one. Choose a vertex proportionally to weight and copy its mark to
a uniformly chosen neighbor. Write $F_c,F_t$ for the probabilities of
eventual full marking from a marked singleton in the core or at a tip.
Let $F_p=(1-p)F_c+pF_t$, $u=1/(n+1)$ (uniform singleton) and
$\phi=(1-1/r)/(1-r^{-N})$ (the complete-graph reference).

## A. Statement

For all sufficiently large $n$, **simultaneously for all $s>0$**, a tip is
better than a core start. Define $p_*(s)$ by $F_{p_*}=\phi$, and put
$$
L_n(s)=n^2[p_*(s)-u],\quad
H(s)=\frac{3(1+2s)}{(1+4s)(3+4s)},\quad
D_N(s)=1-\frac{Ns}{(1+s)^N-1}.
$$
Then
$$
 L_n(s)=H(s)D_N(s)\,[1+O(1/n)]
$$
uniformly on the positive half-line. The function $L_n$ increases strictly
from zero to a unique nondegenerate maximum and decreases strictly back
to zero. With $\kappa=10/3$ and
$y_0=\log N+\log\log N-\log\kappa$, the maximizer and maximum satisfy
$$
 N s_{\rm peak}=y_0+o(1),\qquad
 \max L_n=1-\frac{\kappa}{N}(y_0+1)-\frac2n+o(1/n).
$$

Thus every bias $0<p-u<\max L_n/n^2$ yields exactly two simple crossings
above neutrality, a bias equal to this threshold gives a double root,
and larger bias gives none. For $p=u+\theta/n^2$ and **fixed**
$0<\theta<1$, the two crossings satisfy
$$
 Ns_{\rm low}\longrightarrow y_\theta,\quad
 1-\frac{y_\theta}{e^{y_\theta}-1}=\theta,\qquad
 s_{\rm high}\longrightarrow s_\theta,\quad H(s_\theta)=\theta .
$$
For fixed $\theta\ge1$ there are eventually no crossings. No effective
bound on how large $n$ must be is claimed. This note does not classify
fitness below one.

### Relation to existing work

* [PR 162](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/162)
  and [PR 97](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/97)
  address the original uniform singleton sign for all orders;
  [PR 433](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/433)
  gives a quantitative all-order comparison.
* [PR 289](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/289)
  develops the fixed-fitness expansion. We build directly on the
  degree-five witness and uniform error strategy of
  [woud420, PR 344](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/344)
  (inspected at c86322fd27565ecdce836b90e51eb2ebc187f3d1).
  Its maximum is that of the **uniform gap**, not the critical placement;
  the former stays away from neutrality, whereas our latter tends to it.
* [matthew-walters, PR 395](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/395)
  gives the critical-placement classification for orders 6 through 50
  and an interval of positive biases of order $n^{-4}$ with at least two
  crossings for every order. The extension here is a uniform large-order
  classification on $r>1$, the sharp $n^{-2}$ scale and the logarithmic
  location of the threshold. This concerns a variation of the original
  uniform-initialization problem.

## B. A reproducible polynomial witness

Let $x=1/n$, $q=1/r$, and use core counts $i,j$, tip bits $a,b$,
$m=i+j$, $h=i-j$, $k=m+a+b$. Ignore holding transitions. Before the
factor $r$ on increases, take the following rates $U,D$ (the common
positive scaling cancels in probabilities):
$$
\begin{array}{c|cc}
 & U&D\\ \hline
i&(1-xi)((1+x)m+2a)&i((1+x)(2-xm)+2x(1-a))\\
a&x((1+x)i+2b)(1-a)&a((1+x)(1-xi)+2x(1-b)).
\end{array}
$$
Swap the two halves for the other coordinates. These rates count directed
edges of opposite types divided by the degree of the parent, times
$2n(n+1)/n^2$. The total exit rate is $\Lambda=\sum_g(rU_g+D_g)$.
It is at least $r$: every nontrivial cut has at least $n$ edges and
each increase contributes at least $r/n$ in this scaling.
The mean change of $q^k B$ per jump is $q^k\mathcal D B/\Lambda$, where
$$
 \mathcal D B=\sum_g U_g(B_g^+-r B)+D_g(r B_g^--B).
$$

The accompanying **verify_ell.py** uses the common denominator of PR 344
in factored form but reconstructs the complete table by exact triangular
polynomial division, rather than consuming the large compressed table.
It uses only Python's standard library. Run with
**python3 -I verify_ell.py**. The resulting 175 nonzero polynomial rows
also matched the upstream data in a separate comparison. That comparison
is not needed for this proof.

Take $B$ of the form
$$
 B=\sum_{i'+j'\le d\le5} x^d m^{i'}h^{j'}
       P_{di'j'ab}(s)/Q(s),
$$
with nonnegative exponents. The degree-60 $Q$ is specified in the checker
and all its coefficients are positive. To reconstruct, operate with
$2\mathcal D$ to clear the halves $(m\pm h)/2$. At each $x$-degree, solve
by decreasing count degree, then increasing number of marked tips. At
zero $x$-shift the diagonal coefficient on $m^{i'} h^{j'}$ is
$-4j'-2(a+b)-4s(i'+j'+a+b)$; only the constant for empty tips has
zero diagonal and it is prescribed by $B_{\rm empty}=1$.
The checker expands every shift by the binomial theorem and tests the
resulting polynomial identities, including the following facts.

1. Numerator degrees are at most 60. Each count monomial of degree $l$
   vanishes to order at least $l$ in $s$. At $s=0$, $B=1$. The nonzero
   drift terms all have $x$-degrees 6 or 7, count degree $l\le6$ and
   vanish to order at least $\max(1,l)$ in $s$.
2. With subscripts $c,t$ for singleton values, let
   $\alpha=(B_c+x B_t)/(1+x)-1$ and $\beta=B_{\rm full}-1$.
   At $x=0$, $B_c=1$ and $B_t=(1+s)/(1+2s)$.
   In $(1+x)\alpha$ the first two powers $x^0,x^1$ vanish, the
   $x^2$ coefficient is $A(s)=3s/[(1+4s)(3+4s)]$, and the numerator
   degrees through $x^5$ are at most 59.
3. At $s=0$ the derivative of $B$ is $C(x)m+T(x)(a+b)$, where
   $C=x-3x^2+6x^3+O(x^4)$, $T=-1+4x-10x^2+22x^3+O(x^4)$,
   and $(1+x)(T-1)=2(C-1)+O(x^6)$. At $x=0$ the $s^2$ coefficient
   of $\beta$ vanishes (substitute $m=2/x,h=0$ before setting $x=0$).
   No negative $x$-powers occur in that substitution.

These are finite algebraic identities. The analytic passage to all large
orders follows next. All bounds below use constants independent of $n,s$
in the indicated ranges.

## C. Error estimates including two derivatives

For $0<s\le1$ correct $B$ by adding
$s[1+2(C-1)/(1+x)-T](a+b)$, as in PR 344. This is $O(x^6s)$.
The linear coefficient of $q^k B$ at neutrality becomes
$(C-1)[m+2(a+b)/(1+x)]$, harmonic by reciprocal-degree weighting.
Consequently the drift now vanishes to second order in $s$. The correction
in $\mathcal D B$ contributes just a linear term and a quadratic term
whose coefficient is $O(x^6(1+m))$ since the core and tip rates are $O(1+m)$. The linear term
exactly cancels the previous linear drift. With $b_0=\min(ns,1)$, the
conditional expected increment $f$ of the corrected $q^k B$ obeys
$$
 |s^j\partial_s^j f|\le C_0 x^6 b_0^2,\qquad j=0,1,2.            \tag{2}
$$
Indeed, the count-degree-zero and -one terms after cancellation have
coefficients $O(s^2)$ and all degrees $l\ge2$ contribute $O((sm)^l)$,
with $|h|\le m$. The extra factor $q^k\le e^{-sm/2}$ absorbs fixed
powers of $sm$, including those from two scaled derivatives. For
$ns\le1$ use $m\le2n$ to extract $(ns)^2$. Differentiation of
$\Lambda^{-1}$ costs a bounded factor at this scale because
$0\le s\Lambda'/\Lambda\le1$.

For $s>1$ instead use the uncorrected witness except that each singleton
value of $q^k B$ is replaced by its mean at the next jump. At a singleton
the adjustment to $B$ is $\mathcal D B/\Lambda$, which is $x^6$ times a
bounded smooth rational function of $x,q$ on $0\le x,q\le1/2$.
To see this multiply numerator and denominator by $q$, use the degree
bounds and $q^{60}Q(1/q-1)>0$ including the limiting value at zero;
at singletons $\sum U_g=2(1+x)$. Thus the adjustment to $q^kB$ is
$O(x^6 q)$ and only affects the drift at a neighboring state with $k=2$
through a loss, of probability $O(q)$. The singleton drift itself is now
zero. At $k\ge2$ the original drift per jump is
$O(x^6(1+k)^6 q^k)$ by the degree bounds on the rational expansion and
$\Lambda\ge r$. The same bounds hold with a further factor $(1+k)^j$
after $j$ scaled derivatives. It follows that
$$
 |s^j\partial_s^j f|\le C_1 x^6 q^2,\qquad j=0,1,2,\ s>1.       \tag{3}
$$

Here is a stochastic derivative estimate that also works at the moving
peak. Let $\tau$ be the number of jumps to absorption and
$M$ the largest mean of $\tau$ over starts. For the sum $W$ of weights
$w_v=2n/\deg(v)\in[1,2]$ of all marked vertices, a cut edge from marked
$u'$ to unmarked $v$ contributes conditional mean increment
$s w_{u'}w_v/(r w_{u'}+w_v)\ge s/(4r)$ given that this edge is used.
The squared increment is at least one, so $W^2$ has mean increment at
least one. Stopping at $\tau$ or a fixed cutoff and using $W\le2N$
gives $M=O(\min(n^2,nr/s))$. The Markov inequality and Markov property
give $\Pr(\tau>l)\le C e^{-c l/M}$ by blocks of length $\lceil 2M\rceil$.

For a fixed start let $E$ be the final expectation of the adjusted
$q^k B$ minus its initial value, so $E=\mathbb E\sum_{l<\tau}f(X_l)$.
If $|s^j f^{(j)}|\le V$ for $j=0,1,2$, then
$$
 |s^j E^{(j)}|\le C V M \big(1+(s\sqrt M/r)^j\big),
 \qquad j=0,1,2.                                            \tag{4}
$$
For a path through step $l$, let $Z_l$ be its log-probability derivative,
using a fixed absorbing transition after stopping. Each increment has
conditional mean zero and absolute value $\le2/r$, since a nonzero
jump probability is a constant times $1/\Lambda$ or $r/\Lambda$.
The log-probability second derivative is bounded by $2l/r^2$ in
absolute value. Thus $\mathbb E Z_l^2\le4l/r^2$ and
$\mathbb E Z_l^4\le C l^2/r^4$: expand the fourth power after one
increment; the cubic-in-$Z$ term cancels, and the remaining increase is
bounded using the second moment and Cauchy–Schwarz. Differentiate each
path summand once or twice, using $Z_l$ and $Z_l^2+Z_l'$ as probability
multipliers. Cauchy–Schwarz with $\mathbf1_{\{\tau>l\}}$ and the
geometric tail bounds their surviving absolute expectations by
$C\sqrt l\, e^{-c l/(2M)}/r$ and $C l\,e^{-c l/(2M)}/r^2$. Summing
proves (4). Termwise differentiation is legitimate for fixed $n$ on
compact parameter subintervals by the same geometric estimates.

## D. The normalized threshold

Use the adjusted values and let $E_c,E_t$ denote the two errors from (4),
$E_u=(E_c+xE_t)/(1+x)$. Write $d_0=1-q^N$,
$d=d_0-q^N\beta$, and $Z=B_c-B_t$. The absorption identities are
$$
 d(\phi-F_u)=q\alpha-\phi q^N\beta+E_u,\qquad
 d(F_t-F_c)=q Z+E_c-E_t.
$$
They follow by evaluating $q^k B$ at the two absorbing states.
In particular, when the denominator is nonzero,
$$
 L_n(s)=
 \frac{\alpha-s q^N\beta/d_0+E_u/q}
      {x^2[Z+(E_c-E_t)/q]}.                                   \tag{5}
$$
Below $O_2(V)$ means the value and each derivative through order two
multiplied by the corresponding power of $s$ are $O(V)$.

For $0<s\le1$, put $a_0(x)=\partial_s\alpha|_{s=0}$ and
$B_\infty(s)=s/(1+2s)$. The finite identities imply
$$
\begin{aligned}
 a_0&=x^2-5x^3+O(x^4),\\
 \alpha&=a_0 A(s)+O_2(x^3s^2),\\
 \beta&=N a_0 A(s)+O_2(xs^2+s^3),\\
 Z&=B_\infty(s)\,[1-3x+O_2(x^2+xs)] .
\end{aligned}
$$
For $\alpha$ subtract the main term: the zero and first derivatives in
$s$ at zero and the coefficients through $x^2$ cancel. For $\beta$ the
linear term cancels because the adjusted derivative is additive over
vertices, so its full-state value equals $N$ times its uniform singleton
average. The $s^2$ coefficient is $O(x)$ by the full-state check, and
$N a_0=O(x)$. For $Z/B_\infty$, cancel the removable singularity at
zero and use the exact $x=0$ term and $C-T=1-3x+O(x^2)$. These
Taylor estimates and their scaled derivatives follow from smooth
rational functions on a compact rectangle.

Now $d_0\asymp b_0$, $q^N\le e^{-Ns/2}$ and $q^N\beta/d_0=O(x^2)$,
so $d>0$ for large $n$. The factor $D_N$ is comparable to $b_0$,
with its first two scaled derivatives $O(b_0)$: for $Ns\le1$ this follows
by expanding $((1+s)^N-1)/(Ns)=1+(N-1)s/2+\cdots$ with bounded
scaled remainders; away from zero use monotonicity of $D_N$, the
exponential bound on $q^N$ and the expression $D_N=1-Nsq^N/d_0$.
In the numerator of (5), after division by $x^2 B_\infty$, the two
deterministic main terms combine to $(a_0/x^2) H D_N$.
The deterministic remainder has size $O_2(x b_0)$: the $\alpha$ term
costs $O_2(xs)$ and the $\beta$ term is bounded, including scaled
derivatives, by a constant times
$$
 x (1+Ns)^2 e^{-Ns/2}\big[(Ns)^2+(Ns)^3\big]/b_0 .
$$
The stochastic term has the same required bound by (2),(4), since
$$
 \frac{x^6 b_0^2 M}{x^2s}
       \big(1+s^2 M/r^2\big)
 \ \lesssim\ \frac{x^2 b_0^2}{s}(1+ns)
 \ \lesssim\ x b_0 .
$$
The errors in the bracket in the denominator after division by
$B_\infty$ are still smaller (an extra $x^2$ in the stochastic term).
Thus $F_t-F_c>0$ and
$$
 L_n(s)=H(s)D_N(s)+O_2(x b_0)\qquad(0<s\le1).                 \tag{6}
$$

For $s>1$, $Z=B_\infty+O_2(x)$ by the finite identities and the smooth
singleton correction. Also
$\alpha=x^2 A(s)+O_2(x^3/r)$. For this last step the coefficients
through $x^5$ have the necessary $1/r$ factor by their degrees. The
combined remaining term is $x^6$ times a smooth function of $x,q$
vanishing at $q=0$: at that limit the corrected singleton values of $B$
are exactly $\sum D_g/\sum U_g$, because the neighbors after an increase
have bounded $B$. For core and tip these ratios are respectively
$(2+3x-x^2)/(2+2x)$ and $(1+3x)/(2+2x)$, with uniform mean one.
The full-state value is bounded. All terms with $q^N$ are negligible
even with two scaled derivatives. Equation (3) with (4) and $M=O(n)$
gives $E_c,E_t=O_2(x^4/r^2)$. Hence $d>0$, $F_t-F_c>0$ and
$$
 L_n(s)=H(s)+O_2(x/r)\qquad(s>1).                            \tag{7}
$$
The two choices of adjustment give estimates for the same analytic
fixation functions at their joining point. Analyticity follows from the
finite nonsingular transient system. Equations (6) and (7) prove the
uniform relative estimate.

## E. Shape, peak and crossing laws

$H$ is strictly decreasing with $H(0)=1$, $H'(0)=-\kappa$.
On $s\ge1$, $-sH'(s)\asymp1/r$, so (7) makes $L_n'<0$ there
for all large $n$. On any compact positive interval away from zero,
$D_N$ tends to one with its first two derivatives, giving the same sign.
When $y=Ns$ stays bounded, $D_N(y/N)$ and its first two $y$-derivatives
converge uniformly to those of $1-y/(e^y-1)$, with the removable
singularity filled in. This follows by the binomial expansion of
$((1+y/N)^N-1)/y$ on bounded intervals. The limiting first derivative
is strictly positive, including $1/2$ at zero. In (6) the ordinary
first-derivative error is $O(xb_0/s)=O(1)$ there, while the leading
derivative has positive order $N$. Thus $L_n'>0$ in this range.

Consider any sequence of critical points as $n\to\infty$.
Necessarily $s\to0$, $y\to\infty$. Put $v=N\log(1+y/N)$.
Direct differentiation gives
$$
 \partial_y D_N(y/N)
 =\frac{e^v[y/(1+y/N)-1]+1}{(e^v-1)^2}
 \sim y e^{-v}.
$$
The derivative error in (6) is now $O(1/y)=o(1)$. At a critical point
this forces $N y e^{-v}\to\kappa$. Taking logarithms gives
$v=\log N+\log y-\log\kappa+o(1)$. Since $v\ge y/2$, this first gives
$y=O(\log N)$ and then $v=y+o(1)$, whence $y=y_0+o(1)$.

Uniformly on $|y-y_0|\le1$ another differentiation gives
$\partial_y^2D_N(y/N)=-(1+o(1))y e^{-y}$: here
$v=y+o(1)$, $v'\to1$ and $v''=O(1/N)$. Consequently
$$
 L_n''(s)=-(1+o(1))\kappa N e^{-(y-y_0)}<0
$$
there, because the error in (6) is $O(x/s^2)=O(N/\log^2 N)$ in the
second derivative. Hence all critical points eventually lie in a single
strictly concave interval, and the endpoint derivative signs give
exactly one. This argument localizes all critical points by contradiction:
any exceptions for arbitrarily large orders would form an excluded
sequence.

At the peak $D_N=1-\kappa/N+o(1/N)$. The deterministic remainder after
normalization in (5) is $o(x)$ by the bounds leading to (6), and so is
the stochastic term **in value**, since (4) for $j=0$ gives the sharper
$O(x^2/s)=O(x/y)$ there. Thus the remaining multiplier is
$(1-5x+O(x^2))/(1-3x+o(x))=1-2x+o(x)$.
Expanding $H=1-\kappa y/N+O(y^2/N^2)$ proves the stated peak height.
The crossing count follows by strict monotonicity and the sign of
$F_t-F_c$. Applying (6) on each fixed $y$ interval and (6)–(7) on fixed
$s$ intervals brackets the two roots for every fixed $0<\theta<1$;
strict monotonicity of the limiting functions gives the asserted limits.

## Near-critical placement window

The same estimates give a local profile. Uniformly for bounded $z$,
in the $C^2$ sense with derivatives taken in $z$,
$$
N\big[L_n^*-L_n((y_0+z)/N)\big]\longrightarrow
\kappa(z+e^{-z}-1).
$$
Here $L_n^* = \max L_n$. The proof expands $ND_N$ through its deficit
$\kappa e^{-z}$ uniformly on the window and $H$ through its linear term;
the common $-2/n$ multiplier cancels from the difference. The ordinary
derivative error in (6) is $O(1/\log N)$ and the second-derivative error
in the normalized window is $O(1/\log^2 N)$. The value error is $o(1)$
after multiplication by $N$ by the sharpened estimate used for the height.
Thus for $N[L_n^*-n^2(p-u)]\to\lambda>0$, the rescaled crossings are
$Ns_\pm=y_0+z_\pm+o(1)$, where $\kappa(z+e^{-z}-1)=\lambda$. For
$0<\eta_n=L_n^*-n^2(p-u)=o(1/N)$, uniform negative curvature near
the peak gives $s_\pm=s_{\rm peak}\pm\sqrt{2\eta_n/(\kappa N)}(1+o(1))$,
with the multiplicative error applying to the displacement.

## F. Simpler finite-order consequence, separate from the asymptotics

Conditional only on the explicit lower bound in PR 433, a short argument
also sharpens the range of guaranteed two-crossing examples at **every**
$n\ge2$. For any
$$
 0<\delta\le\frac{1}{32[(n+12)^2-1]},\qquad p=u+\delta,
$$
$F_p-\phi$ has signs $+,-,+$ at
$r=1,\ 5/4,\ 12n/[(n-1)\delta]$ respectively. This does not claim
uniqueness between those points.

At neutrality the reciprocal-degree-weighted marked mass is a martingale
and gives a strict tip advantage. At $s=1/4$ the bound in PR 433 is
strictly greater than $(3/40)J_N/[(n+12)^2-1]$, where $J_N$ is the
probability that two independent draws with masses proportional to
$q^i$ on $0,\ldots,N-1$ sum to at most $N-2$. Each draw is stochastically
at most uniform, so $J_N\ge(N-1)/(2N)\ge5/12$. The bias changes the
average by at most $\delta$.

For the third sign use the endpoint argument of PR 395. Put
$e=\delta(n-1)/(2n)$ and take $q=e/6$. Across every cut the loss/gain
ratio is at most $2q$ because degrees differ by a factor at most two,
so $(2q)^k$ is a supermartingale and extinction from a pair costs at
most $4q^2$. Immediate loss from a singleton costs at most $q$ times
its incoming replacement weight. The two incoming weights are
$1-1/(2n)+1/(n+1)$ and $1/2+1/(n+1)$; their mean under $p$ is
$1-e$. Therefore extinction costs at most $q(1-e)+4q^2=q-2q^2$,
strictly below $(q-q^N)/(1-q^N)$, as required.


## Exact checks and scope

Save the first block as `verify_ell.py`, and the second as `check_ell_operator.py` in the same directory. Run each with `python3 -I -B`. The first reconstructs 175 nonzero polynomial rows and verifies the residual and boundary conditions. The second independently enumerates directed labelled edges and tests the polynomial operator on 129,024 points. Its degree bounds make those operator identities exact. Neither script is a Lean proof or an effective cutoff for the asymptotic theorem; the stopping-time and error estimates are justified in the main text.

```python
"""An independent exact recurrence for the large-n ell-graph witness.

Standard library only. Does not read or execute a downloaded certificate.
The common denominator factorization and expansion pattern are from
woud420's proposed certificate in lefttosolve-bio/left-to-solve-biology PR 344;
the additional singleton and bias calculations are this note's checks.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import comb
from fractions import Fraction


def require(q):
    if not q:
        raise ArithmeticError("polynomial identity failed")


def mul(v, a, b):
    """Multiply ascending coefficient array by a+b*s."""
    return [a*v[0]] + [a*v[j]+b*v[j-1] for j in range(1,len(v))] + [b*v[-1]]


def denominator():
    f = [16986931200]
    for b,a,k in ((2,1,8),(3,1,4),(3,2,2),(4,1,5),(4,3,5),(5,1,2),(5,3,2),
                  (6,1,4),(6,5,4),(8,1,3),(8,3,3),(8,5,3),(8,7,3),
                  (10,1,2),(10,3,2),(10,7,2),(10,9,2),
                  (12,1,1),(12,5,1),(12,7,1),(12,11,1)):
        for _ in range(k):
            f = mul(f,a,b)
    require(len(f) == 61 and min(f)>0)
    return f


D = denominator()
tip_pairs = list(product(range(2),repeat=2))
def zero(): return [0]*len(D)
def residual(): return [0]*(len(D)+1)


def add(acc, vec, scale=1):
    for j,c in enumerate(vec):
        acc[j] += scale*c


def divide(vec, a, b):
    """Exact polynomial division by nonconstant linear divisor a+b*s."""
    out=zero()
    r=vec[:]
    for j in range(len(r)-1,0,-1):
        q,mod = divmod(r[j],b)
        require(not mod)
        out[j-1]=q
        r[j-1]-=a*q
    require(r[0]==0)
    return out


@lru_cache(None)
def column(u,v,aa,bb):
    """Apply twice the conjugated generator to one m^u h^v tip indicator.

    Every term has an x^d m^i h^j multiplier times an affine form in s.
    m=i_mut+j_mut, h=i_mut-j_mut, x=1/n and r=1+s.
    """
    col = defaultdict(lambda: [0,0])
    def insert(rates, dm, dh, c0, c1):
        for d,i,j,w in rates:
            if not w: continue
            for z in range(u+1):
                for t in range(v+1):
                    C = w*comb(u,z)*comb(v,t)*dm**(u-z)*dh**(v-t)
                    if C:
                        p=col[d,i+z,j+t,a,b]
                        p[0]+=C*c0
                        p[1]+=C*c1
    for a,b in tip_pairs:
        for sigma,me,other in [(1,a,b),(-1,b,a)]:
            # Twice the core U,D rates:
            # (2-x(m+sigma*h))*((1+x)m+2*me),
            # (m+sigma*h)*((1+x)*(2-x*m)+2*x*(1-me)).
            core_up = [(0,1,0,2),(0,0,0,4*me),(1,1,0,2-2*me),
                       (1,0,1,-2*sigma*me),(1,2,0,-1),(1,1,1,-sigma),
                       (2,2,0,-1),(2,1,1,-sigma)]
            core_dn = [(0,1,0,2),(0,0,1,2*sigma),(1,1,0,4-2*me),
                       (1,0,1,sigma*(4-2*me)),(1,2,0,-1),(1,1,1,-sigma),
                       (2,2,0,-1),(2,1,1,-sigma)]
            tip_up = [(1,1,0,1),(1,0,1,sigma),(2,1,0,1),(2,0,1,sigma),
                      (1,0,0,4*other)] if me==0 else []
            tip_dn = [(0,0,0,2),(1,0,0,6-4*other),(1,1,0,-1),(1,0,1,-sigma),
                      (2,1,0,-1),(2,0,1,-sigma)] if me else []
            if (aa,bb)==(a,b):
                insert(core_up,1,sigma,1,0)
                insert(core_up,0,0,-1,-1)
                insert(core_dn,-1,-sigma,1,1)
                insert(core_dn,0,0,-1,0)
                insert(tip_up,0,0,-1,-1)
                insert(tip_dn,0,0,-1,0)
            if (aa,bb)==((1-a,b) if sigma==1 else (a,1-b)):
                insert(tip_up,0,0,1,0)
                insert(tip_dn,0,0,1,1)
    return {k:value for k,value in col.items() if any(value)}


def reconstruct():
    drift=defaultdict(residual)
    coeff={}
    order=lambda i,j,a,b: (-(i+j),a+b,i,j,a,b)
    for d in range(6):
        keys = sorted(((u,v,a,b) for u in range(d+1) for v in range(d+1-u)
                       for a,b in tip_pairs), key=lambda k:order(*k))
        for u,v,a,b in keys:
            k=(d,u,v,a,b)
            op=column(u,v,a,b)
            if (u,v,a,b)==(0,0,0,0):
                z=D if not d else zero()
                require(not any(drift[k]))
            else:
                diag=op[0,u,v,a,b]
                require(diag==[-4*v-2*(a+b),-4*(u+v+a+b)])
                z = divide([-c for c in drift[k]],*diag)
            if not any(z): continue
            require(not any(z[:u+v]))
            coeff[k]=z
            for (dx,i,j,c,e),lin in op.items():
                if dx==0: require(order(i,j,c,e)>=order(u,v,a,b))
                add(drift[d+dx,i,j,c,e],mul(z,*lin))
    for (d,u,v,a,b),z in drift.items():
        if any(z): require(6<=d<=7 and u+v<=6 and not any(z[:max(1,u+v)]))
    print("Nonzero witness entries:",len(coeff))
    print("Nonzero residual monomials by tip state:",
          [sum(int(any(z)) for (d,u,v,a,b),z in drift.items() if (a,b)==ab)
           for ab in tip_pairs])
    return coeff


def gradient(poly):
    return Fraction(poly[1]*D[0]-poly[0]*D[1], D[0]**2)


def boundaries(coeff):
    def bc(d,m,h,a,b):
        ans=zero()
        for (k,i,j,one,two),vec in coeff.items():
            if (d,a,b)==(k,one,two):
                add(ans,vec,m**i*h**j)
        return ans
    core=[bc(d,1,1,0,0) for d in range(6)]
    tip=[bc(d,0,0,1,0) for d in range(6)]
    C=list(map(gradient,core));T=list(map(gradient,tip))
    require(C[:4]==[0,1,-3,6] and T[:4]==[-1,4,-10,22])
    for d in range(6):
        require((T[d]-int(d==0))+(T[d-1]-int(d==1) if d else 0)==2*(C[d]-int(d==0)))
    full=zero()
    for d in range(6):
        for i in range(d+1):
            for j in range(d+1-i):
                for a,b in tip_pairs:
                    z=coeff.get((d,i,j,a,b),zero())
                    require(z[0]==D[0]*int(d==0))
                    require(gradient(z)==C[d]*int((i,j)==(1,0))+
                            T[d]*(a+b)*int(i+j==0))
                    if a==b==1 and i==d: add(full,z,2**i)
                    if a==b==0 and i+j==0: require(z==(D if not d else zero()))
                    require(z==[(-1)**j*t for t in coeff.get((d,i,j,b,a),zero())])
    require(full[2]*D[0]**2-full[1]*D[0]*D[1]+full[0]*(D[1]**2-D[0]*D[2])==0)
    # Exact leading tip formula, and enough terms of the uniform singleton expansion.
    require(mul(tip[0],1,2)==mul(D,1,1))
    require(core[0]==D)
    avg=[zero() for _ in range(7)]
    for k in range(6):
        add(avg[k],core[k]);add(avg[k+1],tip[k])
    add(avg[0],D,-1);add(avg[1],D,-1)
    require(not any(avg[0]+avg[1]))
    require(all(v[0]==0 and (d==6 or v[-1]==0) for d,v in enumerate(avg)))
    require(mul(mul(avg[2],1,4),3,4)==[0]+[3*t for t in D]+[0])
    A=list(map(gradient,avg))
    require(A[:4]==[0,0,1,-4])
    print("Core gradients:", *C)
    print("Tip gradients:", *T)
    print("Gradients of (1+x)alpha:", *A)
    print("All identities pass.")


if __name__=="__main__":
    boundaries(reconstruct())

```

```python
"""Direct labelled-graph certificate for every generator column in verify_ell.py.

Run: python3 -I check_ell_operator.py (standard library only).
The expected value is constructed from the graph, not the monomial expansion.
"""
from collections import Counter
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path


def load_column():
    path = Path(__file__).with_name("verify_ell.py")
    spec = spec_from_file_location("ell_certificate", path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.column


def graph(n):
    """Clique on 2n sites; site 2n+t linked to half t and to the other tip."""
    neighbors = [set() for _ in range(2*n+2)]
    for site in range(2*n):
        neighbors[site].update(set(range(2*n)) - {site})
        tip = 2*n + site//n
        neighbors[site].add(tip)
        neighbors[tip].add(site)
    neighbors[2*n].add(2*n+1)
    neighbors[2*n+1].add(2*n)
    return neighbors


def labelled_moves(n, neighbors, i, j, a, b):
    """Aggregate only directed edges changing a bit; do not use count rates."""
    S = set(range(i)) | set(range(n, n+j))
    if a:
        S.add(2*n)
    if b:
        S.add(2*n+1)
    out = Counter()
    for parent, adjacent in enumerate(neighbors):
        # n^2 times twice the common scaling 2n(n+1)/n^2.
        scale, remainder = divmod(4*n*(n+1), len(adjacent))
        if remainder:
            raise ArithmeticError("nonintegral edge multiplier")
        for child in adjacent:
            if (parent in S) == (child in S):
                continue
            target = S ^ {child}
            left = sum(k < n for k in target)
            right = sum(n <= k < 2*n for k in target)
            state = (left+right, left-right, int(2*n in target), int(2*n+1 in target))
            out[parent in S, state] += scale
    return tuple((up, state, weight) for (up, state), weight in out.items())


def prepare():
    rows = []
    for n in (7, 8, 9):
        neighbors = graph(n)
        for i, j, a, b in product(range(8), range(8), range(2), range(2)):
            moves = labelled_moves(n, neighbors, i, j, a, b)
            rows.append((n, (i+j, i-j, a, b), moves))
    return rows


def verify(column):
    rows = prepare()
    checked = 0
    for u in range(6):
        for v in range(6-u):
            for A, B in product(range(2), repeat=2):
                terms = column(u, v, A, B)
                grouped = {ab: [] for ab in product(range(2), repeat=2)}
                for (d, l, k, a, b), (c0, c1) in terms.items():
                    if not (0 <= d <= 2 and l >= 0 and k >= 0 and l+k <= u+v+2):
                        raise ArithmeticError("degree outside interpolation range")
                    grouped[a, b].append((d, l, k, c0, c1))

                def basis(state):
                    m, h, first, second = state
                    return m**u * h**v if (first, second) == (A, B) else 0

                for n, state, moves in rows:
                    m, h, a, b = state
                    old = basis(state)
                    for s in (0, 1):
                        r = 1+s
                        direct = 0
                        for up, target, weight in moves:
                            new = basis(target)
                            direct += weight * ((new-r*old) if up else (r*new-old))
                        expanded = sum(n**(2-d) * m**l * h**k * (c0+s*c1)
                                       for d, l, k, c0, c1 in grouped[a, b])
                        if direct != expanded:
                            raise ArithmeticError((n, state, s, u, v, A, B, direct, expanded))
                        checked += 1
    if checked != 129024:
        raise ArithmeticError(("incomplete grid", checked))
    print(checked, "exact labelled-graph generator checks; degrees (2,7,7,1).")


if __name__ == "__main__":
    verify(load_column())
```

---

## An explicit finite bias certificate for the abstract ℓ-graph

This comparison is independent of the asymptotic witness and its derivative estimates. It uses **one external mathematical assumption**, the uniform-gap lower bound proposed in [PR 433](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/433). It adapts the endpoint argument of [PR 395](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/395). It is not a new uniform-initialization record.

### Statement

Take a clique of size $2n$ partitioned into two equal halves, two tips joined to each other, and each tip joined to its own half, $n\ge2$. In the abstract chain a vertex is chosen with weight $r$ when marked and 1 otherwise, and copies its status to a uniformly chosen neighbor. Write $F_c,F_t$ for the probabilities of eventual full marking from a core or tip singleton and $F_p=(1-p)F_c+pF_t$.

Set $N=2n+2$, $u=1/(n+1)$, $P=(n+12)^2-1$, $d=2n/(n+1)$, $\beta=d-1$, $s=r-1>0$, $q=1/r$, and
$$
\phi=\frac{1-q}{1-q^N},\qquad D_N=1-\frac{Ns}{r^N-1},\qquad
C_n(s)=\frac{3(1+ds)D_N}{(1+4s)(3+4s)}.
$$
With $p=u+\delta$, every
$$
0<\delta\le b_n(s):=\frac{(1-u)C_n(s)}{\beta P+C_n(s)}
$$
gives signs $+,-,+$ for $F_p-\phi$ at the three fitnesses $1,\ 1+s,\ 12n/[(n-1)\delta]$ respectively. In particular there are at least two distinct sign changes above one. There is no assertion of uniqueness or an all-order classification here.

**Simple fixed comparator:** $s=1/4$ works simultaneously for every $n\ge2$ and $0<\delta\le9/(20P)$. **Moving comparator:** $s=n^{-1/2}$ gives $n^2 b_n(s)\to1$. Hence every fixed bias $\delta=\theta/n^2$ with $0<\theta<1$ eventually gives at least two sign changes, with no error estimates from a large-state perturbation calculation.

### Unconditional ordering for every size

In fact $F_c<\phi<F_t$ for every $n\ge2$ and $s>0$. This fact uses neither a uniform-gap premise nor a large-size approximation.

On any connected undirected nonregular graph, fix $\lambda>0$, set $w_v=\lambda/\deg(v)$, and consider
$$
V_\lambda=\prod_{v\ \mathrm{marked}} (1+s w_v)^{-1}.
$$
For an edge with marked endpoint $i$ and unmarked endpoint $j$, the contribution from its two directions to the drift divided by $V_\lambda$, after removing the common positive normalization, is
$$
r w_i\left(\frac{1}{1+s w_j}-1\right)+w_j s w_i
=\frac{s^2 w_i w_j(w_j-1)}{1+s w_j}.
$$
Take $\lambda$ equal to the maximum degree. This gives a submartingale; its value from a maximum-degree singleton is $q$, and its full-state value $V_{\rm all}$ is **strictly below** $q^N$ by nonregularity. Consequently the fixation probability is at most $(1-q)/(1-V_{\rm all})<\phi$. With $\lambda$ equal to the minimum degree we obtain a supermartingale, a minimum-degree singleton still has value $q$, and the full-state value is **strictly above** $q^N$. Its fixation probability is at least $(1-q)/(1-V_{\rm all})>\phi$. Optional stopping here uses boundedness and almost-sure absorption, which follows from connectivity and finiteness. The result applies to the core and tips of the specified graph. In particular a unique critical placement probability in $(0,1)$ exists at each positive $s$.

### Proof of the bias bound

Let $m$ count marked core vertices and $h$ marked tips. Set $t=1/(1+ds)$. The function
$$
V=q^m t^h
$$
is a submartingale. To verify this, sum the drift over discordant edges, dividing by the current $V$ and omitting the common positive factor from parent sampling and core degree. With the marked endpoint named first, the four contributions are
$$
\begin{array}{c|l}
 \text{core, core} & r(q-1)+(q^{-1}-1)=0\\
 \text{tip, tip} & d[r(t-1)+(t^{-1}-1)]=d^2\beta s^2/(1+ds)\\
 \text{core, tip} & r(t-1)+d(q^{-1}-1)=d\beta s^2/(1+ds)\\
 \text{tip, core} & dr(q-1)+(t^{-1}-1)=0 .
\end{array}
$$
This part has no external assumptions. By absorption and boundedness, starting at a marked tip,
$$
t\le1-F_t(1-q^{2n}t^2),\qquad
F_t\le\frac{1-t}{1-q^{2n}t^2}
\le\frac{1-t}{1-q^N}
=\phi\left(1+\frac{\beta}{1+ds}\right).
$$
Here $t\le q$. The middle upper bound also gives a sharper numerical variant by retaining the exact denominator.

The cited bound on the uniform gap, upon writing $J_N=D_N/(1-q^N)$, is precisely
$$
\phi-F_u>\phi\frac{3D_N}{P(1+4s)(3+4s)} .
$$
Let $\eta=\delta/(1-u)$. Then $F_p=(1-\eta)F_u+\eta F_t$. Substitution gives $F_p-\phi<0$ whenever $(1-\eta)C_n(s)\ge\eta\beta P$, including equality. This is the stated threshold. Since $(1+s)C_n(s)\le1$ by elementary expansion, $(1+s)\delta\le n/[(n-1)P]$; in particular the third test fitness is strictly larger than the middle one.

At neutrality the sum of inverse degrees of marked vertices is a martingale, by cancellation on each discordant edge. The two tip degrees $n+1$ are smaller than the core degree $2n$, giving the first strict sign. For the last sign put $e=\delta(n-1)/(2n)$ and now take $q=e/6$. The ratio of decrease to increase across any cut is at most $2q$, so $(2q)^k$, with $k$ the total count, is a supermartingale. Hence extinction from a pair costs at most $4q^2$. Immediate loss at a singleton is at most $q$ times its incoming replacement weight. The two weights $1-1/(2n)+1/(n+1)$ and $1/2+1/(n+1)$ average to $1-e$ at placement $p$. Total extinction is therefore at most $q(1-e)+4q^2=q-2q^2<(q-q^N)/(1-q^N)$. This proves the sign. Continuity follows from the finite absorbing system.

For the fixed comparator, $C_n(1/4)=3(1+d/4)D_N/8$ increases with $n$: $(r^N-1)/(Ns)$ is the increasing average of $1,r,\ldots,r^{N-1}$. Its value at $n=7$ exceeds $9/20$. Since $1-u-\beta=u>9/(20P)$, we have $C_n(1/4)(1-u-9/(20P))>(9/20)\beta$ whenever $n\ge7$. The five smaller cases are exact rational inequalities checked by **verify_finite_bias.py**. For the moving comparator, $s\to0$, $Ns\to\infty$ give $D_N\to1$ and $C_n\to1$, while $P/n^2\to1$ and $\beta,1-u\to1$.

### Relation to the moving-peak calculation

As a one-sided consequence only, let $\kappa=10/3$, $y_0=\log N+\log\log N-\log\kappa$ and $s=y_0/N$. Then
$$
n^2 b_n(s)=1-\frac{\kappa}{N}(y_0+1)-\frac{23}{n}+o(1/n).
$$
Indeed $N\log(1+y_0/N)=y_0+o(1)$ gives $D_N=1-\kappa/N+o(1/N)$. Also $3(1+ds)/[(1+4s)(3+4s)]=1-\kappa s+O(s^2+s/n)$, and $n^2(1-u)/(\beta P)=(1+1/n+O(n^{-2}))(1-24/n+O(n^{-2}))$. The extra $C_n$ in the denominator changes this by relative $O(n^{-2})$. The constant $-23$ is for this **sufficient bias bound**, not the conjectured or derived peak height of the actual threshold.

Later [PR 479](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/479) and [PR 490](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/490) report longer uniform finite replays. The above comparison uses only the displayed #433 uniform bound, not these replays or their sharpened denominator.

### Independent local check

Run **python3 -I check_small_ell.py** for a separate, unconditional check of the middle comparator at $r=5/4$ and $n=2,3,4,5,6$. It builds the adjacency list explicitly and constructs the transition rows by counting opposite-status directed edges of an orbit representative. Permutations within each half and the simultaneous half swap preserve all rates, so these rows give the exact lumped process. The script checks the submartingale drift on every transient orbit, solves the integer system by fraction-free elimination and exact rational back-substitution, verifies the original rows, and checks both bounds directly. The true threshold biases multiplied by $10^6$ and rounded down are respectively 7807, 9833, 9662, 8745 and 7647; the corresponding sufficient biases round down to 2386, 2055, 1914, 1791 and 1666. This is not a replay of the external all-order lower bound.


Save the two standalone scripts below as `verify_finite_bias.py` and `check_small_ell.py`, respectively.

```python
"""Small exact checks for FINITE_BIAS.md; no external imports or data."""
from fractions import Fraction as Q

def check(test):
    if not test:
        raise ArithmeticError("finite comparison failed")

for n in range(2,8):
    N = 2*n+2
    P = (n+12)**2-1
    u, d = Q(1,n+1), Q(2*n,n+1)
    beta = d-1
    s = Q(1,4)
    q = 1/(1+s)
    D = 1-N*s/((1+s)**N-1)
    J = sum((i+1)*q**i for i in range(N-1))/sum(q**i for i in range(N))**2
    check(J*(1-q**N)==D)
    C = 3*(1+d*s)*D/((1+4*s)*(3+4*s))
    threshold = (1-u)*C/(beta*P+C)
    check(P*threshold>Q(9,20))
    if n==7:check(C>Q(9,20))
    print("n =",n,"; P times certified bias =",P*threshold)
print("Local rational checks passed; the uniform-gap bound is a separate premise.")

```

```python
"""Independent finite middle-comparator checks, n=2..6.

Only the graph adjacency is used to assemble the chain. No witness table,
external PR, external data, or code from the asymptotic witness is used.
"""
from fractions import Fraction as Q
from itertools import product


def check(ok):
    if not ok:
        raise ArithmeticError("independent graph check failed")


def solve(A):
    """Fraction-free elimination on an integer augmented matrix."""
    M=len(A)
    previous=1
    for j in range(M):
        row=A[j]
        pivot=row[j]
        check(pivot>0)
        for i in range(j+1,M):
            target=A[i]
            factor=target[j]
            for k in range(j+1,M+1):
                target[k],rem=divmod(pivot*target[k]-factor*row[k],previous)
                check(rem==0)
            target[j]=0
        previous=pivot
    ans=[Q(0)]*M
    for i in range(M-1,-1,-1):
        ans[i]=(A[i][-1]-sum((A[i][j]*ans[j] for j in range(i+1,M)),Q(0)))/A[i][i]
    return ans


def compare(n,r=Q(5,4)):
    N=2*n+2
    P=(n+12)**2-1
    u=Q(1,n+1)
    d=Q(2*n,n+1)
    s=r-1
    q=1/r
    t=1/(1+d*s)
    z=1/(1+s/d)
    phi=(1-q)/(1-q**N)
    # Construct the undirected graph vertex by vertex.
    left=range(n)
    right=range(n,2*n)
    a,b=2*n,2*n+1
    adj=[set(range(2*n))-{i} for i in range(2*n)]
    adj.extend([set(left)|{b},set(right)|{a}])
    for v in left:adj[v].add(a)
    for v in right:adj[v].add(b)
    def orbit(i,j,A,B):
        return min((i,j,A,B),(j,i,B,A))
    def classify(X):
        return orbit(len(X.intersection(left)),len(X.intersection(right)),int(a in X),int(b in X))
    def V(state):
        i,j,A,B=state
        return q**(i+j)*t**(A+B)
    def W(state):
        i,j,A,B=state
        return z**(i+j)*q**(A+B)
    empty=orbit(0,0,0,0)
    full=orbit(n,n,1,1)
    states=sorted(set(orbit(*c) for c in product(range(n+1),range(n+1),range(2),range(2)))-{empty,full})
    index={c:i for i,c in enumerate(states)}
    rows=[]
    for state in states:
        i,j,A,B=state
        X=set(range(i))|set(range(n,n+j))
        if A:X.add(a)
        if B:X.add(b)
        check(classify(X)==state)
        row=[0]*(len(states)+1)
        drift=Q(0)
        reverse=Q(0)
        for p in range(N):
            for target in adj[p]:
                if (p in X)==(target in X):continue
                Y=X ^ {target}
                nxt=classify(Y)
                rate=(r.numerator if p in X else r.denominator)*(2*n*(n+1)//len(adj[p]))
                row[index[state]]+=rate
                drift+=rate*(V(nxt)-V(state))
                reverse+=rate*(W(nxt)-W(state))
                if nxt==full:row[-1]+=rate
                elif nxt!=empty:row[index[nxt]]-=rate
        check(drift>=0>=reverse)
        rows.append(row)
    result=solve([row[:] for row in rows])
    check(all(0<x<1 for x in result))
    for row in rows:check(sum(a*x for a,x in zip(row,result))==row[-1])
    Fc=result[index[orbit(1,0,0,0)]]
    Ft=result[index[orbit(0,0,1,0)]]
    Fu=(1-u)*Fc+u*Ft
    D=1-N*s/(r**N-1)
    C=3*(1+d*s)*D/((1+4*s)*(3+4*s))
    bound=(1-u)*C/((d-1)*P+C)
    check(Fc<Fu<phi<Ft)
    check(Fc<=(1-q)/(1-V(full))<phi<(1-q)/(1-W(full))<=Ft)
    check(Ft<=(1-t)/(1-q**(2*n)*t**2))
    check(phi-Fu>phi*3*D/(P*(1+4*s)*(3+4*s)))
    actual=(phi-Fu)/(Ft-Fc)
    check(actual>bound>Q(9,20*P))
    print("n =",n,"; transient orbits =",len(states),
          "; floor(1e6 * true crossing bias) =",int(actual*10**6),
          "; floor(1e6 * sufficient bias) =",int(bound*10**6))


if __name__=="__main__":
    for n in range(2,7):compare(n)
    print("Exact middle comparator checked at r=5/4 only, n=2..6.")

```
