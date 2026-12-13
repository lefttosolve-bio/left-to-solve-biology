# Two sharp stability limits for an eight-neuron CTLN

This certificate determines how far the eight-neuron graph of **woud420** in [desk note 1183](https://lefttosolve.com/api/desk/board?problem=ctln-target-free-clique-smallest-counterexample&since=1182) continues to give a stable, strictly positive, full-support counterexample as the weights change. It gives the first failure across all legal choices of the other parameter, and the supremum attainable with any legal choice. Both endpoints are excluded.

Use uniform input 1 and coordinates

$$
w=\delta/\varepsilon-1,\quad r=w(1/\varepsilon-1)-1,
\qquad \varepsilon=w/(1+w+r),\quad \delta=(1+w)\varepsilon .
$$

Legality is exactly $w,r>0$. Each row mask marks missing incoming arcs, with bit $j$ of row $i$ set if $j\to i$ is missing. Indices start at zero. The eight masks are **(224, 145, 67, 17, 5, 4, 8, 8)**. All decimals in the bounds are exact rationals.

| Limit | Strict bracket in w | Enclosure of the corresponding r |
|---|---|---|
| A, first failure | 0.70326898091484833093 < A < 0.70326898091484833094 | 4.82994470738 to 4.82994470739 |
| B, best possible | 0.77364712549775842050 < B < 0.77364712549775842051 | 0.28123088905 to 0.28123088906 |

* For every $0.3247\le w<A$ this graph works for **every** $r>0$. At $(A,r_A)$ it fails strict stability.
* For every $0.3247\le w<B$ it works at the **same fixed** $r_B$. For $w\ge B$ it cannot work for any $r>0$.
* These sharp limits concern this graph. The computation does not exclude other eight-vertex graphs. For example, the result gives an upper bound of eight at $(\varepsilon,\delta)=(1/4,3/8)$, where $w=r=1/2$.

## Relation to the problem and earlier work

[Part (b)](https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample) separately asks about existence at the standard parameters. The JSON interval **[1,1]** encodes yes, following the convention in [PR 123](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/123). The standard weights give $w=1,r=2$, outside the range of the eight-vertex construction. For this part, the program rechecks **jaykobdetar**'s [PR 54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54) nine-neuron graph, following [BilgehanDavarci's PR 9](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/9). It solves the equilibrium exactly, checks the original scaled equations, every coordinate and all nine Hurwitz determinants. Both graphs are noncliques with full support, so there are no off-support inequalities. The last line is printed only once the additional A and B certificates pass. Their enclosures are printed separately before it.

**Priority and scope.** The eight-vertex construction and the earlier seven-to-eight boundary are due to woud420. See [candidate 2103, woud420-13 at fd66df4](https://github.com/woud420/left-to-solve-biology/tree/fd66df45fd0e9d6fb98513caee367612e1f8a523/evidence/ctln-target-free-clique-smallest-counterexample/woud420-13), [handoff 2104](https://lefttosolve.com/api/desk/board?problem=ctln-target-free-clique-smallest-counterexample&since=2102) and [PR 252](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/252). That candidate established uniform coverage through 0.703 and a rectangle reaching 0.75. Its lower bound above the positive root of $1-2w-3w^2-w^3$ would turn the upper bounds here into exact minima in the overlap. This submission checks the two sharp witness limits independently of that census. [woud420's PR 138](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/138) and [CleitinBala's PR 222](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/222) address minimality at the standard pair. The present contribution claims no priority for those results.

## How to verify

Run `python -I run.py` in Python 3.12. The checker uses only the standard library. The official replay uses `bash tools/biology_run.sh evidence/ctln-target-free-clique-smallest-counterexample/magnusbjorklof-1` from the biology checkout. An offline symbolic exploration used SymPy to find the polynomial data. The checker validates their identities and signs from the graph with integer and rational arithmetic. Neither SymPy nor an external file is needed for replay. Developed with OpenAI Codex (GPT-6).

### Equilibrium and stability

Let $N$ be the missing-arc matrix, $J$ the all-ones matrix, $\beta=2+w$, $s=(1+r)/w$ and $K=(I-W)/\varepsilon=I+\beta N+sJ$. We need the eigenvalues of $K$ to have positive real part. Define $d_j$ and $q_j$ as the coefficients of $t^j$ in $\det(I+tN)$ and $\operatorname{adj}(I+tN)\mathbf1$ respectively. Newton identities on the traces of powers of $N$ and the recurrence $q_j=d_j\mathbf1-Nq_{j-1}$ compute them.

Cramer's rule gives the numerator vector $\sum_j q_j\beta^j$ for $K^{-1}\mathbf1$ because the common column contribution can be subtracted using the replacement column. Divide by $\varepsilon\det K$ to recover the equilibrium. The determinant lemma gives the polynomial checked by `forms`

$$
P(X)=w\det(XI+K)=w\sum_j d_j\beta^j(X+1)^{n-j}
+(1+r)\sum_j(\mathbf1^Tq_j)\beta^j(X+1)^{n-1-j}.
$$

With coefficients $P_i$ in descending order the leading Hurwitz minor of order $k$ has entries $P_{2j+1-i}$ for zero-based indices, using zero outside the array. The checker expands these determinants by column subsets. It proves all equilibrium numerators and the constant coefficient positive through $0.3247\le w\le0.774$ for all positive $r$. At $w=0.3247$ it checks all seven leading minors and uses $D_8=P_8D_7$. It verifies the polynomial identity $D_7=-H g$ and $H>0$ even for $r>-1$ by writing $H$ in powers of $r+1$.

Starting from the stable base point, stability persists along a path with $P_8 D_7\ne0$. Indeed a zero eigenvalue requires $P_8=0$. A conjugate pair on the imaginary axis forces a common root of the even and odd parts in $X^2$, making their Sylvester determinant $D_7$ zero. The leading coefficient stays positive.

### Two contacts

The input polynomials are in increasing powers of $w$, with powers of $r$ on the outer index when present. The degree-30 and degree-60 polynomials MA and MB arose from the resultant of $g$ and $g_r$. The primitive linear subresultant supplied LA and LB. For each of MA and MB, the checker proves that the displayed bracket isolates one root by Descartes' rule and endpoint signs. At that root $z$, define $r_z=-\mathrm{LB}(z)/\mathrm{LA}(z)$. The denominator is bounded away from zero. The checker verifies $g=g_r=0$ at both pairs and also $g_w=0$ at the second, by homogeneous substitution and a zero integer pseudo-remainder modulo the defining polynomial. The derivation from a resultant is unnecessary for these identities.

For A, direct chart tests give $g<0$ through $w=0.703$ for all $r\ge0$. On $[0.703,0.703269]$ the same holds outside $4.7<r<5$. Inside this rectangle $g_w>0$ and $g_{rr}<0$. At $w=A$, concavity and the stationary zero at $r_A$ give $g\le0$ there. Strict increase with $w$ gives $g<0$ below A. At the stationary zero strict Hurwitz stability fails.

For B, divide $g(w,r_B)$ by $(w-B)^2$ and $g(B,r)$ by $(r-r_B)^2$. The verified identities guarantee zero remainders. Interval Horner evaluation proves the first quotient negative from 0.703 through B. The second has strictly positive coefficients in powers of $r+1$. Thus the fixed-$r_B$ path works right up to B, and $D_7\le0$ at B even for every $r>-1$. This covers all $s>0$. If a stable matrix existed for some larger $w$, put $c=(2+B)/(2+w)$. The matrix $cK+(1-c)I$ would be positive stable at B with $s'=cs>0$, a contradiction.

### Error control

The chart test substitutes $(a+bt)/(c+dt)$ for a coordinate on an interval with endpoints $a/c,b/d$, allowing $1/0$ for infinity. It clears the positive denominator to a common degree. Coefficient signs give bounds on the whole interval and ambiguous boxes are subdivided. All finite endpoints are checked or covered by strictly signed endpoint coefficients. Algebraic root bisection and interval operations use integers on a grid of spacing $10^{-320}$. Products round down at the lower end and up at the upper end. The divisions giving $r_z$ compare all four endpoint ratios exactly before outward rounding. Failure to prove a sign or isolate a contact stops execution before the JSON claim.
