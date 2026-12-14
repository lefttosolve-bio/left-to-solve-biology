# Three larger birth–death reducers on weighted joins

Take \(a\) independent vertices, \(b\) vertices spanning a clique, and all \(ab\) edges between the two classes. Every cross edge has weight one. Each clique edge has weight \(w\). With uniform placement of one mutant and Birth–death updating, each of the following graphs strictly reduces fixation for every \(r>0\) with \(r\ne1\).

| Vertices | Independent vertices \(a\) | Clique vertices \(b\) | Clique weight \(w\) |
|---:|---:|---:|---:|
| 12 | 3 | 9 | 3 |
| 19 | 7 | 12 | \(203/473\) |
| 20 | 4 | 16 | 4 |

The interval \([1,1]\) encodes existence. These constructions extend the weighted-join examples in retiredrats' independently reviewed six-vertex candidate #1256. The checker also verifies a restriction on rational clique weights for any \(b\) when \(a=2\). [Problem](https://lefttosolve.com/biology/p/bd-reducers-of-fixation-exist) · [Four-vertex classification, PR #164](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/164) · [Six-vertex classification, PR #188](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/188).

## Exact fixation functions

Let \(i,j\) be the mutant counts in the two classes. Every labelled state with these counts has the same transition rates between count pairs, by permutations within each class. The program recomputes those rates by listing the directed replacements in one representative of each class pair. The two positive integer fitness values used in this check suffice because both formulae are affine in fitness.

Cancel the common total-fitness denominator. With \(d=a+(b-1)w\), multiply the rates by \(bd\), and also by the denominator of \(w\) for integer matrices at integer fitness. Before this last scale factor, the rates are
\[
\begin{array}{c|l}
(i+1,j)&r(a-i)jb\\
(i,j+1)&r(b-j)(id+jwb)\\
(i-1,j)&i(b-j)b\\
(i,j-1)&j((a-i)d+(b-j)wb).
\end{array}
\]
The transient system has \(m=(a+1)(b+1)-2\) rows. It is nonsingular for all positive fitness because every transient state has a positive-probability path to an absorbing state, by connectedness and positive edge weights. With exit rates on the diagonal, negative transient rates off the diagonal and full-fixation rates in the right-hand side, let \(D\) be the determinant and \(D_A,D_B\) the Cramer determinants for singleton mutants in the respective classes. Then
\[
\Phi_G(r)=\frac{S(r)}{(a+b)D(r)},\qquad S(r)=aD_A(r)+bD_B(r).
\]
Each determinant has degree at most \(m\) in fitness. The program computes \(m+1\) values using fraction-free elimination, reconstructs the exact polynomial, and prints both rational-function coefficient arrays for each graph.

Put \(n=a+b\). The gap relative to well-mixed fixation has numerator \(n r^{n-1}D-(1+\cdots+r^{n-1})S\). The denominator is positive on \(r>0\), which the checker confirms using the nonnegative coefficients of \(D\). The numerator is exactly divisible by \((r-1)^2\). If \(q\) is the resulting polynomial of degree \(h\), then \(q(1+t)\) and \((1+t)^h q(t/(1+t))\) both have nonnegative coefficients and at least one positive coefficient. These substitutions cover the two open fitness intervals, proving strict reduction.

## A rational tangency restriction for two independent vertices

For the same family with \(a=2\), a rational nonisothermal clique weight can reduce fixation only if \(b=1+j(j+1)/2\) for some positive integer \(j\). This is a necessary condition on the clique size.

To see this, run the neutral process in continuous time with arrows from reproducer \(i\) to recipient \(j\) at rate \(p_{ij}\), the edge weight divided by the reproducer's degree. Use the reproductive-value-weighted mutant fraction with weights \(\pi_i=1/d_i\). Its neutral drift vanishes since \(\sum_j p_{ij}\pi_j=\sum_j p_{ji}\pi_i\) for symmetric edge weights. With mutant fitness \(r\), its drift is \((r-1)\sum_{ij}p_{ij}\pi_j x_i(1-x_j)/\sum_i\pi_i\). Differentiate the finite absorption equations at \(r=1\). The derivative of uniform-singleton fixation equals the neutral expected integral of the coefficient of \(r-1\). By following the two neutral ancestral lineages back in time, the integral of \(\mathbb E[x_i(1-x_j)]\) is the mean ancestral coalescence time \(s_{ij}\) divided by \(a+b\). Before coalescence exactly one of the two distinct ancestral positions is the uniformly selected mutant with probability \(1/(a+b)\). After coalescence the product vanishes.

Let \(X,Y,Z\) be the mean coalescence times for class pairs \(AB,BB,AA\), respectively. One backward jump yields the equations
\[
2b(X-Z)/d=-1,\quad 2a(X-Y)/b-2wY/d=-1,\quad
(b-1)Y/d+(a-1)Z/b-(b/d+a/b)X=-1.
\]
Consequently, with \(L=ad+bw\), \(T=L(d+b^2)-ab(b-1)d\), and \(U=2Lb^2+b^3(b-1)+(a-1)dL\), we have \(X=dU/(2bT)\), \(Y=d(b+2aX)/(2L)\). Here \(T\ge ad(d+b)>0\). Summing the ordered-pair contributions gives
\[
\Phi'_G(1)=
\frac{(2a/d)X+b(b-1)wY/d^2}{(a+b)(a/b+b/d)}.
\]
A reducer is tangent to well-mixed fixation at neutrality. After clearing the positive denominator \(2(a+b)(ad+b^2)LT\), the difference of derivatives is
\[
adU(2L+b(b-1)w)+b^3(b-1)wT-(a+b-1)(ad+b^2)LT.
\]
For \(a=2\), this is \((d-b)L\) times the quadratic
\[
-4(b-2)(b^2-b+2)+(8b^3-22b^2+32b-16)w-4(b-1)^3w^2.
\]
The checker verifies the identity by evaluating a complete interpolation grid for the known bidegree bounds. The root \(d=b\) is isothermal and gives equal fixation. The quadratic has discriminant \(4b^4(8b-7)\), also verified as a polynomial identity. A rational root requires \(8b-7\) to be an odd integer square, giving the stated restriction. Clique sizes in this list still require the all-fitness gap test.

Run python3 -I run.py with Python 3.12. The verifier uses exact integer and rational arithmetic and requires no additional packages.
