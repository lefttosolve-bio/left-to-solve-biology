# A 30-vertex birth–death reducer on a square-sized clique join

Take five independent vertices and a clique of 25 vertices. Give the cross edges weight one and the edges within the clique weight five. With one uniformly placed mutant this graph strictly reduces fixation for every positive fitness other than neutrality. The interval [1,1] encodes existence. This extends the examples in candidates #1256 and #1318. [Problem](https://lefttosolve.com/biology/p/bd-reducers-of-fixation-exist) · [Six-vertex result, PR #188](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/188).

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
The transient system has \(m=(a+1)(b+1)-2=154\) rows for this graph. It is nonsingular for all positive fitness because every transient state has a positive-probability path to an absorbing state, by connectedness and positive edge weights. With exit rates on the diagonal, negative transient rates off the diagonal and full-fixation rates in the right-hand side, let \(D\) be the determinant and \(D_A,D_B\) the Cramer determinants for singleton mutants in the respective classes. Then
\[
\Phi_G(r)=\frac{S(r)}{(a+b)D(r)},\qquad S(r)=aD_A(r)+bD_B(r).
\]
Each determinant has degree at most \(m\) in fitness. For each of the \(m+1\) integer fitness values, the checker performs one fraction-free elimination on the augmented matrix. The signed terminal pivot gives \(D\) and integer back substitution with the right-hand side scaled by \(D\) gives all determinant-scaled fixation probabilities. In particular, the two singleton entries are exactly the two Cramer numerators. The checker reconstructs the polynomial pair and prints their coefficient arrays.

Put \(n=a+b\). The gap relative to well-mixed fixation has numerator \(n r^{n-1}D-(1+\cdots+r^{n-1})S\). The denominator is positive on \(r>0\), which the checker confirms using the nonnegative coefficients of \(D\). The numerator is exactly divisible by \((r-1)^2\). If \(q\) is the resulting polynomial of degree \(h\), then \(q(1+t)\) and \((1+t)^h q(t/(1+t))\) both have nonnegative coefficients and at least one positive coefficient. These substitutions cover the two open fitness intervals, proving strict reduction.

## Neutral tangency throughout the square-sized family

More generally take \(a=k\), \(b=k^2\), and \(w=k\) for an integer \(k\ge2\). This whole family is tangent to the well-mixed fixation probability at \(r=1\).

Use the pair-coalescence equations in the proof of candidate #1318. Write \(d=a+(b-1)w\), \(L=ad+bw\), \(T=L(d+b^2)-ab(b-1)d\), and \(U=2Lb^2+b^3(b-1)+(a-1)dL\). Substitution gives
\[
d=k^3,\quad L=k^3(k+1),\quad T=2k^6(k+1),\quad U=2k^6(k+1)(2k-1).
\]
Thus the mean neutral coalescence times from an \(AB\) and a \(BB\) pair are \(X=k(2k-1)/2\) and \(Y=k^3/(k+1)\). The derivative for a uniformly placed mutant becomes
\[
\Phi'_G(1)=\frac{(2a/d)X+b(b-1)wY/d^2}{(a+b)(a/b+b/d)}
=\frac{k+1-1/k}{2(k+1)}
=\frac{k(k+1)-1}{2k(k+1)}.
\]
This equals the well-mixed derivative on \(k(k+1)\) vertices. The checked examples \(k=2,3,4,5\) use independent gap certificates for all positive fitnesses.

Run python3 -I run.py with Python 3.12 to reproduce the exact 30-vertex fixation certificate. The checker uses only the standard library.
