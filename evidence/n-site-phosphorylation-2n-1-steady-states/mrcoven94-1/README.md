# 19,999,999 nondegenerate positive steady states in one class

For n = 10,000,000 the following 60,000,000 positive dyadic rates and three
positive dyadic totals attain the Wang–Sontag upper bound. The claim concerns
this finite instance. Run `python3 -I run.py` with Python 3.12. Assertions are
required. No inputs, external packages, floating point bounds or random
choices are used.

The key choice is to place the successive monomial transitions of two
polynomials halfway between each other on a logarithmic scale. This gives
two brackets per transition of the first polynomial. A small difference
between the enzyme totals supplies the final bracket. After division by the
dominant monomials, three interval calculations suffice for all brackets.
The program checks the hypotheses for every coefficient and every bracket.

## Parameters

Indices start at zero. Use the following integer exponents and coefficients.
A subscript outside a coefficient's stated range gives zero.

```text
q = 2^16                  w = 2^(-8)
g(i) = 4(n-1)i - 2i(i-1)
G_i = q^g(i)                                   0 <= i < n
T_i = q^(g(i)-2i-1)                            0 <= i < n-1
P_i = q^g(min(i,n-1))                          0 <= i <= n
A_i = G_i - T_(i-1)       Bhat_i = G_i - T_i   0 <= i < n

M = q^(4n-1)              eps = q^(-2n)         r = 1-eps
E_tot = r M               F_tot = M            S_tot = (1+r) M
```

For step i from 0 through n-1 the binding, unbinding and catalytic rates
of the kinase and phosphatase reactions respectively are

```text
(a_i,b_i,c_i) = (2 A_i Bhat_i / P_i,     Bhat_i, Bhat_i)
(d_i,e_i,f_i) = (2 A_i Bhat_i / P_(i+1), A_i,    A_i).
```

Here P_0 = 1. Both subtractions are positive since each nonzero subtrahend
has strictly smaller exponent. The denominators are powers of two.
`coefficients` represents a difference by its two exponents, with None
for zero. It checks positivity and the coefficient identity below, including
degrees 0 and n, by exact cancellation of equal powers. This avoids expanding
integers whose bit lengths would be quadratic in n.

## From the mass-action equations to a polynomial

Write X_i = ES_i and Y_i = FS_(i+1). The three conserved amounts C_E, C_F,
C_S are E plus all X, F plus all Y, and all free substrates plus all X and Y.
The complex equations and net catalytic currents are

```text
dot X_i = a_i E S_i     - (b_i+c_i) X_i
dot Y_i = d_i F S_(i+1) - (e_i+f_i) Y_i
I_i = c_i X_i - f_i Y_i.
```

At level k let L_k = S_k + X_k + Y_(k-1), omitting absent species.
Binding and unbinding preserve the level, so dot L_k = I_(k-1) - I_k,
with exterior currents zero. Summing over k > i gives I_i. Thus zero
complex derivatives and zero currents are necessary and sufficient for
all 3n+3 ODEs to vanish, including the enzyme equations by conservation.

Put s = S_0 and u = E/F. The equations give X_i = alpha_i E S_i and
Y_i = beta_i F S_(i+1), with alpha_i = a_i/(b_i+c_i) and
beta_i = d_i/(e_i+f_i). The substrate ratio is
u c_i alpha_i/(f_i beta_i) = u P_(i+1)/P_i. Induction gives

```text
S_k = s P_k u^k           X_i = E s A_i u^i          Y_i = F s Bhat_i u^(i+1).
```

Use the coefficient names also for their polynomials in u and put
B = u Bhat, so B has degree n. The conservation equations become

```text
C_E = u F (1+s A) = r M
C_F = F (1+s B)   = M
C_S = s P + C_E + C_F - (1+u) F = (1+r) M.
```

In particular A = G-uT and Bhat = G-T. Hence, with v = 1-u and z = r-u,

```text
D = A - B = (1-u) G
H = A - r Bhat = eps G + z T.
```

For 0 < u < r both are strictly positive. Subtracting r times the second
enzyme equation from the first gives u s H = z. Substitution gives

```text
s = z/(u H)               F = M H/D                 E = u F.
```

Conversely these expressions satisfy both enzyme equations. Any positive
solution must be in this range. Indeed C_E-u C_F = u F s D has the sign
of 1-u, which excludes r <= u <= 1. For u > 1 the following coefficient
check excludes a negative H. For i < n-1, T_i > 0 and, for i >= 1,
T_(i-1)/T_i = q^(-4(n-i)+2) <= q^(-6) < r. At degree n-1,
T_(n-2)/G_(n-1) = q^(-2n-1) < eps. Thus all coefficients of H are
positive, contradicting u s H = z for u > 1. Alternatively the global
Wang–Sontag bound alone suffices for the upper endpoint.

The remaining equation, divided by the positive free enzyme sum, is

```text
R = s P / ((1+u) F) - 1 = U/V
V = M u (1+u) H^2
U = z v P G - V.
```

There is a unique positive state per root in the indicated range, and its
free enzyme ratio recovers u.

## Signed determinant identity

Order the coordinates as y = (X, Y, S_1,...,S_n) and x = (E,F,s).
The last three columns of the conservation matrix are the identity.
Its kernel is exactly the stoichiometric subspace. In fact all reaction
vectors lie in the kernel, and the two families of binding vectors
together with n free-substrate differences S_(i+1) minus S_i are
independent. Each difference is the sum of a kinase binding and catalysis
vector. This proves rank 3n and makes y coordinates on a fixed class.

Let h be the first 3n ODE components and C = (C_E,C_F,C_S).
Substituting dx = -C_y dy gives J_res = h_y - h_x C_y. Equivalently
det J_res is the determinant of the augmented Jacobian of (h,C) in
(y,x), by the identity lower-right block. Replace h by
f = (dot X, dot Y, I). This row transformation has determinant one.
Its last n rows sum the level derivatives over k > i, an upper triangular
sum of the free-substrate rows with unit diagonal, plus complex rows.

Eliminate the complex block of f_y with x held fixed. Its diagonal entries
are -(b_i+c_i), -(e_i+f_i). The remaining currents become
c_i alpha_i E S_i - f_i beta_i F S_(i+1), lower bidiagonal in S_1,...,S_n.
Their diagonal entries are -f_i beta_i F. Consequently

```text
K = det f_y = product_i [ -(b_i+c_i) f_i d_i F ].
```

This is nonzero. The Schur complement now gives det J_res = K det dC/dx
on f = 0, since differentiation there gives dy/dx = -inverse(f_y) f_x.
The change (s,F,u) to (E,F,s) has determinant -F. At fixed u the first
two conservation rows in columns (s,F) have determinant

```text
det [[u F A, u(1+s A)], [F B, 1+s B]] = u F D.
```

A second Schur complement leaves the derivative of C_S along the curve
with both enzyme totals held fixed. On it C_S - S_tot = (E+F) R. Thus

```text
det J_res = -K u D [(E+F) R' + (E+F)' R]
          = -K u D (E+F) R'                         at a root.
```

All factors except R' are known nonzero there. The raw full ODE Jacobian
is singular because of the three conservation laws.

## Brackets and proof of every tail bound

For i = 0,...,n-2, in increasing order, take k = -1 then +1 and set

```text
c = -4(n-1-i) + k          x = q^c             u = x y
1/2 <= y <= 2              j = i + (k+1)/2.
```

These are 2n-2 closed dyadic brackets. Their successive center ratios
exceed four. The largest upper endpoint is 2/q^3. The final bracket has
x = 1, u = 1-w y with the same y range, hence endpoints 1-2w and 1-w/2.
The verifier checks strict separation and the upper limit r using
eps <= q^(-4). All lower endpoints are strictly positive.

For a polynomial with coefficients q^a(l), write its l-th term as Z_l.
The ratio Z_l/Z_(l-1) is q^delta(l) u. The complete list of increments is

```text
delta(l) = 4(n-l)          for P and its prefix G
delta(l) = 4(n-l)-2        for T.
```

`coefficients` verifies the increments for every adjacent pair and their
decrease by four, including the final zero increment of P. For each
ordinary bracket keep just Gstar = G_j u^j, also the j-th term of P,
and Tstar = T_i u^i. For the final bracket keep j = n-1 for G and i = n-2
for T, using c = 0. Handle P's extra term exactly in this case.

Let b be any retained index. When a left neighbor exists, `tails` checks
delta(b)+c >= 1. When a right neighbor exists it checks
delta(b+1)+c <= -1. These checks cover the whole bracket since
1/2 <= u/q^c <= 2, also on the final bracket. At distance h >= 1,
the ratio to the next term inward on either side is at most
(2/q) q^(-4(h-1)), by the verified increment differences. This proves by
multiplication that every term at distance h is bounded by rho^h times the
retained term, rho = 2/q. A missing side contributes zero. No assumption
about a truncated polynomial is needed.

Write d for u times ordinary differentiation. For a normalized sum Z/Z_b,
d multiplies each relative term by its signed distance from b. The total
omitted normalized mass and the absolute derivative are respectively at
most

```text
2 sum_(h>=1) rho^h   = 2 rho/(1-rho)      < 8/q
2 sum_(h>=1) h rho^h = 2 rho/(1-rho)^2    < 8/q.
```

These rational inequalities are checked directly. Centering before
differentiating removes any dependence on the absolute index.

## Three interval calculations

In this section X = G/Gstar, Y = T/Tstar, W = P/Gstar are scalar
polynomial ratios. X,Y and, on ordinary brackets, W lie in [1,1+8/q]
with d derivatives in [-8/q,8/q]. On the final bracket W = X+u exactly.
Write L = 1+R. The verifier calculates enclosures at y = 1/2 and 2
and over the whole y interval for each of the following cases.

For ordinary brackets, use C = Tstar, theta = eps Gstar/Tstar and
J = H/C. With b = g(j)-g(i)+2i+1+(j-i)c, the exact exponent checks are

```text
Gstar/Tstar = q^b y^(j-i)
2b - (4n-1) - c = 0          2(j-i)-1 = k           b-2n <= -2.
```

Thus 0 < theta <= 2/q^2 and d theta = (j-i) theta. Substitution gives

```text
J = z Y + theta X
dJ = -u Y + z dY + (j-i) theta X + theta dX
L = y^k z v W X / ((1+u) J^2).
```

For the final bracket C = eps Gstar. The checked exponents give
h = Tstar/C = 1/(q u) and M eps^2 = 1/q = w^2. Hence

```text
J = H/C = X + z h Y
dJ = dX + h (z dY - (u+z) Y)
L = y (y-eps/w) W X / (u (1+u) J^2).
```

For either case let l = k on ordinary brackets and l = -1 on the last.
Logarithmic differentiation of the displayed products gives

```text
dL/L = l - u/z - u/v + dW/W + dX/X - u/(1+u) - 2 dJ/J
x R' = L (dL/L) / (u/x).
```

Here the last bracket uses y(y-eps/w) = v z / w^2. The verifier checks
the signs below in increasing u order. The last bracket reverses y.

| Bracket | R at left | R at right | x R' throughout |
| --- | --- | --- | --- |
| k = -1 | + | - | - |
| k = +1 | - | + | + |
| final | + | - | - |

The same calculation returns strictly positive enclosures for

```text
H/C = J                  s x C = z / ((u/x) J)
F Gstar/(M C) = J/(v X)  E Gstar/(x M C) = (u/x) J/(v X).
```

The scales are positive monomials. Explicit dyadic intervals for the
unscaled variables follow by bounding any scale a u^b between
a x^b 2^(-abs(b)) and a x^b 2^abs(b), including reciprocals.
All S_k, X_i, Y_i are then strictly positive by their product formulas.

`Box` uses exact rational endpoint sums and extrema of the four products.
For division by [a,b] with a > 0, multiply by the enclosure of [1/b,1/a]
obtained by rounding down and up respectively to multiples of 2^(-96).
All box endpoints are dyadic. A common box may include zero for u on
ordinary brackets, but u/x is always bounded below by 1/2. No divisor
interval contains zero. Interval reuse allows arbitrary dependence
between quantities. Each actual bracket satisfies all its template's
inequalities by the separate exponent checks.

## Exact isolation and count

On each closed bracket a local Sturm chain is (U, U'V-UV'). The second
polynomial equals V^2 R' and has no zero throughout. At any zero of U
it equals V U' with V positive, so it has the required derivative sign.
There are no intermediate chain conditions. The signs of the pair are
exactly those of (R, x R'). The program verifies one variation at the
left endpoint and zero at the right. Equivalently each bracket has
opposite endpoint signs and strict monotonicity. Each contains one simple
root in its interior.

There is also an independent degree check. U has degree 2n+1 with positive
leading coefficient from z v P G, while deg V <= 2n. U(0) = r > 0 and
U(1) = -2 M eps^2 (G(1)-T(1))^2 < 0. Thus one further root lies below
zero and another above one. Together these exhaust the degree. The
physical brackets therefore give exactly 2n-1 states, all nondegenerate.
The Wang–Sontag theorem independently bounds the number in any class.

## Cross-checks and cost

For n = 2, 3, 4, 5, 10 the program materializes the rational rates, derives
the substrate weights from flux balance, and evaluates every untruncated
sum and its derivative at both endpoints and the center of every bracket.
It checks the normalized boxes against these values, using the original
enzyme polynomials for the independent evaluation.

At the final center in every small network and the first two ordinary
centers for n <= 5, the program also assembles the ODEs and full Jacobian
reaction by reaction. These rational points satisfy both fixed enzyme
totals. For this determinant test only, the sample substrate total is
computed from the point, since a bracket center need not be a root for
the claimed totals. The code checks all ODEs, conservation, the singular
full determinant, and both the augmented and directly restricted
determinants by exact Gaussian elimination. It checks the signed identity
both on the curve and with the residual recentered at the sample total.
The interval proof for the specified fixed totals is independent of
these tests.

The large run streams the coefficients and brackets in O(n) arithmetic
operations with a constant number of live integers of O(log n) bits and
a fixed number of interval operations. This is an operation count, not
a constant-bit-cost assumption about arbitrary precision integers.

## Credits

The dyadic parametrization and cancellation idea build on
[#514 (Nyovelt-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/514),
[#255 (dr-jun-1)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/255),
and the related work in
[#495](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/495),
[#106](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/106),
[#101](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/101)
and [#94](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/94).
The staggered exponent schedule, shared centered bounds and verifier here
were developed for this instance.

[Wang–Sontag (2008)](https://pubmed.ncbi.nlm.nih.gov/18008071/) give
the upper bound. [Flockerzi–Holstein–Conradi (2014)](https://arxiv.org/abs/1312.4774)
give the earlier small examples. [Feliu et al. (2023)](https://arxiv.org/abs/2206.08908)
discuss the general parameter region and multistationarity question.
