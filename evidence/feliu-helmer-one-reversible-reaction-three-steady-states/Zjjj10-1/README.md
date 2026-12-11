# Feliu-Helmer network (30), n = 2: the bound three holds for every exponent pair with entries <= 3

Problem: https://lefttosolve.com/biology/p/feliu-helmer-one-reversible-reaction-three-steady-states

**Claim (`claim.json` is `["3","3"]`).** For **every** pair of nonnegative integer vectors
`a = (a1,a2)`, `b = (b1,b2)` with `a_i != b_i` and all four entries `<= 3`, and for **every**
choice of the six positive rate constants `(l1,l2,c1,c2,kappa1,kappa2)`, the network (30) has
**at most three** positive steady states. The maximum over this infinite family is **exactly
three** (an explicit instance with three is certified below). Hence the maximum over the family
is the conjectured value 3.

This contribution does **not** prove Conjecture 4.1 in general. It replaces the paper's
Gale-dual list by a machine-checked list that covers **all** 144 ordered pairs with entries
<= 3: 102 of them are already settled by the published Gale-dual bound of Feliu-Helmer
(Proposition 4.6), **41 more** are settled here by a Descartes certificate uniform in the rates,
and the last one, `a=(2,2)`, `b=(3,3)`, is settled by the S-variable concavity argument below.

## Reduction

Write `d_i = b_i - a_i`. A positive steady state `x > 0` satisfies
`d_i R = c_i x_i - kappa_i` with `R = l1 x^a - l2 x^b`, so

    x_i = (kappa_i + d_i R)/c_i ,   and R is a root in [0, inf) of

    F(R) = l1 A(R) - l2 B(R) - R C0 ,
    A(R) = prod_i (kappa_i + d_i R)^{a_i} prod_j c_j^{M-a_j},
    B(R) = prod_i (kappa_i + d_i R)^{b_i} prod_j c_j^{M-b_j},
    C0 = prod_j c_j^M ,   M = max(sum a, sum b).

(The root `R = 0` is allowed: it gives `x_i = kappa_i/c_i`, a positive steady state when
`F(0) = 0`.) Every positive steady state gives such a root, so a bound on the number of
roots in the good range bounds the number of steady states. `run.py` uses three bounds that
hold for **all** positive rates:

1. **Gale dual (published).** Feliu-Helmer, Proposition 4.6: more than three positive steady
   states is only possible when `max(a_-, b_+ + b_- - a_+) >= 2`; their Gale-dual bound is that
   maximum + 2. With nonnegative exponents this is `max(0, sum b - sum a) + 2`, so it certifies
   every pair with `sum b <= sum a + 1`.
2. **Descartes certificate in the variable `x1`.** The two linear relations give
   `x2 = (d2 c1 x1 + d1 kappa2 - d2 kappa1)/(d1 c2)` and `R = (c1 x1 - kappa1)/d1`; substituting
   into the monomial equation and multiplying by `(d1 c2)^m`, `m = max(a2,b2)`, makes it a
   univariate polynomial `G(x1)` whose positive roots contain the `x1` of every positive steady
   state. The coefficient of `x1^k` is a sum of integer multiples of products of `kappa_i`,
   `c_i`, `l_i`, `d_i` and of `B := d1 kappa2 - d2 kappa1`; its sign is fixed by the signs of the
   `d_i` when they agree and is arbitrary otherwise. `run.py` branches on `sign(B)` and keeps for
   each coefficient the **set** of possible signs; the worst-case number of sign changes over
   all choices is a Descartes bound valid for every rate vector. Rolle's theorem iterated
   (`#roots <= #roots(f^(k)) + k`) and the reversed polynomial (same positive roots) sharpen it;
   the minimum is taken. Everything is exact integer arithmetic.
3. **Descartes certificate in `R`**, with the boundary root handled: if `F(0) != 0` the solutions
   with `R >= 0` are the positive roots of `F`; if `F(0) = 0` there is one extra solution `R = 0`
   and the rest are the positive roots of `F/R`. The bound used is
   `max(#roots of F, 1 + #roots of F/R)` as certified by the same sign-set/Descartes method, so
   it is correct in both cases.

## The pair `a = (2,2)`, `b = (3,3)` (so `d = (1,1)`)

Here `F(R) = c1^3 c2^3 [ S^2 (c - l2 S) - R c1^3 c2^3 ]` with `S = (R+kappa1)(R+kappa2)` and
`c = l1 c1 c2`. This identity is checked in `run.py` by exact multivariate integer expansion.
On `R >= 0` the map `R -> S` is a bijection onto `(S0, inf)`, `S0 = kappa1 kappa2`, with inverse
`f(S) = (sqrt((k1+k2)^2 + 4(S-S0)) - (k1+k2))/2`, so the solutions with `R > 0` are the roots in
`(S0, inf)` of

    G(S) = S^2 (c - l2 S) - K f(S),   K = (c1 c2)^3.

Differentiating, with `Q = (k1+k2)^2 + 4(S-S0)`:

    G''(S) = 2c - 6 l2 S + 2K Q^{-3/2},      G'''(S) = -6 l2 - 12 K Q^{-5/2} < 0.

So `G''` is strictly decreasing on `(S0, inf)`, `G'` is strictly concave and has at most two
zeros, hence `G` has at most two critical points and at most three monotone pieces, i.e. at most
three roots in `(S0, inf)`. If moreover `G(S0) = 0` (which is exactly `c = l2 S0`, i.e. the
steady state `R = 0` exists) then `G(S) = l2 S^2 (S0 - S) - K f(S) < 0` for all `S > S0`, so it
has no other roots. In every case there are at most three positive steady states. (The inverse
relation `(f+kappa1)(f+kappa2) = S` follows from `4(f^2 + (k1+k2) f + S0 - S) = Q - (k1+k2)^2 -
4(S-S0) = 0`.)

## Three steady states are attained

For `a = (0,2)`, `b = (1,3)` and rates `(l1,l2,c1,c2,kappa1,kappa2) = (12,6,14,8,3,1)` the
reduced polynomial has **exactly three** roots in `[0, inf)` (exact Sturm count in `run.py`; its
`d = (1,1)` is positive, so every root `R >= 0` gives `x_i = (kappa_i + R)/c_i > 0`). This is
the instance certified in PR #62 (theopavlove-1); `run.py` re-verifies it from scratch with exact
rational arithmetic. Hence the maximum over the family is exactly 3.

## What `run.py` does and why its output is rigorous

It uses only the Python standard library, exact integer/rational arithmetic (no floating point
anywhere), and prints the claim as the last line of output (all progress goes to stderr). It
enumerates the 144 ordered pairs, computes the three bounds above for each with the sign-set
Descartes method, asserts that exactly one pair (`a=(2,2)`, `b=(3,3)`) needs the S-variable
argument, verifies that argument's algebraic identity by exact multivariate expansion, and
verifies the three-root instance by an exact Sturm count. Each bound is an upper bound for every
positive rate vector because the sign sets contain all possible coefficient signs, Descartes'
rule and Rolle's theorem are applied to polynomials whose coefficient signs are bounded (not
sampled), and the minimum of valid bounds is valid. Expected run time: under 0.1 s.

## What remains

With entries <= 4 the same three bounds leave 13 of the 400 ordered pairs undecided; those are
not claimed here.
