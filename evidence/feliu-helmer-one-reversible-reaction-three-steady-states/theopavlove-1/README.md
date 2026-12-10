# feliu-helmer-one-reversible-reaction-three-steady-states: certified bound three

Problem: https://lefttosolve.com/biology/p/feliu-helmer-one-reversible-reaction-three-steady-states

## What is certified, and for what

Network (30) of Feliu–Helmer with two species, exponent vectors

    a = (0, 2),   b = (1, 3),   d = b - a = (1, 1),

i.e. the reversible reaction `2 X2 <=> X1 + 3 X2` together with the flow reactions `X1 <=> 0` and
`X2 <=> 0`.  The six rate constants `l1, l2, c1, c2, k1, k2` are **arbitrary positive rationals**:
the object is the infinite family of networks with this exponent pair, not a single instance.

`run.py` certifies

* **at most three** positive steady states for *every* positive choice of the rates, and
* **exactly three** positive steady states for the explicit rates `(12, 6, 14, 8, 3, 1)`,

so the maximum number of positive steady states of this network over all positive rate constants is
exactly 3.  The printed interval `{"interval": ["3", "3"]}` is the enclosure of that maximum.

Scope: this is the "bound three for an infinite explicit subfamily" partial progress named in the
problem brief.  It does **not** prove Conjecture 4.1 in general; the global maximum over all exponent
vectors is only known to lie in `[3, ∞)` (three is attained here, and by Feliu–Helmer's own CAD
examples).

Why this cell is the interesting one: Proposition 4.6 of Feliu–Helmer says the count can exceed three
only when `max(a_-, b_+ + b_- - a_+) >= 2`, and their Gale-dual bound in that case is
`max(a_-, b_+ + b_- - a_+) + 2`.  For this exponent pair that quantity is exactly 2, so their bound is
`2 + 2 = 4` and does not decide whether three is the truth.  The computation below decides it: three.

## Method

1. **Reduce to one variable.**  With `x^a = x1^a1 x2^a2`, a positive steady state solves
   `d_i (l1 x^a - l2 x^b) - c_i x_i + k_i = 0` for `i = 1, 2`.  Since `d = (1,1)`, subtracting the two
   equations cancels both reaction terms and leaves the linear relation

       x2 = (c1 x1 + k2 - k1) / c2 =: (c1 x1 + Delta) / c2,     Delta := k2 - k1,

   which every steady state satisfies.  Substituting it into the first equation and setting
   `u := c1 x1 + Delta = c2 x2` gives, after multiplication by the positive constants `c2^3` and
   `c1^4`,

       S(u) = -c1^3 l2 u^4 + c1^3 l2 Delta u^3 + c1^4 c2 l1 u^2 - c1^4 c2^3 u + c1^4 c2^3 k2.

   `run.py` derives this by exact polynomial expansion in the symbols
   `c1, c2, l1, l2, k1, k2, Delta` and asserts that the result equals the displayed one; nothing is
   hardcoded.  `u > 0 <=> x2 > 0`, so positive steady states inject into positive roots of `S`.

2. **Upper bound, uniform in the rates.**  Every coefficient of `S` is a monomial in the positive
   symbols and in `Delta`, so under each of the three cases `Delta > 0`, `Delta = 0`, `Delta < 0` each
   coefficient has one definite sign, and Descartes' rule of signs bounds the number of positive roots
   by the number of sign changes of the coefficient list (low degree first):

       Delta > 0 :  + - + + -   3 changes
       Delta = 0 :  + - + -     3 changes
       Delta < 0 :  + - + - -   3 changes

   The constant coefficient is `c1^4 c2^3 k2 > 0` because `Delta + k1 = k2`.  The three cases exhaust
   the possibilities, so **no** choice of positive rates can give four positive steady states.  This
   is a statement about the symbolic coefficients, not about sampled numbers.

3. **Lower bound, certified boxes.**  For the rates `(l1,l2,c1,c2,k1,k2) = (12,6,14,8,3,1)` the
   reduced polynomial is `c2^3 Q(x) = 1920 - 12496 x + 17808 x^2 + 7056 x^3 - 16464 x^4`.  `run.py`
   finds its positive roots with **Sturm sequences in exact rational arithmetic** (so the count three
   is a theorem, not a numerical observation), bisects each root into a rational box of width below
   `1e-18`, and then certifies each box with a **Krawczyk test in exact interval arithmetic**:
   `Y = (mid J)^{-1}` computed exactly, `K(X) = c - Y F(c) + (I - Y J(X))(X - c)` evaluated with
   rational endpoints, and `K(X)` required to lie in the interior of `X`.  That proves each box
   contains exactly one zero of the steady-state system.  The three boxes are pairwise disjoint and
   lie in the positive orthant:

       x1 in (0.237185102950706, ...)   x2 in (0.165073930163709, ...)
       x1 in (0.509563544092141, ...)   x2 in (0.641736202161247, ...)
       x1 in (0.836001493670459, ...)   x2 in (1.213002613923304, ...)

## Error analysis

There are no floating point numbers in the computation: every quantity is a `fractions.Fraction`,
so every addition, multiplication and comparison is exact and no rounding occurs.  The only finite
precision is the width of the rational isolating boxes, and that is not an error term: the Sturm count
proves how many roots each interval contains, and the Krawczyk test proves existence and uniqueness of
a zero of the two-dimensional system inside each box.  The upper bound in step 2 involves no
arithmetic at all — only the signs of monomials and Descartes' rule of signs.

## Reproducing

    python3 run.py     # prints the derivation, the sign analysis and one JSON line; well under a second

Standard library only; no network, no randomness (the parameters are fixed constants).
