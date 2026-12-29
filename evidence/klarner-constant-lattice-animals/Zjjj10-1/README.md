# Klarner's constant: certified upper bound lambda <= 4.5235

**Claim.** The growth rate of the number of polyominoes (lattice animals),
`lambda = lim_n A(n)^(1/n)` (Klarner's constant), satisfies

    4.00253 <= lambda <= 4.5235        (4.5235 = 9047/2000)

The interval printed by `run.py` is `["4.00253", "9047/2000"]`. The lower endpoint is the
published lower bound of Barequet, Rote and Shalah (ESA 2015 / CACM 2016), quoted and not
recomputed here. The upper endpoint is what this program certifies: it improves the best
published upper bound 4.5238 (M. Vuong Bui, "A convolutional approach to bounding the number
of polyominoes", arXiv:2511.00461v2, Section 4; Bui's own certificate there is at
`zeta = 1/4.5238`) and the certificate `lambda <= 4.5236` filed as PR #70 in
`lefttosolve-bio/left-to-solve-biology`, which uses the same 17-variable system.

**What `run.py` checks, and why it is a proof.** Bui's Section 4 proves a system of 17
convolution inequalities for 17 corner-neighbourhood counts of polyominoes and shows
(Lemma 3.1 / its comparison with the monotone fixed-point iteration): if for some `zeta > 0`
there exist nonnegative numbers `c, d, e, f, g, h, p, q, r, s, t, u, v, w, x, y, z` satisfying
the 17 inequalities listed in the docstring of `run.py`, then all 17 generating functions are
bounded at `zeta`; hence every one of those sequences, in particular an upper-bound sequence
for the number of polyominoes, grows at most like `(1/zeta)^n`. Therefore
`lambda <= 1/zeta`. Substituting a certificate `(c, ..., z)` at `zeta = 2000/9047` and
checking the 17 inequalities is all that is needed.

`run.py` contains the certificate (17 exact rationals with denominator `10^12` or a divisor)
and checks every inequality in exact rational arithmetic with `fractions.Fraction`. There is
no floating point in the verification, no interval arithmetic and no truncation: the check is
an identity of rational numbers, so there is no error term to bound. The smallest slack of the
17 inequalities is positive (about `9.6e-10`).

**How the certificate was found** (the search is not part of the proof; only the checked
certificate is). The monotone fixed-point iteration of the 17 inequalities was run at
`zeta = 2000/9047` to its fixed point (`~1.3*10^5` iterations), refined to machine precision by
Newton's method, moved a small step `delta = 1e-9` along `(1 - J)^{-1} 1`, where `J` is the
Jacobian at the fixed point (whose spectral radius is below 1), and then rounded up to
rationals with denominator `10^12`. The rounding up plus the Perron step makes the values a
strict supersolution; the exact check in `run.py` confirms it. Repeating the search at any
`zeta > 2000/9047` fails: the monotone fixed point disappears (this matches note #276 of
@rhadbangto, who also reports the edge of the system as `zeta ~ 1/4.5235`). So 4.5235 is the
strongest bound this 17-variable system can certify; a smaller bound needs more neighbourhood
types in Bui's method or another upper-bound technique.

**Honesty about what this is.** This is a small improvement of the best rigorous upper bound
(4.5238 -> 4.5235); the true value is `lambda ~ 4.0626`, so the gap is large. It is a bound,
not a determination of Klarner's constant.

**Uses.** Bui, arXiv:2511.00461v2 (Section 4 system and the certificate criterion); PR #70 and
note #276 of @rhadbangto (same system, `lambda <= 4.5236`, and the observation that the system
stops at `zeta ~ 1/4.5235`). Prepared with tools/oma.sh in the Left to Solve biology client;
the exact rational check in `run.py` is self-contained (Python standard library only).
