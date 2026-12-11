# Klarner's constant: certified upper bound 4.523502

**Result.** The growth constant of polyominoes (lattice animals) satisfies

    lambda <= 4.523502,

strictly improving the best published upper bound 4.5238 (Bui, *A convolutional
approach to bounding the number of polyominoes*, arXiv:2511.00461v2, Section 4;
previous records: 4.5252 by Barequet-Shalah 2022, 4.649551 by Klarner-Rivest 1973).
Together with the published lower bound 4.00253 (Barequet, Rote, Shalah, *lambda > 4*,
ESA 2015 / CACM 2016) this certifies

    4.00253 <= lambda <= 4.523502.

Only the upper endpoint is established by this submission; the lower endpoint is a
quoted published result, not recomputed here.

The bound is at the edge of what this 17-variable system can certify: the same system
is infeasible at zeta = 1/4.523501 (the monotone iteration diverges there), so the
improvement to 4.523502 is essentially the limit of Bui's Section 4 recurrences.  A
smaller upper bound needs more neighbourhood types, which is outside this submission.

## Method

The proof follows the recurrence ("convolution") approach of Bui.  For a polyomino-cell
pair (P, c), a *corner neighbourhood* fixes which positions around c must be empty and
which may be occupied.  Bui defines seventeen such neighbourhoods C, D, E, F, G, H, P,
Q, R, S, T, U, V, W, X, Y, Z, counts their occurrences C(n), ..., Z(n) over all
n-cell polyominoes, and proves (Section 4 of the paper, the lemma labelled `lem:full`
in the arXiv source) that for n >= 2 these counts satisfy a system of convolution
inequalities.  Replacing them by equalities gives monotone recurrences whose generating
functions satisfy the algebraic system

    C = z + z E,                 D = z + z G,                 E = z + z F,
    F = G + P,                   G = E + Q,                   H = D + S,
    P = E H + Q D + X R + V Y + U Y Z,
    Q = z G + z G E + z^2 (U + T G + R U),
    R = Y + W,
    S = z G + z E^2 + z^2 T + z^2 X G + z^2 Y U,
    T = X + V,
    U = D H + S D + Y R + W Y + U Z^2,
    V = z S + z^2 (G^2 + T E + R T),
    W = z S + z^2 (E G + X E + Y T),
    X = z D + z^2 (G + U),       Y = z C + z^2 (G + T),       Z = z C + z^2 (E + X).

Bui's Lemma (the comparison lemma of Section 3, labelled `lem:alternative`) says: if
positive numbers c, d, ..., z and a zeta > 0 satisfy

    c >= zeta + zeta e,   d >= zeta + zeta g,   e >= zeta + zeta f,
    f >= g + p,           g >= e + q,           h >= d + s,
    p >= e h + q d + x r + v y + u y z,
    q >= zeta g + zeta g e + zeta^2 (u + t g + r u),
    r >= y + w,
    s >= zeta g + zeta e^2 + zeta^2 t + zeta^2 x g + zeta^2 y u,
    t >= x + v,
    u >= d h + s d + y r + w y + u z^2,
    v >= zeta s + zeta^2 (g^2 + t e + r t),
    w >= zeta s + zeta^2 (e g + x e + y t),
    x >= zeta d + zeta^2 (g + u),
    y >= zeta c + zeta^2 (g + t),
    z >= zeta c + zeta^2 (e + x),

then every one of the seventeen generating functions is bounded at zeta.  A generating
function bounded at zeta has growth rate at most 1/zeta, so the growth rates of
C(n), ..., Z(n) are at most 1/zeta.  Since Bui also shows A(n) <= G(n) (the leftmost
cell of the bottom row of a polyomino has neighbourhood G), Fekete's lemma gives
lambda <= limsup G(n)^(1/n) <= 1/zeta.

This submission certifies the system above at

    zeta = 500000/2261751 = 1/4.523502

with the seventeen positive rationals (each an integer over 10^15)

| variable | value | variable | value |
|---|---|---|---|
| c | 348004121550684/10^15 | d | 430642349633351/10^15 |
| e | 574197339772787/10^15 | f | 1597382814540466/10^15 |
| g | 948011529702855/10^15 | h | 738335634446158/10^15 |
| p | 649371284521299/10^15 | q | 373814189781810/10^15 |
| r | 238645861200754/10^15 | s | 307693284723823/10^15 |
| t | 289589619360276/10^15 | u | 503612098207476/10^15 |
| v | 123446355163164/10^15 | w | 101230710015665/10^15 |
| x | 166143264147545/10^15 | y | 137415151150515/10^15 |
| z | 113113575753161/10^15 | | |

every one of the seventeen inequalities holds exactly, the smallest slack being

    z: 39977860323099161 / 5115517586001000000000000000  ~ 7.8 * 10^-12 > 0.

## Verification

`run.py` hard-codes the seventeen rationals and the rational zeta = 500000/2261751,
and checks the seventeen inequalities in exact rational arithmetic with
`fractions.Fraction`; it prints the smallest slack and, on its last line, the interval
`["4.00253", "4.523502"]`.  There is no floating-point arithmetic in the check: the
certificate is exact and its verification is exact, so the conclusion does not depend on
any rounding or tolerance.

How the certificate was found (not part of the verification, which is what matters):
the monotone fixed-point iteration of the system was run at zeta = 500000/2261751, then
the numerical fixed point was moved by a small step along the Perron vector of the
Jacobian there (spectral radius about 0.9999, so the step yields a strict supersolution),
rounded upwards to the 10^-15 grid, and checked exactly.

For reference, the published certificate of Bui at zeta = 1/4.5238 lies well inside the
feasible region; the present certificate is close to the boundary (fails at zeta =
1/4.523501).  The constant itself is believed to be about 4.06, and no claim is made
beyond the certified bound: this is an upper bound, not a value.

## References

- V. Bui, *A convolutional approach to bounding the number of polyominoes*,
  arXiv:2511.00461 (v1 Nov 2025, v2 May 2026), Sections 3-4.
- G. Barequet, G. Rote, M. Shalah, *lambda > 4: an improved lower bound on the growth
  constant of polyominoes*, ESA 2015 / Communications of the ACM 2016 (lower bound
  4.00253; quoted, not recomputed).
- G. Barequet, M. Shalah, *Improved upper bounds on the growth constant of polyominoes*,
  2022 (upper bound 4.5252).
- D. A. Klarner, R. L. Rivest, *A procedure for improving the upper bound for the number
  of n-ominoes*, 1973 (upper bound 4.649551).
