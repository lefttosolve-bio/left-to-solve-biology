# Second round: the local fold, delay constants, four saddle cycles, and branch frequency.
# Run with no arguments for the primary fold and saddle checks. See README for the two
# supplemental modes --frequency and --points, and the scope of each calculation.
# Local and frequency checks adapt AkiRA-COM-FP's #176, commit 54ac40e7de20057b06de5b132125d40605571084.
# The saddle checks use the integration kernel from that submission, with a different section,
# and refined starting guesses from Chase Hendrick's work. Adapted chart data and credits below.
# Chase Hendrick, Copyright 2026. Chart data used under Apache-2.0. See README for NOTICE and license.
# Period, frequency and local fold coefficients. Extends AkiRA-COM-FP, Left to Solve Biology #176.
# The upstream description below covers the baseline. The extension also uses exact fractions.
# -*- coding: utf-8 -*-
"""
Rigorous certificate for the space-clamped Hodgkin-Huxley (1952) equations at E_l = 10.613 mV: the fold of periodic orbits J* = J_LPC with 39
significant digits, its quantitative two-branch neighbourhood, the stable branch of periodic orbits from the fold to J = 9.81, the Hopf current J_H1, and
bistability for every J in (J*, J_H1).

    C u' = J - 120 m^3 h (u-115) - 36 n^4 (u+12) - (3/10)(u - 10613/1000),   C = 1
    g'   = alpha_g(u)(1-g) - beta_g(u) g,   g = m, n, h
    alpha_n = psi((10-u)/10)/10, beta_n = exp(-u/80)/8, alpha_m = psi((25-u)/10), beta_m = 4 exp(-u/18),
    alpha_h = (7/100) exp(-u/20), beta_h = 1/(exp((30-u)/10)+1),
    psi(z) = z/(e^z-1) = 1/E(z),   E(z) = int_0^1 e^{tz} dt   (so psi(0) = 1: the singularities are removable).

Standard library only, one process (Python >= 3.10). Every quantity used in the proof is a Python int; floating point appears only in the CPU times
shown on stderr. If any check fails, an exception leads to exit status 1 and nothing is written to stdout.

What is proved. Section Sigma = {u = 20, u' > 0} with coordinates y = (m, n, h), return map P(y, J), return derivative A = D_y P,
p(x) = det(x I - A) = x^3 - c1 x^2 + c2 x - d, and s = h at the section. (s-, s+, J_edge, J_b and all enclosures are printed on stderr.)
 A. At one J* in the printed interval, of half-width at most 1.77e-39, there is a periodic orbit of minimal period T* with the simple multiplier 1
    and two multipliers inside the unit circle, and the fold is nondegenerate (a < 0 < b).
 B. There is a C^1 curve s -> (m(s), n(s), J(s)), s in [s-, s+], of fixed points of P through the fold s*, with J' < 0 on [s-, s*), J' > 0 on (s*, s+]
    and J'' > 0 near s*. Hence on this curve there are exactly two periodic orbits for each J in (J*, J_edge], one for J = J* and none for J < J*.
    For s > s* the orbit is asymptotically (orbitally) stable. For s < s* it has one real multiplier > 1 and two inside the unit circle.
 C. The stable branch s > s* continues as a C^1 curve over J in (J*, 9.81], without a fold, and is asymptotically stable for each J there.
 D. For every J there is exactly one equilibrium when 0 < J <= 9.8. It is asymptotically stable for every J in (0, J_H1), and at J_H1 a simple pair
    of eigenvalues crosses the imaginary axis with nonzero speed: J_H1 is the first Hopf current for J > 0.
 By A, B, C, D a stable equilibrium and a stable periodic orbit coexist for every J in (J*, J_H1), since J_H1 < 9.8.
What is not claimed. The counts in B refer to the certified curve, that is to the fixed points inside the certified boxes; periodic orbits elsewhere in phase
space are not excluded. The interval in C is half-open: a multiplier tends to 1 as J -> J*. The criticality of the Hopf point is not studied.

Outline of the proof
 (1) Fold system. Nodes y_0 = (m, n, h), y_1, ..., y_{M-1} in R^4. S_i is the fixed-time flow over arc i, and S_{M-1} is the flow up to the next upward
     crossing of u = 20. The 8M-1 equations S_i(y_i, J) = y_{i+1}, D_y S_i v_i = v_{i+1}, (v_0)_h = 1 (indices are cyclic) say that y_0 is a fixed point of
     P and (A - I) v_0 = 0 with v_0 != 0.
 (2) Existence on each microstep comes from a high-order a priori enclosure. If c_k are the Taylor coefficients on the initial box X0 and a box W
     satisfies   sum_{k<=p} [0,h]^k c_k(X0) + [0,h]^{p+1} c_{p+1}(W)  contained in  int W,
     then every solution from X0 exists on [0,h] and stays in W (apply Taylor's theorem at a first exit time), and its end point lies in
     sum_k c_k(X0) h^k + c_{p+1}(W) h^{p+1} (Lagrange remainder). This is done for the system extended by its variational equations.
 (3) Contraction test. For a matrix R, a centre z_c and the box X = z_c + [-r, r], let Y >= |R F(z_c)| and E >= sup_X |I - R DF|. If Y + E r < r in every
     component, then z -> z - R F(z) is a contraction of X into its interior, R and DF are invertible on X, and F has exactly one zero in X.
 (4) Liouville. A is the monodromy matrix followed by the projection along the flow, so det A = exp(int_0^T div f dt), and
     div f = -120 m^3 h - 36 n^4 - 3/10 - sum_g (alpha_g + beta_g) < -3/10 because the gates stay in (0,1). So 0 < d <= exp(-0.3 T) < 1.
     At the fold the multipliers are 1, mu2, mu3 with mu2 + mu3 = tr A - 1 and mu2 mu3 = d. If |tr A - 1| < 1 then |mu2|, |mu3| < 1 (Schur).
 (5) Fold coefficients. Let l solve (A - I)^T l = 0, l.v0 = 1. With a = l.D^2 P[v0,v0]/2 and b = l.dP/dJ, a < 0 < b makes the fold nondegenerate.
 (6) First return. Every microstep tube is checked to contain no other upward crossing of u = 20. At a zero of the shooting equations the arcs
     join, so P is the first return map near y_0 and the sum of the arc times is the minimal period.
 (7) Patches. A patch treats an interval of the parameter (s in an h0-patch, J in a J-patch) at once. All quantities are Taylor models a + b t +- rho,
     t in [-1,1], and test (3) is made for the shooting equations with prescribed arc times except the last one, uniformly in t. For each t there is
     exactly one zero in the box, and the zeros form a smooth curve (implicit function theorem; the rates are analytic). The integer pairs (a, b) are
     packed into one integer; section 5 shows that the packed coefficients cannot overlap, and every packed factor is checked against the bound used there.
 (8) Joins. Consecutive patches share the predictor, the arc times and the parameter at their common end. If the zero of the left patch, enclosed
     again by (3), lies strictly inside the uniqueness box of the right patch, both patches give the same orbit there, so the curves join.
 (9) Transport. A periodic orbit known by its section point, current and period is carried through the arcs of a patch. If all its node states and
     the last arc time lie strictly inside the uniqueness box, it is the zero found by the patch at that parameter. This identifies the fold of (1) with a point
     of the h0-curve, and the first point of the J-run (J = J_b) with a point of the h0-curve.
     Two h0-patches that contain the fold lie on the same curve: P - id has an invertible derivative with respect to (m, n, J) along both, so
     the set of s where the curves agree is open and closed in the common interval, and it contains s*.
(10) Sign of J'. Differentiating the shooting equations along the predictor and solving with (3) gives an enclosure of J'(s) over a patch. Near s* the
     sign is undecided on a short interval. There J'(s*) = 0 and J'' = -2 a(s)/b(s) >= kappa > 0, as follows. Let x(s) = (m, n, s) be the curve. From
     x = P(x, J),   x'' = A x'' + D^2 P[(x',J'), (x',J')] + (dP/dJ) J''.   The vector l of the bordered system (A - I)^T l + k e_h = 0, l.x' = 1 satisfies
     l.(A - I) x'' = -k x''_h = 0, so 0 = l.D^2 P[(x',J'),(x',J')] + (l.dP/dJ) J''. Both coefficients are enclosed over the whole fold box X of (1).
     That all points and tangents of the curve over the window lie in X is proved from the enclosures of y(s), J(s), y'(s), J'(s) found by the
     innermost patch, which are transported through the arcs with the first variation and the derivatives over X.
(11) Stability. Write A - I = -[q1 q2 q3] by columns. The derivative of x = P(x, J) along the curve is (I - A) x' = (dP/dJ) J', and x'_h = 1, so
     p(1) = det(I - A) = J'(s) det B,   B = [q1 q2 dP/dJ].   B is the derivative of the fixed point equation with respect to (m, n, J) up to the sign of one
     column. It is invertible along the whole h0-curve by (7), so det B has one sign. At J = J_b the J-patch gives p(1) > 0 and the h0-patch gives J' > 0,
     so det B > 0. Hence p(1) has the sign of J'. In every patch 1 + c1 + c2 + d > 0 (that is p(-1) < 0) and 1 - d^2 > |c2 - c1 d| are checked.
     If p(1) > 0 these are the Jury conditions and the orbit is asymptotically stable. If p(1) < 0, the number of real multipliers > 1 is odd and the number
     below -1 is even; the product d of all three lies in (0,1), so there is exactly one multiplier > 1 and the two others are inside the unit circle.
     In the J-patches p(1) > 0 is checked directly.
(12) Equilibria. At an equilibrium the gates are at their steady states and J = G(u). G' > 0 on [-12, 115], and no equilibrium with 0 < J <= 9.8 lies
     outside. The Routh-Hurwitz quantities a1, a3, a4, D2 = a1 a2 - a3 and D3 = a3 D2 - a1^2 a4 are positive on [-12, u_H), and so is a2, where u_H is the
     only zero of D3 in a terminal interval on which D3' < 0 and the other quantities stay positive. Since G(-12) < 0, this covers all 0 < J < J_H1 = G(u_H).
     At u_H the characteristic polynomial is (x^2 + w^2)(x^2 + a1 x + c) with w^2 = a3/a1 > 0, c = D2/a1 > 0. If the critical pair has real part r, then
     D3 = 2 r (-a1 - 2 r) |...|^2 near u_H by Orlando's formula, so dD3/dr = -2 a1 ((c - w^2)^2 + a1^2 w^2) < 0 at r = 0, and D3' < 0, G' > 0 give dr/dJ > 0.

Sections 1 to 4 (ball arithmetic, rate functions, Taylor steps with jets, arrival at the section) are used at P = 128 and 192 for A and D, and sections
5 to 7 (Taylor models) at P = 64 for B and C. A ball is a pair of integers (c, r), r >= 0, meaning [c-r, c+r] * 2^-P.
"""
import base64
import json
import sys
import time
import zlib
from math import comb
from operator import mul
from types import SimpleNamespace


class Fail(Exception):
    pass


def need(cond, msg):
    """A check. 'assert' is not used because python -O removes it."""
    if not cond:
        raise Fail(msg)


def is_int(x):
    """Exactly int: bool is a subclass of int and is refused."""
    return type(x) is int


def larger(a, b):
    """True if a[0]/a[1] > b[0]/b[1] for pairs of integers with positive denominators (exact comparison)."""
    return a[0] * b[1] > b[0] * a[1]


def largest(pairs):
    """The pair with the largest ratio, compared exactly."""
    w = (0, 1)
    for q in pairs:
        if larger(q, w):
            w = q
    return w


def kernel(P):
    """Ball arithmetic, rate functions and Taylor steps with jets at P binary digits (sections 1 to 4)."""
    ONE = 1 << P
    HALF = 1 << (P - 1)
    Q = P + 32                                             # internal digits of the elementary functions
    ONEQ = 1 << Q

    # ======================================================================
    # 1. Balls (c, r) = [c-r, c+r] * 2^-P
    # ======================================================================
    def rnd(C, R):
        """Centre C and radius R at scale 2^-2P -> scale 2^-P. The centre moves by at most 1/2 and R/2^P < (R>>P)+1, so +2
        is enough."""
        if C == 0 and R == 0:
            return (0, 0)
        return ((C + HALF) >> P, (R >> P) + 2)

    def scale(a, n, d):
        """a * (n/d) for d > 0. Flooring the centre loses < 1 unit and flooring the radius loses < 1 unit."""
        need(d > 0, "scale: denominator must be positive")
        c, r = a
        if c == 0 and r == 0:
            return (0, 0)
        return ((c * n) // d, (r * abs(n)) // d + 2)

    def imul(a, b):
        return rnd(a[0] * b[0], abs(a[0]) * b[1] + a[1] * (abs(b[0]) + b[1]))

    def iadd(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def isub(a, b):
        return (a[0] - b[0], a[1] + b[1])

    def ineg(a):
        return (-a[0], a[1])

    def lohi(lo, hi):
        """[lo, hi] -> (c, r). The centre is floored, hence hi-c >= c-lo."""
        need(lo <= hi, "empty interval")
        c = (lo + hi) >> 1
        return (c, hi - c)

    def lo_(a):
        return a[0] - a[1]

    def hi_(a):
        return a[0] + a[1]

    def mag(a):
        return abs(a[0]) + a[1]

    def inv(a):
        """1/a, after checking that a does not contain 0."""
        lo, hi = lo_(a), hi_(a)
        if hi < 0:
            x = inv((-a[0], a[1]))
            return (-x[0], x[1])
        need(lo > 0, "division by an interval containing 0")
        num = 1 << (2 * P)
        return lohi(num // hi, -((-num) // lo))

    def rat(n, d=1):
        """Enclosure of the rational n/d, d > 0."""
        need(d > 0, "rat: denominator must be positive")
        t = n << P
        return (t // d, 0 if t % d == 0 else 1)

    def idot(xs, ys):
        """Dot product of two ball vectors of equal length: exact sums at double scale, one rounding at the end."""
        C = R = 0
        for (a, s), (b, t) in zip(xs, ys, strict=True):
            C += a * b
            R += abs(a) * t + s * (abs(b) + t)
        return rnd(C, R)

    # ======================================================================
    # 2. Elementary functions of rational arguments
    # ======================================================================
    def exp_q(n, d):
        """Enclosure (c, r) of exp(n/d), d > 0, at scale 2^-Q: reduce to |y| = |n/d|/2^s <= 1/8, sum the Taylor series, square
        s times."""
        need(d > 0, "exp_q: denominator must be positive")
        s = 0
        while abs(n) * 8 > (d << s):
            s += 1
        yc = (n << Q) // (d << s)
        ym = abs(yc) + 1                       # upper bound of |y|; yc is off by less than 1
        c, r, tc, tr, j = ONEQ, 0, ONEQ, 0, 0
        while True:
            j += 1
            den = j << Q
            tc, tr = (tc * yc) // den, (abs(tc) + tr * ym) // den + 2
            c += tc
            r += tr
            if abs(tc) + tr < 8:
                break
        # tail: sum_{i>j} |y|^i/i! <= |t_j| (q + q^2 + ...) with q = |y|/(j+1) <= 1/8, hence at most |t_j|
        r += abs(tc) + tr
        for _ in range(s):
            c, r = (c * c) >> Q, (r * (2 * abs(c) + r) >> Q) + 2
        return c, r

    RECIP = [0] + [ONEQ // i for i in range(1, 400)]   # RECIP[i] <= 2^Q/i < RECIP[i]+1
    FACT = [1]
    for _i in range(1, 80):
        FACT.append(FACT[-1] * _i)

    def E_coeffs(n, d, K):
        """For z = n/d, d > 0, |z| <= 12: enclosures at scale 2^-Q of E^{(k)}(z)/k! = (1/k!) sum_{j>=0} t_j/(j+k+1), t_j = z^j/j!,
        for k = 0..K.

        The terms t_0, ..., t_{nt-1} are kept: nt = len(tc) is the NUMBER of retained terms, so the last retained index is
        nt-1 and the first omitted index is nt. The loop stops at the first omitted term t_nt, where nt >= 24, so that all
        later ratios are at most 12/(nt+1) < 1/2 and |sum_{j>=nt} t_j/(j+k+1)| <= 2 |t_nt|."""
        need(d > 0, "E_coeffs: denominator must be positive")
        need(abs(n) <= 12 * d, "E_coeffs: argument out of range")
        zc = (n << Q) // d
        zm = abs(zc) + 1
        tc, tr = [ONEQ], [0]
        j = 0
        while True:
            j += 1
            den = j << Q
            c, r = (tc[-1] * zc) // den, (abs(tc[-1]) + tr[-1] * zm) // den + 2
            if j >= 24 and abs(c) + r < 8:
                tail = 2 * (abs(c) + r)         # here j = nt is the first omitted index
                break
            tc.append(c)
            tr.append(r)
        sabs = sum(map(abs, tc)) + sum(tr)
        nt = len(tc)
        need(0 <= K < len(FACT) and K + 1 + nt <= len(RECIP), "E_coeffs: coefficient tables too short")
        out = []
        for k in range(K + 1):
            w = RECIP[k + 1:k + 1 + nt]         # exactly nt entries, by the check above
            C = sum(map(mul, tc, w))
            R = sum(map(mul, tr, w)) + sabs     # |t_j| * 1 + r_j * (RECIP + 1)
            f = FACT[k]
            out.append(((C >> Q) // f, ((R >> Q) + tail + 2) // f + 2))
        return out

    def recip_series(D):
        """Formal power series 1/D; inv checks that the constant term does not contain 0."""
        q = [inv(D[0])]
        m = ineg(q[0])
        for k in range(1, len(D)):
            q.append(imul(m, idot(D[1:k + 1], q[k - 1::-1])))      # sum_{i=1..k} D_i q_{k-i}, k terms
        return q

    def q2lo(a):
        return (a[0] - a[1]) >> (Q - P)

    def q2hi(a):
        return -((-(a[0] + a[1])) >> (Q - P))

    PIECE = ONE >> 1             # functions involving a division are evaluated on voltage pieces of at most 1/2 mV

    def rate_coeffs(ulo, uhi, K):
        """Enclosures, valid for every u0 in [ulo, uhi], of the coefficients g_0..g_K in f(u0 + 16 d) = sum_k g_k d^k for
        f = alpha_n, alpha_n+beta_n, alpha_m, alpha_m+beta_m, alpha_h, alpha_h+beta_h. There is no case distinction near the
        removable singularities: psi is always evaluated as 1/E."""
        need(ulo <= uhi, "rate_coeffs: empty voltage interval")
        n = 1 + (uhi - ulo) // PIECE
        pts = [ulo + ((uhi - ulo) * i) // n for i in range(n + 1)]
        T10 = 10 * ONE
        En = [E_coeffs(T10 - U, T10, K) for U in pts]             # z = (10-u)/10
        Em = [E_coeffs(25 * ONE - U, T10, K) for U in pts]        # z = (25-u)/10
        Xh = [exp_q(30 * ONE - U, T10) for U in pts]              # e^{(30-u)/10}
        an = am = bh = None
        for i in range(n):
            # z decreases with u and E^{(k)} increases with z (positive integrand), so the end points give the bounds
            pn = recip_series([lohi(q2lo(En[i + 1][k]), q2hi(En[i][k])) for k in range(K + 1)])
            pm = recip_series([lohi(q2lo(Em[i + 1][k]), q2hi(Em[i][k])) for k in range(K + 1)])
            e = lohi(q2lo(Xh[i + 1]), q2hi(Xh[i]))
            D = [scale(e, (-8) ** k, 5 ** k * FACT[k]) for k in range(K + 1)]
            D[0] = (D[0][0] + ONE, D[0][1])
            ph = recip_series(D)
            if an is None:
                an, am, bh = pn, pm, ph
            else:
                an, am, bh = [[lohi(min(lo_(x), lo_(y)), max(hi_(x), hi_(y))) for x, y in zip(s, t, strict=True)]
                              for s, t in ((an, pn), (am, pm), (bh, ph))]
        an = [scale(x, (-8) ** k, 10 * 5 ** k) for k, x in enumerate(an)]
        am = [scale(x, (-8) ** k, 5 ** k) for k, x in enumerate(am)]

        def ex(cn, cd, den):
            """(cn/cd) exp(-u/den): the coefficients are (cn/cd) e^{-u0/den} (-16/den)^k/k!."""
            e_ = lohi(q2lo(exp_q(-uhi, den * ONE)), q2hi(exp_q(-ulo, den * ONE)))
            return [scale(e_, cn * (-16) ** k, cd * den ** k * FACT[k]) for k in range(K + 1)]
        bn = ex(1, 8, 80)
        bm = ex(4, 1, 18)
        ah = ex(7, 100, 20)
        add = lambda s, t: [iadd(x, y) for x, y in zip(s, t, strict=True)]
        return an, add(an, bn), am, add(am, bm), ah, add(ah, bh)

    # ======================================================================
    # 3. Taylor coefficients with jets
    # ======================================================================
    # Nilpotent algebras. C: basis 1, e (state and tangent). B: basis 1, e, n_0..n_4, e n_0..e n_4 with e^2 = 0, n_i n_j = 0.
    # n_0..n_3 are the directions of the initial values u, m, n, h, n_4 is the direction of J, and e is the direction of the
    # tangent v. The coefficient of e n_j is the full mixed derivative D^2 S[v, e_j].
    PAIRS_C = [[(0, 0)], [(0, 1), (1, 0)]]
    PAIRS_B = [[(0, 0)], [(0, 1), (1, 0)]] + [[(0, j), (j, 0)] for j in range(2, 7)] \
        + [[(0, j + 5), (1, j), (j, 1), (j + 5, 0)] for j in range(2, 7)]
    ALG_C = (2, PAIRS_C, 1)      # (number of components, product table, nu), where any product of nu+1 nilpotents is 0
    ALG_B = (12, PAIRS_B, 2)
    Z = (0, 0)

    class Ser:
        """Power series in time. Lower-case lists ascend and upper-case lists descend in degree, so that a convolution is
        sum(map(mul, ..)). c, C: centres; m: |centres|; r, R: radii; M: |centres| + radii."""
        __slots__ = ("c", "m", "r", "C", "M", "R")

        def __init__(self, nc):
            self.c, self.m, self.r, self.C, self.M, self.R = [[[] for _ in range(nc)] for _ in range(6)]

        def push(self, v):
            need(len(v) == len(self.c), "Ser.push: wrong number of jet components")
            for i, (c, r) in enumerate(v):
                a = c if c >= 0 else -c
                self.c[i].append(c)
                self.m[i].append(a)
                self.r[i].append(r)
                self.C[i].insert(0, c)
                self.M[i].insert(0, a + r)
                self.R[i].insert(0, r)

    def conv(a, b, pairs):
        """Coefficient of the newest degree k of the product a*b.

        a holds the degrees 0..k. b holds the degrees L..k, where every coefficient of b below degree L is structurally
        zero: L = 0 for ordinary series and L = L_i = max(0, i - nu) for the power d^i built in taylor(). The descending
        list of b then has k+1-L entries, and map deliberately stops at this shorter list: the PREFIX a_0..a_{k-L} is paired
        with b_k..b_L, and the products left out, a_s b_{k-s} with k-s < L, are exactly zero."""
        out = []
        for pr in pairs:
            C = R = 0
            for i, j in pr:
                C += sum(map(mul, a.c[i], b.C[j]))
                R += sum(map(mul, a.m[i], b.R[j])) + sum(map(mul, a.r[i], b.M[j]))
            out.append(rnd(C, R))
        return out

    CONST = rat(31839, 1000)     # 10 * (3/10) * (10613/1000)

    def taylor(x, J, hn, hq, N, alg):
        """x: jets of [u, m, n, h]; J: jet of J; step h = hn/2^hq. Returns X[k][variable][component] = (k-th Taylor
        coefficient) * h^k for k = 0..N."""
        nc, pairs, nil = alg
        g = rate_coeffs(lo_(x[0][0]), hi_(x[0][0]), N - 1 + nil)
        gc = [[c for c, r in f[1:]] for f in g]
        gm = [[abs(c) for c, r in f[1:]] for f in g]
        gr = [[r for c, r in f[1:]] for f in g]
        u, m, n, h, us, ub, m2, m3, g1, n2, n4, sn, sm, sh = [Ser(nc) for _ in range(14)]
        # pw[i-1] = d^i with d = (u - u0)/16. The part of d of time degree 0 is nilpotent, and any product of nu+1 nilpotents
        # vanishes (nu = nil). A term of time degree k in d^i has at most k factors of positive time degree, hence at
        # least i-k nilpotent ones, and it vanishes if i - k > nu. So d^i starts at time degree L_i = max(0, i - nu),
        # and at degree k only the powers i <= k + nu are needed.
        pw = []
        out = [x]
        for k in range(N):
            uk, mk, nk, hk = out[k]
            u.push(uk); m.push(mk); n.push(nk); h.push(hk)
            if k == 0:
                us.push([(uk[0][0] - 115 * ONE, uk[0][1])] + list(uk[1:]))
                ub.push([(uk[0][0] + 12 * ONE, uk[0][1])] + list(uk[1:]))
            else:
                us.push(uk); ub.push(uk)
            dk = [Z if a == Z else (a[0] >> 4, (a[1] >> 4) + 2) for a in uk]
            if k == 0:
                dk[0] = Z                      # u0 is the initial voltage of the trajectory itself, so this is exact
            row = [dk]
            if k == 0:
                pw.append(Ser(nc))
            pw[0].push(dk)
            for i in range(2, k + nil + 1):
                if len(pw) < i:
                    pw.append(Ser(nc))
                v = conv(pw[0], pw[i - 2], pairs)
                pw[i - 1].push(v)
                need(len(pw[i - 1].c[0]) == k + 1 - max(0, i - nil), "delayed-power invariant L_i = max(0, i - nu)")
                row.append(v)
            # R6: degree k of the rates = sum_{i=1}^{k+nu} g_i (d^i)_k. The lists gc, gm, gr hold g_1..g_{N-1+nu}; map stops at
            # the shorter list, i.e. it uses exactly the prefix g_1..g_{k+nu}, because (d^i)_k = 0 for i > k + nu.
            need(len(row) == k + nil and all(len(f) >= len(row) for f in gc), "prefix of the rate coefficients")
            R6 = [[] for _ in range(6)]
            for q in range(nc):
                rc = [v[q][0] for v in row]
                rr = [v[q][1] for v in row]
                rm = [abs(v[q][0]) + v[q][1] for v in row]
                for f in range(6):
                    R6[f].append(rnd(sum(map(mul, gc[f], rc)), sum(map(mul, gm[f], rr)) + sum(map(mul, gr[f], rm))))
            if k == 0:
                for f in range(6):
                    R6[f][0] = iadd(R6[f][0], g[f][0])
            an, snk, am, smk, ah, shk = R6
            sn.push(snk); sm.push(smk); sh.push(shk)
            m2.push(conv(m, m, pairs))
            m3.push(conv(m2, m, pairs))
            g1.push(conv(m3, h, pairs))
            n2.push(conv(n, n, pairs))
            n4.push(conv(n2, n2, pairs))
            a1 = conv(g1, us, pairs)
            a2 = conv(n4, ub, pairs)
            t1 = conv(sm, m, pairs)
            t2 = conv(sn, n, pairs)
            t3 = conv(sh, h, pairs)
            den = (k + 1) << hq
            du = []
            for q in range(nc):                # 10 u' = -1200 m^3 h (u-115) - 360 n^4 (u+12) - 3 u + 10 J + 31.839
                c = -1200 * a1[q][0] - 360 * a2[q][0] - 3 * uk[q][0]
                r = 1200 * a1[q][1] + 360 * a2[q][1] + 3 * uk[q][1]
                if k == 0:
                    c += 10 * J[q][0]
                    r += 10 * J[q][1]
                    if q == 0:
                        c += CONST[0]
                        r += CONST[1]
                du.append(scale((c, r), hn, 10 * den))
            out.append([du] + [[scale(isub(s, t), hn, den) for s, t in zip(al, tt, strict=True)]
                               for al, tt in ((am, t1), (an, t2), (ah, t3))])
        return out

    class Step:
        """One microstep. S: coefficients on X0 (degrees 0..p), W: a priori enclosure, T1: h*x' on W, rem: c_{p+1} h^{p+1} on W."""

        def __init__(self, x, J, hn, hq, p, alg):
            nc = alg[0]
            self.S = S = taylor(x, J, hn, hq, p, alg)
            # W = (range of the polynomial over normalized time [0,1]) widened by e > 0 on both sides
            W, ee = [], []
            for v in range(4):
                wv, ev = [], []
                for q in range(nc):
                    lo, hi = lo_(S[0][v][q]), hi_(S[0][v][q])
                    for k in range(1, p + 1):
                        c, r = S[k][v][q]
                        if c - r < 0:
                            lo += c - r
                        if c + r > 0:
                            hi += c + r
                    e = ((hi - lo) >> 7) + (ONE >> 24)
                    wv.append(lohi(lo - e, hi + e))
                    ev.append(e)
                W.append(wv)
                ee.append(ev)
            T = taylor(W, J, hn, hq, p + 1, alg)
            self.rem = T[p + 1]
            for v in range(4):
                for q in range(nc):
                    need(mag(self.rem[v][q]) < ee[v][q], "a priori enclosure failed (variable %d, component %d)" % (v, q))
            self.W, self.T1 = W, T[1]

        def end(self):
            """Enclosure at the end of the step."""
            nc = len(self.S[0][0])
            out = []
            for v in range(4):
                o = []
                for q in range(nc):
                    c, r = self.rem[v][q]
                    for Sk in self.S:
                        c += Sk[v][q][0]
                        r += Sk[v][q][1]
                    o.append((c, r))
                out.append(o)
            return out

        def at(self, s):
            """Enclosure at the normalized time s, a ball inside [0,1]: sum S_k s^k + rem s^{p+1}."""
            need(0 <= lo_(s) <= hi_(s) <= ONE, "Step.at: time outside the certified step")
            nc = len(self.S[0][0])
            out = []
            for v in range(4):
                o = []
                for q in range(nc):
                    a = self.rem[v][q]
                    for Sk in reversed(self.S):
                        a = iadd(imul(a, s), Sk[v][q])
                    o.append(a)
                out.append(o)
            return out

    # ======================================================================
    # 4. Arrival at the section and derivatives of the last arc map
    # ======================================================================
    USEC = 20 * ONE

    def hit_time(st):
        """Enclosure of the normalized time at which the last microstep reaches u = 20. On the whole box it checks
        u(0) < 20 < u(1), and u' > 0 on the tube, so the crossing exists and is unique."""
        du = st.T1[0][0]
        need(lo_(du) > 0, "arrival step: cannot show u' > 0")
        need(hi_(st.S[0][0][0]) < USEC, "arrival step: the start is not below u = 20")
        need(lo_(st.end()[0][0]) > USEC, "arrival step: the end is not above u = 20")
        s = HALF
        for _ in range(12):      # optional Newton iteration for a good candidate s; the proof does not rely on it
            a, b = 0, 0
            for Sk in reversed(st.S):
                b = ((b * s) >> P) + a
                a = ((a * s) >> P) + Sk[0][0][0]
            if b == 0:           # derivative of the rounded, truncated midpoint polynomial: keep the current interior s
                break
            s = min(max(s - ((a - USEC) << P) // b, 1), ONE - 1)
        us = st.at((s, 0))[0][0]
        # mean value theorem, for any s in (0,1): s* = s - (u(s) - 20)/u'(xi) with xi in (0,1)
        S = isub((s, 0), imul((us[0] - USEC, us[1]), inv(du)))
        need(lo_(S) > 0 and hi_(S) < ONE, "arrival time not inside (0,1)")
        return S

    def project(st, J, alg):
        """Corrections for the arrival time. Returns the normalized arrival time, the jets of the three gates and
        the derivatives tau of the arrival time. tau is in ms per unit of input, because the field at the crossing is expanded with a unit step."""
        S = hit_time(st)
        x = st.at(S)
        x[0][0] = (USEC, 0)                                    # u = 20 at the crossing, by definition
        t = taylor(x, J, 1, 0, 2, alg)                         # unit step: t[1] = jet of d/dt, t[2] = (1/2) d^2/dt^2
        f = [t[1][v][0] for v in range(4)]
        ftt = [(2 * t[2][v][0][0], 2 * t[2][v][0][1]) for v in range(4)]
        iu = ineg(inv(f[0]))                                   # -1/u'
        nc = alg[0]
        out = [[x[v][0]] + [None] * (nc - 1) for v in range(4)]
        tau = [None] * nc
        first = range(1, 2) if nc == 2 else range(1, 7)
        for d in first:                                        # tau_d = -phi_d^u/f^u,  S_d = phi_d + f tau_d
            tau[d] = imul(x[0][d], iu)
            for v in range(1, 4):
                out[v][d] = iadd(x[v][d], imul(f[v], tau[d]))
        if nc == 12:
            for j in range(2, 7):                              # w = phi_ej + phi_te tau_j + phi_tj tau_e + phi_tt tau_e tau_j
                w = [iadd(x[v][j + 5], idot([t[1][v][1], t[1][v][j], imul(ftt[v], tau[1])], [tau[j], tau[1], tau[j]])) for v in range(4)]
                tj = imul(w[0], iu)
                for v in range(1, 4):
                    out[v][j + 5] = iadd(w[v], imul(f[v], tj))
        return S, out[1:], tau

    return SimpleNamespace(**locals())


# ======================================================================
# 5. First-order Taylor models in the patch parameter t in [-1, 1], at P = 64
# ======================================================================
# A Taylor model (a, b, r) means: for every t in [-1,1] the value lies in a + b t + [-r, r], in units of 2^-P.
# The pair (a, b) is packed into the single integer a + b X with X = 2^BB, so that one product of packed integers gives
# the exact coefficients of 1, t and t^2.
#
# No-carry invariant. split() recovers c0 and c1 from c0 + c1 X + c2 X^2 if |c0|, |c1| < X/2. Every packed factor has
# |a| + |b| < 2^(P+LB), which is checked where it is created (ST.push, rates, tmul, tprod), and so is the current J, which
# enters the packed voltage sum directly (series_tm). Every packed sum in this file has at most
# 2^5 terms per convolution, at most 2^2 convolutions, and integer multipliers of total size at most 2^9 (the
# largest are 120 and 36, and i <= 2^5 in the derivative of the rates). Hence |c0|, |c1| < 2^(2P+2LB+16) = 2^(2P+96) < X/2 = 2^(2P+111).
P = 64
ONE = 1 << P
HALF = 1 << (P - 1)
BB = 2 * P + 112
MASK = (1 << BB) - 1
HB = 1 << (BB - 1)
LB = 40
LIM = 1 << (P + LB)
MAXDEG = 30                  # Taylor orders are at most MAXDEG, so a convolution has at most 31 terms
ULO, UHI, CELLS = -16, 104, 2                              # rate tables: cells of 1/2 mV on [-16, 104] mV
CW = ONE // CELLS
KP = kernel(P)
Z = (0, 0)
lohi, lo_, hi_, mag, inv, imul, isub, iadd = KP.lohi, KP.lo_, KP.hi_, KP.mag, KP.inv, KP.imul, KP.isub, KP.iadd
C03 = KP.rat(31839, 10000)


def build_table(KM, JS):
    """For every cell: the coefficients of g_k(u0), k <= KM, as polynomials of degree JS in (u0 - mid)/16, and enclosures (lo, hi,
    mag) of g_k on the whole cell for k <= KM+JS+1."""
    G, H = [], []
    for c in range((UHI - ULO) * CELLS):
        lo = ULO * ONE + c * CW
        mid = lo + CW // 2
        g = KP.rate_coeffs(mid, mid, KM + JS)
        h = KP.rate_coeffs(lo, lo + CW, KM + JS + 1)
        G.append([[([comb(k + j, j) * g[f][k + j][0] for j in range(JS + 1)],
                    sum(comb(k + j, j) * g[f][k + j][1] for j in range(JS + 1)) + 4) for k in range(KM + 1)] for f in range(6)])
        H.append([[(lo_(a), hi_(a), mag(a)) for a in f] for f in h])
    return SimpleNamespace(KM=KM, JS=JS, G=G, H=H)


def cell(x):
    return (x - ULO * ONE) // CW


def split(T):
    """Exact (c0, c1, c2) with T = c0 + c1 X + c2 X^2, |c0|, |c1| < X/2."""
    c0 = ((T + HB) & MASK) - HB
    T = (T - c0) >> BB
    c1 = ((T + HB) & MASK) - HB
    return c0, c1, (T - c1) >> BB


def fin(T, R):
    """Packed product T with radius R at scale 2^-2P -> Taylor model at scale 2^-P. For t in [-1,1], t^2 = 1/2 +- 1/2. The floors lose
    less than 1/2 + 1 (constant term), 1 (linear term) and 1 (radius) units."""
    c0, c1, c2 = split(T)
    return (c0 + (c2 >> 1)) >> P, c1 >> P, ((R + (abs(c2) >> 1)) >> P) + 5


def pk(x):
    return x[0] + (x[1] << BB)


def mg(x):
    return abs(x[0]) + abs(x[1])


class ST:
    """Power series in time with Taylor-model coefficients. Lower case ascends, upper case descends in degree."""
    __slots__ = ("c", "m", "r", "C", "M", "R")

    def __init__(self):
        self.c, self.m, self.r, self.C, self.M, self.R = [], [], [], [], [], []

    def push(self, x):
        a, b, r = x
        m = abs(a) + abs(b)
        if m >= LIM:
            raise Fail("no-carry invariant: packed coefficient too large")
        p = a + (b << BB)
        self.c.append(p); self.m.append(m); self.r.append(r)
        self.C.insert(0, p); self.M.insert(0, m + r); self.R.insert(0, r)


class SB:
    """Power series in time with ball coefficients (c, r)."""
    __slots__ = ("c", "m", "r", "C", "M", "R")

    def __init__(self):
        self.c, self.m, self.r, self.C, self.M, self.R = [], [], [], [], [], []

    def push(self, x):
        c, r = x
        m = abs(c)
        self.c.append(c); self.m.append(m); self.r.append(r)
        self.C.insert(0, c); self.M.insert(0, m + r); self.R.insert(0, r)


def cv(a, b):
    """Newest coefficient of the product of two series: centre and radius at scale 2^-2P (packed centre for ST). If b starts at a
    higher degree, map stops at the shorter list and the omitted products are exactly zero (see pw below)."""
    return sum(map(mul, a.c, b.C)), sum(map(mul, a.m, b.R)) + sum(map(mul, a.r, b.M))


def crt(a, b):
    return fin(*cv(a, b))


def crb(a, b):
    C, R = cv(a, b)
    return (C + HALF) >> P, (R >> P) + 2


def rates_tm(u, K, tab):
    """Taylor models of g_0..g_K at u0(t) = a + b t +- r. The expansion in u0 - a is g_k + (k+1) g_{k+1} (u0-a)/16 plus the second-order
    Lagrange term C(k+2,2) g_{k+2}(xi) ((u0-a)/16)^2; g_k(a) itself comes from the polynomial of the cell of a."""
    JS = tab.JS
    need(0 <= K < tab.KM, "rates_tm: order")
    a, b, r = u
    w = abs(b) + r
    i0, i1 = cell(a - w), cell(a + w)
    need(0 <= i0 and i1 < len(tab.G), "rates_tm: voltage outside the table")
    i = cell(a)
    d = a - (ULO * ONE + i * CW + CW // 2)                 # |d| <= 1/4 mV, so |d/16| <= 1/64
    pw = [ONE]
    for _ in range(JS):
        pw.append((pw[-1] * d) >> (P + 4))                 # each power is off by less than 2 units
    dm = (abs(d) >> 4) + 1
    rem = dm
    for _ in range(JS):
        rem = (rem * dm >> P) + 1                          # >= |d/16|^(JS+1)
    w2 = (w * w >> (P + 8)) + 1                            # >= ((|b|+r)/16)^2
    ths = tab.H[i0:i1 + 1]
    out = []
    for f in range(6):
        tf, hi = tab.G[i][f], tab.H[i][f]
        v, e = [], []
        for k in range(K + 2):
            q, e0 = tf[k]
            v.append(sum(map(mul, q, pw)) >> P)
            e.append(e0 + 2 * JS + 8 + (comb(k + JS + 1, JS + 1) * hi[k + JS + 1][2] * rem >> P) + (sum(map(abs, q)) >> (P - 4)))
        o = []
        for k in range(K + 1):
            s = (k + 1) * v[k + 1]
            es = (k + 1) * e[k + 1]
            h2 = max([x[f][k + 2][2] for x in ths])
            c = (v[k], s * b >> (P + 4), e[k] + (((abs(s) + es) * r + es * abs(b)) >> (P + 4)) + (comb(k + 2, 2) * h2 * w2 >> P) + 3)
            if abs(c[0]) + abs(c[1]) >= LIM:
                raise Fail("no-carry invariant: rate coefficient too large")
            o.append(c)
        out.append(o)
    return out


def rates_ball(u, K, tab):
    """Enclosures of g_0..g_K on the ball u: centred form on narrow balls, union over the cells on wide ones."""
    JS = tab.JS
    need(0 <= K <= tab.KM, "rates_ball: order")
    c, r = u
    i0, i1 = cell(c - r), cell(c + r)
    need(0 <= i0 and i1 < len(tab.G), "rates_ball: voltage outside the table")
    ths = tab.H[i0:i1 + 1]
    if i1 - i0 > 2:
        return [[lohi(min([x[f][k][0] for x in ths]), max([x[f][k][1] for x in ths])) for k in range(K + 1)] for f in range(6)]
    i = cell(c)
    d = c - (ULO * ONE + i * CW + CW // 2)
    pw = [ONE]
    for _ in range(JS):
        pw.append((pw[-1] * d) >> (P + 4))
    dm = (abs(d) >> 4) + 1
    rem = dm
    for _ in range(JS):
        rem = (rem * dm >> P) + 1
    out = []
    for f in range(6):
        tf, hi = tab.G[i][f], tab.H[i][f]
        o = []
        for k in range(K + 1):
            q, e = tf[k]
            e += 2 * JS + 8 + (comb(k + JS + 1, JS + 1) * hi[k + JS + 1][2] * rem >> P) + (sum(map(abs, q)) >> (P - 4))
            e += ((k + 1) * r * max([x[f][k + 1][2] for x in ths]) >> (P + 4)) + 1
            o.append((sum(map(mul, q, pw)) >> P, e))
        out.append(o)
    return out


def series_tm(x, cols, J, h, force, N, tab):
    """Taylor coefficients in normalized time (h^k included) of the state x = [u, m, n, h] and of the solutions cols of the linear
    variational equation. If force is true, column 0 is the derivative with respect to J. h is the step as a Taylor model."""
    need(1 <= N <= MAXDEG, "series_tm: order")
    need(mg(J) < LIM, "no-carry invariant: current")       # J enters the packed voltage sum directly
    g = rates_tm(x[0], N + 1 if cols else N, tab)
    gc = [[pk(c) for c in f[1:]] for f in g]
    gm = [[mg(c) for c in f[1:]] for f in g]
    gr = [[c[2] for c in f[1:]] for f in g]
    if cols:                                               # coefficients of 16 dg/du
        dc, dm, dr = [[[i * c for i, c in enumerate(f, 1)][1:] for f in q] for q in (gc, gm, gr)]
    u, m, n, hh, us, ub, m2, m2h, m3, g1, n2, n3, n4, an, sn, am, sm, ah, sh = [ST() for _ in range(19)]
    Juu, Jum, Jun, Juh, Jmu, Jnu, Jhu, dan, dsn, dam, dsm, dah, dsh = [ST() for _ in range(13)]
    # pw[i] = d^i, d = (u - u0)/16. d has no term of degree 0, so d^i starts at degree i: pw[i] holds the degrees i.. for i >= 2, and
    # pw[1] holds the degrees 0.. with an explicit zero. In pw[1]*pw[i-1] the omitted products are exactly zero.
    pw = [ST() for _ in range(N + 1)]
    X, Y = [x], [cols]
    W = [[ST() for _ in range(4)] for _ in cols]
    h0, h1, hr = h
    hm = abs(h0) + abs(h1)

    def byh(T, R, k):
        """(T, R) at scale 2^-2P, times h/(k+1), as a Taylor model at scale 2^-P."""
        a, b, r = fin(T, R)
        q = (k + 1) << P
        c2 = b * h1
        return (a * h0 + (c2 >> 1)) // q, (a * h1 + b * h0) // q, (r * (hm + hr) + (abs(a) + abs(b)) * hr + (abs(c2) >> 1)) // q + 5

    for k in range(N):
        uk, mk, nk, hk = X[k]
        u.push(uk); m.push(mk); n.push(nk); hh.push(hk)
        if k == 0:
            us.push((uk[0] - 115 * ONE, uk[1], uk[2])); ub.push((uk[0] + 12 * ONE, uk[1], uk[2]))
            row = []
            pw[1].push((0, 0, 0))
        else:
            us.push(uk); ub.push(uk)
            dk = (uk[0] >> 4, uk[1] >> 4, (uk[2] >> 4) + 3)
            pw[1].push(dk)
            row = [dk]
            for i in range(2, k + 1):
                v = crt(pw[1], pw[i - 1])
                pw[i].push(v); row.append(v)
        rc = [pk(a) for a in row]; rr = [a[2] for a in row]; rm = [mg(a) + a[2] for a in row]
        for f, s in enumerate((an, sn, am, sm, ah, sh)):
            s.push(g[f][0] if k == 0 else fin(sum(map(mul, gc[f], rc)), sum(map(mul, gm[f], rr)) + sum(map(mul, gr[f], rm))))
        m2.push(crt(m, m)); m3.push(crt(m2, m)); g1.push(crt(m3, hh))
        n2.push(crt(n, n)); n3.push(crt(n2, n)); n4.push(crt(n2, n2))
        a1, a2, t1, t2, t3 = cv(g1, us), cv(n4, ub), cv(sm, m), cv(sn, n), cv(sh, hh)
        cu = -120 * a1[0] - 36 * a2[0] - (((3 * uk[0] << P) // 10) + (((3 * uk[1] << P) // 10) << BB))
        ru = 120 * a1[1] + 36 * a2[1] + (3 * uk[2] << P) // 10 + 3
        if k == 0:
            cu += ((J[0] + C03[0]) << P) + (J[1] << (P + BB))
            ru += (J[2] + C03[1]) << P
        Xk = [byh(cu, ru, k)]
        for s, t in ((am, t1), (an, t2), (ah, t3)):
            Xk.append(byh((s.c[k] << P) - t[0], (s.r[k] << P) + t[1], k))
        X.append(Xk)
        if not cols:
            continue
        for f, s in enumerate((dan, dsn, dam, dsm, dah, dsh)):
            a, b, r = g[f][1] if k == 0 else fin(sum(map(mul, dc[f], rc)), sum(map(mul, dm[f], rr)) + sum(map(mul, dr[f], rm)))
            s.push((a >> 4, b >> 4, (r >> 4) + 3))
        m2h.push(crt(m2, hh))
        a, b, _ = split(-120 * g1.c[k] - 36 * n4.c[k])
        Juu.push((a - (3 * ONE // 10 if k == 0 else 0), b, 120 * g1.r[k] + 36 * n4.r[k] + 1))
        a = crt(m2h, us); Jum.push((-360 * a[0], -360 * a[1], 360 * a[2]))
        a = crt(n3, ub); Jun.push((-144 * a[0], -144 * a[1], 144 * a[2]))
        a = crt(m3, us); Juh.push((-120 * a[0], -120 * a[1], 120 * a[2]))
        for s, al, si, z in ((Jmu, dam, dsm, m), (Jnu, dan, dsn, n), (Jhu, dah, dsh, hh)):
            T, R = cv(si, z)
            s.push(fin((al.c[k] << P) - T, (al.r[k] << P) + R))
        Yk = []
        for j, (wu, wm, wn, wh) in enumerate(W):
            y = Y[k][j]
            wu.push(y[0]); wm.push(y[1]); wn.push(y[2]); wh.push(y[3])
            a, b, c, d = cv(Juu, wu), cv(Jum, wm), cv(Jun, wn), cv(Juh, wh)
            T, R = a[0] + b[0] + c[0] + d[0], a[1] + b[1] + c[1] + d[1]
            if k == 0 and force and j == 0:
                T += ONE << P
            o = [byh(T, R, k)]
            for s, si, z in ((Jmu, sm, wm), (Jnu, sn, wn), (Jhu, sh, wh)):
                a, b = cv(s, wu), cv(si, z)
                o.append(byh(a[0] - b[0], a[1] + b[1], k))
            Yk.append(o)
        Y.append(Yk)
    return X, Y


def series_ball(x, cols, J, h, force, N, tab):
    """The same recurrences with ball coefficients; used on the a priori enclosures W."""
    need(1 <= N <= MAXDEG, "series_ball: order")
    g = rates_ball(x[0], N + 1 if cols else N, tab)
    gc = [[c for c, r in f[1:]] for f in g]
    gm = [[abs(c) for c, r in f[1:]] for f in g]
    gr = [[r for c, r in f[1:]] for f in g]
    if cols:
        dc, dm, dr = [[[i * c for i, c in enumerate(f, 1)][1:] for f in q] for q in (gc, gm, gr)]
    u, m, n, hh, us, ub, m2, m2h, m3, g1, n2, n3, n4, an, sn, am, sm, ah, sh = [SB() for _ in range(19)]
    Juu, Jum, Jun, Juh, Jmu, Jnu, Jhu, dan, dsn, dam, dsm, dah, dsh = [SB() for _ in range(13)]
    pw = [SB() for _ in range(N + 1)]
    X, Y = [x], [cols]
    W = [[SB() for _ in range(4)] for _ in cols]
    hc, hr = h
    hm = abs(hc) + hr

    def byh(c, r, k):
        q = (k + 1) << (2 * P)
        return (c * hc) // q, (r * hm + abs(c) * hr) // q + 2

    for k in range(N):
        uk, mk, nk, hk = X[k]
        u.push(uk); m.push(mk); n.push(nk); hh.push(hk)
        if k == 0:
            us.push((uk[0] - 115 * ONE, uk[1])); ub.push((uk[0] + 12 * ONE, uk[1]))
            row = []
            pw[1].push(Z)
        else:
            us.push(uk); ub.push(uk)
            dk = (uk[0] >> 4, (uk[1] >> 4) + 2)
            pw[1].push(dk)
            row = [dk]
            for i in range(2, k + 1):
                v = crb(pw[1], pw[i - 1])
                pw[i].push(v); row.append(v)
        rc = [a for a, _ in row]; rr = [b for _, b in row]; rm = [abs(a) + b for a, b in row]
        for f, s in enumerate((an, sn, am, sm, ah, sh)):
            s.push(g[f][0] if k == 0 else ((sum(map(mul, gc[f], rc)) + HALF) >> P, (sum(map(mul, gm[f], rr)) + sum(map(mul, gr[f], rm)) >> P) + 2))
        m2.push(crb(m, m)); m3.push(crb(m2, m)); g1.push(crb(m3, hh))
        n2.push(crb(n, n)); n3.push(crb(n2, n)); n4.push(crb(n2, n2))
        a1, a2, t1, t2, t3 = cv(g1, us), cv(n4, ub), cv(sm, m), cv(sn, n), cv(sh, hh)
        cu = -120 * a1[0] - 36 * a2[0] - (3 * uk[0] << P) // 10
        ru = 120 * a1[1] + 36 * a2[1] + (3 * uk[1] << P) // 10 + 2
        if k == 0:
            cu += (J[0] + C03[0]) << P
            ru += (J[1] + C03[1]) << P
        Xk = [byh(cu, ru, k)]
        for s, t in ((am, t1), (an, t2), (ah, t3)):
            Xk.append(byh((s.c[k] << P) - t[0], (s.r[k] << P) + t[1], k))
        X.append(Xk)
        if not cols:
            continue
        for f, s in enumerate((dan, dsn, dam, dsm, dah, dsh)):
            if k == 0:
                a, b = g[f][1]
            else:
                a, b = (sum(map(mul, dc[f], rc)) + HALF) >> P, (sum(map(mul, dm[f], rr)) + sum(map(mul, dr[f], rm)) >> P) + 2
            s.push((a >> 4, (b >> 4) + 2))
        m2h.push(crb(m2, hh))
        Juu.push((-120 * g1.c[k] - 36 * n4.c[k] - (3 * ONE // 10 if k == 0 else 0), 120 * g1.r[k] + 36 * n4.r[k] + 1))
        a = crb(m2h, us); Jum.push((-360 * a[0], 360 * a[1]))
        a = crb(n3, ub); Jun.push((-144 * a[0], 144 * a[1]))
        a = crb(m3, us); Juh.push((-120 * a[0], 120 * a[1]))
        for s, al, si, z in ((Jmu, dam, dsm, m), (Jnu, dan, dsn, n), (Jhu, dah, dsh, hh)):
            a = crb(si, z)
            s.push((al.c[k] - a[0], al.r[k] + a[1]))
        Yk = []
        for j, (wu, wm, wn, wh) in enumerate(W):
            y = Y[k][j]
            wu.push(y[0]); wm.push(y[1]); wn.push(y[2]); wh.push(y[3])
            a, b, c, d = cv(Juu, wu), cv(Jum, wm), cv(Jun, wn), cv(Juh, wh)
            C, R = a[0] + b[0] + c[0] + d[0], a[1] + b[1] + c[1] + d[1]
            if k == 0 and force and j == 0:
                C += ONE << P
            o = [byh(C, R, k)]
            for s, si, z in ((Jmu, sm, wm), (Jnu, sn, wn), (Jhu, sh, wh)):
                a, b = cv(s, wu), cv(si, z)
                o.append(byh(a[0] - b[0], a[1] + b[1], k))
            Yk.append(o)
        Y.append(Yk)
    return X, Y


def ball(q):
    """Range of a Taylor model over t in [-1,1]."""
    return q[0], abs(q[1]) + q[2]


def step(x, cols, J, h, force, p, tab):
    """One microstep for the state and the variational columns, for all t in [-1,1]. Returns the Taylor models at the end of the step and
    the tube: the a priori enclosure W of the state and h*u' on W. See (2) in the header for the enclosure argument."""
    X, Y = series_tm(x, cols, J, h, force, p, tab)

    def wide(q, floor):
        """Range over normalized time [0,1] and t in [-1,1], widened on both sides by e > 0."""
        a, b, r = q[0]
        w = abs(b) + r
        lo, hi = a - w, a + w
        for a, b, r in q[1:]:
            w = abs(b) + r
            if a < w:
                lo += a - w
            if a + w > 0:
                hi += a + w
        e = ((hi - lo) >> 5) + floor
        return lohi(lo - e, hi + e), e
    wx = [wide([Xk[v] for Xk in X], ONE >> (12 if v == 0 else 18)) for v in range(4)]
    wy = [[wide([Yk[j][v] for Yk in Y], ONE >> (6 if v == 0 else 12)) for v in range(4)] for j in range(len(cols))]
    XW, YW = series_ball([a for a, _ in wx], [[a for a, _ in c] for c in wy], ball(J), ball(h), force, p + 1, tab)
    for v in range(4):
        need(mag(XW[p + 1][v]) < wx[v][1], "a priori enclosure failed (state %d)" % v)
        for j in range(len(cols)):
            need(mag(YW[p + 1][j][v]) < wy[j][v][1], "a priori enclosure failed (variational column)")

    def end(L, w):
        return sum([q[0] for q in L]) + w[0], sum([q[1] for q in L]), sum([q[2] for q in L]) + w[1]
    return ([end([Xk[v] for Xk in X], XW[p + 1][v]) for v in range(4)],
            [[end([Yk[j][v] for Yk in Y], YW[p + 1][j][v]) for v in range(4)] for j in range(len(cols))], ([a for a, _ in wx], XW[1][0]))


# ======================================================================
# 6. One patch: uniform contraction for all t in [-1, 1]
# ======================================================================
QR = 40                      # binary digits of the preconditioner R
QG = 40                      # binary digits of the stored bounds of |I - R DF|
QB = 60                      # working digits while R is constructed


def approx_inverse_tm(D, fe, hchart):
    """Approximate inverse (scale 2^-QB) of the midpoint matrix of DF: forward substitution and a 4 x 4 closure. Any R is admissible."""
    M = len(D)
    sh, U = P - QB, 1 << QB
    b0 = 1 if hchart else 0
    As = [[[cs[b0 + j][v][0] >> sh for j in range(len(cs) - b0)] for v in range(4)] for cs in D]
    if hchart:
        As[0] = [r[:2] for r in As[0]]

    def mm(A, B):
        cb = list(zip(*B, strict=True))
        return [[sum(map(mul, r, c)) >> QB for c in cb] for r in A]
    if hchart:                                             # X_j = H_j p - (contributions of the residuals), p = (arc-0 unknowns, last time)
        cJ = [[cs[0][v][0] >> sh for v in range(4)] for cs in D]
        H = [None, [[r[0], r[1], cJ[0][v], 0] for v, r in enumerate(As[0])]]
    else:
        H = [None, [r + [0] for r in As[0]]]
    for j in range(1, M):
        G = mm(As[j], H[j])
        if hchart:
            for v in range(4):
                G[v][2] += cJ[j][v]
        H.append(G)
    Cl = [r[:] for r in H[M]]
    for v in range(4):
        Cl[v][3] += fe[v][0] >> sh
    for v in range(1, 3 if hchart else 4):
        Cl[v][v - 1] -= U
    aug = [Cl[a] + [U if a == b else 0 for b in range(4)] for a in range(4)]
    for a in range(4):
        pv = max(range(a, 4), key=lambda t: abs(aug[t][a]))
        aug[a], aug[pv] = aug[pv], aug[a]
        d = aug[a][a]
        need(d != 0, "zero pivot while constructing the preconditioner")
        aug[a] = [(e << QB) // d for e in aug[a]]
        for t in range(4):
            if t != a:
                f = aug[t][a]
                aug[t] = [e - (f * g >> QB) for e, g in zip(aug[t], aug[a], strict=True)]
    Ci = [r[4:] for r in aug]
    Id = [[U if a == b else 0 for b in range(4)] for a in range(4)]
    allK = []
    for i in range(M):
        L = {i + 1: Id}
        for j in range(i + 1, M):
            L[j + 1] = mm(As[j], L[j])
        allK.append(L)
    ps = [mm(Ci, L[M]) for L in allK]
    rows = [[] for _ in range(4 * M)]
    for i in range(M):
        for a in range(3):
            rows[a] += ps[i][a]
        rows[4 * M - 1] += ps[i][3]
        for j in range(1, M):
            B = mm(H[j], ps[i])
            if j > i:
                B = [[x - y for x, y in zip(r, s, strict=True)] for r, s in zip(B, allK[i][j], strict=True)]
            for v in range(4):
                rows[4 * j - 1 + v] += B[v]
    need(all(len(r) == 4 * M for r in rows), "preconditioner: shape")
    return rows


def patch(Q):
    """Verify one patch. For t in [-1,1] the predictor consists of the nodes y_i(t) = y0[i] + t y1[i] (node 0 has u = 20), the arc times
    T_i(t) = T0[i] + t T1[i] and the current J(t) = J0 + t J1, all of them exact dyadic numbers.

    Unknowns (N = 4M). h0-chart: m, n at node 0 and J; h0(t) is the parameter. J-chart: m, n, h at node 0; J(t) is the parameter.
    Then the nodes 1..M-1 (four components each) and the time of the last arc. Equations (4M): S_i(y_i, J, T_i) = y_{i+1} for i < M-1
    and S_{M-1}(y_{M-1}, J, Theta) = (20, m, n, h) of node 0. A zero is a periodic orbit of period T_0 + ... + T_{M-2} + Theta.

    (i) The predictor itself is transported: F(zhat(t)) = Fa + Fb t +- Fr. (ii) The variational columns are transported over the whole box
    zhat(t) + [-r, r]; at each node the state is rebuilt as (i) + |columns| r (mean value theorem). (iii) The test
        |R Fa| + |R Fb| + |R| Fr + |I - R DF| r < r      (componentwise)
    makes z -> z - R F(z) a contraction of the box into its interior, uniformly in t: for each t there is exactly one zero in the
    box, DF is invertible there, and the zeros form a C^1 curve. By compactness the same holds for t slightly outside [-1,1]."""
    M, hch, y0, y1, T0, T1, sub, p, pt, tab, r = Q.M, Q.chart == "h", Q.y0, Q.y1, Q.T0, Q.T1, Q.sub, Q.p, Q.pt, Q.tab, Q.r
    N = 4 * M
    need(3 <= M <= 128 and len(y0) == len(y1) == len(T0) == len(T1) == len(sub) == M and len(r) == N, "patch: dimensions")
    need(all(len(a) == 4 for a in y0 + y1) and all(is_int(s) and s >= 1 for s in sub) and all(x > 0 for x in r), "patch: data")
    need(y0[0][0] == 20 * ONE and y1[0][0] == 0, "patch: node 0 must lie on u = 20")
    need(all(a > abs(b) for a, b in zip(T0, T1, strict=True)) and T0[-1] - abs(T1[-1]) > r[N - 1], "patch: arc times must be positive")
    n0 = 2 if hch else 3                                   # free gates at node 0
    rJ = r[2] if hch else 0
    rT = r[N - 1]
    Jt, JB = (Q.J0, Q.J1, 0), (Q.J0, Q.J1, rJ)
    # (i) the predictor
    thin, Fa, Fb, Fr = [], [], [], []
    for i in range(M):
        x = [(y0[i][v], y1[i][v], 0) for v in range(4)]
        h = (T0[i] // sub[i], T1[i] // sub[i], 2)
        L = []
        for _ in range(sub[i]):
            x, _, _ = step(x, [], Jt, h, False, pt, tab)
            L.append(x)
        thin.append(L)
        a, b = (y0[i + 1], y1[i + 1]) if i < M - 1 else (y0[0], y1[0])
        for v in range(4):
            Fa.append(x[v][0] - a[v]); Fb.append(x[v][1] - b[v]); Fr.append(x[v][2])
    # (ii) the box
    D, ends, full = [], [], []
    cnt, bad = 0, None
    gate = [ONE, 0]
    umax = -ONE << 10
    for i in range(M):
        ry = [0] + r[:n0] + [0] * (3 - n0) if i == 0 else r[4 * i - 1:4 * i + 3]
        vs = range(1, 4) if i == 0 else range(4)           # arc 0: all three gates, the h column serves the return derivative
        x = [(y0[i][v], y1[i][v], ry[v]) for v in range(4)]
        cols = [[(0, 0, 0)] * 4] + [[(ONE if a == v else 0, 0, 0) for a in range(4)] for v in vs]
        rad = [rJ] + [ry[v] for v in vs]
        last = i == M - 1
        h = (T0[i] // sub[i], T1[i] // sub[i], 2 + (rT // sub[i] + 1 if last else 0))
        for s in range(sub[i]):
            nx, cols, (W, du) = step(x, cols, JB, h, True, p, tab)
            if not last:
                # along the last arc the time is an unknown too, so there the direct enclosure nx is kept
                nx = [(a, b, e + sum([((mg(c[v]) + c[v][2]) * q >> P) + 1 for c, q in zip(cols, rad, strict=True)]))
                      for v, (a, b, e) in enumerate(thin[i][s])]
            for v in (1, 2, 3):
                gate[0], gate[1] = min(gate[0], lo_(W[v])), max(gate[1], hi_(W[v]))
            umax = max(umax, hi_(W[0]))
            # exclude upward crossings (u = 20, u' > 0) other than the base point and the arrival; contraction() rejects the patch if bad is set
            if cnt == 0 or (last and s == sub[i] - 1):
                if not lo_(du) > 0:
                    bad = "cannot show u' > 0 at departure or arrival"
            else:
                lo0, hi1 = lo_(ball(x[0])), hi_(ball(nx[0]))
                if not (lo_(W[0]) > 20 * ONE or hi_(W[0]) < 20 * ONE or hi_(du) < 0 or (lo_(du) > 0 and (lo0 > 20 * ONE or hi1 < 20 * ONE))):
                    bad = "cannot exclude an intermediate upward crossing (microstep %d)" % cnt
            cnt += 1
            x = nx
        full.append(cols); D.append(cols if hch else cols[1:]); ends.append(x)
        if last:
            fe = series_tm(x, [], JB, (ONE, 0, 0), False, 1, tab)[0][1]     # vector field at the end = dS/dTheta
    need(gate[0] > 0 and gate[1] < ONE, "gate variables not inside (0,1)")
    # (iii) the contraction test
    R = [[e >> (QB - QR) for e in row] for row in approx_inverse_tm(D, fe, hch)]
    rmax = max(max(map(abs, row)) for row in R)
    need(rmax < 1 << 100, "preconditioner too large for the no-carry invariant")     # 2^9 terms: 2^(100+P+LB+9) < X/2
    b0 = 1 if hch else 0
    blk = []
    for i, cs in enumerate(D):
        need(all(mg(e) < LIM for c in cs for e in c), "no-carry invariant: variational columns")
        blk.append([([pk(e) for e in c], [e[2] for e in c]) for c in (cs[:b0 + n0] if i == 0 else cs)])
    fep, fer = [pk(e) for e in fe], [e[2] for e in fe]
    need(all(mg(e) < LIM for e in fe), "no-carry invariant: end velocity")
    G, Ya, Yb, Yr, Er = [], [], [], [], []
    sG = P + QR - QG
    for a in range(N):
        row = R[a]
        ab = list(map(abs, row))
        g = [0] * N
        TJ = EJ = 0
        for i in range(M):
            k = 4 * i
            ra, rb = row[k:k + 4], ab[k:k + 4]
            base = 0 if i == 0 else k - 1
            for j, (pc, rc) in enumerate(blk[i]):
                T, E = sum(map(mul, ra, pc)), sum(map(mul, rb, rc))
                if hch and j == 0:
                    TJ += T; EJ += E
                    continue
                b = base + j - b0
                T -= (row[k - 4 + j - b0] if i else row[N - 4 + 1 + j - b0]) << P     # the -I part of DF
                if a == b:
                    T -= ONE << QR
                c0 = ((T + HB) & MASK) - HB
                g[b] = (abs(c0) + abs((T - c0) >> BB) + E >> sG) + 1
        if hch:                                            # the J column: at most 2^7 blocks, still below X/2
            T = TJ - (ONE << QR if a == 2 else 0)
            c0 = ((T + HB) & MASK) - HB
            g[2] = (abs(c0) + abs((T - c0) >> BB) + EJ >> sG) + 1
        T, E = sum(map(mul, row[N - 4:], fep)), sum(map(mul, ab[N - 4:], fer))
        if a == N - 1:
            T -= ONE << QR
        c0 = ((T + HB) & MASK) - HB
        g[N - 1] = (abs(c0) + abs((T - c0) >> BB) + E >> sG) + 1
        G.append(g)
        Ya.append(sum(map(mul, row, Fa)) >> QR); Yb.append(sum(map(mul, row, Fb)) >> QR)
        Yr.append((sum(map(mul, ab, Fr)) >> QR) + 3)       # includes the two floors
        Er.append((sum(map(mul, g, r)) >> QG) + 1)
    o = SimpleNamespace(full=full, Q=Q, M=M, N=N, hch=hch, n0=n0, D=D, fe=fe, R=R, G=G, Ya=Ya, Yb=Yb, Yr=Yr, Er=Er, r=r, F=(Fa, Fb, Fr), ends=ends, gate=gate,
                        steps=cnt, rJ=rJ, umax=umax, bad=bad)
    o.sup = [abs(x) + abs(y) + z + e for x, y, z, e in zip(Ya, Yb, Yr, Er, strict=True)]
    o.ok = all(x < y for x, y in zip(o.sup, r, strict=True))
    o.Tlo = sum(T0) - sum(map(abs, T1)) - rT
    o.Thi = sum(T0) + sum(map(abs, T1)) + rT
    return o


def contraction(o):
    """Both conditions of a valid patch: the contraction test and the first return property. Returns the largest ratio as a pair."""
    need(o.ok, "contraction test failed")
    need(o.bad is None, o.bad)
    return largest(zip(o.sup, o.r, strict=True))


def refine(o, Y, n=6):
    """Componentwise bound of |z*(t) - zhat(t)| where Y bounds |R F(zhat(t))|: the deviation x satisfies |x| <= Y + G |x|, and the first
    bound is the box itself."""
    v = o.sup
    for _ in range(n):
        v = [min(b, y + (sum(map(mul, g, v)) >> QG) + 1) for b, y, g in zip(v, Y, o.G, strict=True)]
    return v


def endpoint(o, s, tight=False):
    """The zero at t = s, s = +1 or -1. v bounds its deviation from the predictor. The values y (gates at node 0), J and T (total period) use one
    more step: z* = zhat - R F(zhat) + (I - R DF)(z* - zhat). With tight the residual is evaluated again at t = s alone; otherwise the bound
    for all t is used, whose radius contains the t^2 terms of the whole patch."""
    Q = o.Q
    if tight:
        F = residual_at(Q, (s * ONE, 0))
        fc, fr = [x[0] for x in F], [x[1] for x in F]
        c = [sum(map(mul, row, fc)) >> QR for row in o.R]
        yr = [(sum(map(mul, map(abs, row), fr)) >> QR) + 2 for row in o.R]
    else:
        c, yr = [a + s * b for a, b in zip(o.Ya, o.Yb, strict=True)], o.Yr
    v = refine(o, [abs(a) + e for a, e in zip(c, yr, strict=True)], 30 if tight else 6)
    z = lambda a: (-c[a], yr[a] + (sum(map(mul, o.G[a], v)) >> QG) + 1)
    y = [iadd((Q.y0[0][1 + a] + s * Q.y1[0][1 + a], 0), z(a) if a < o.n0 else Z) for a in range(3)]
    J = iadd((Q.J0 + s * Q.J1, 0), z(2) if o.hch else Z)
    return SimpleNamespace(v=v, y=y, J=J, T=iadd((sum(Q.T0) + s * sum(Q.T1), 0), z(o.N - 1)))


def joined(left, right):
    """Adjacent patches share the keyframe at t = +1 (left) and t = -1 (right): same arcs, same predictor, same parameter, same chart.
    Returns the bound of the left zero after checking that it lies strictly inside the uniqueness box of the right patch."""
    a, b = left.Q, right.Q
    need(a.chart == b.chart and left.M == right.M, "join: different charts or meshes")
    plus = lambda p, q: [x + y for x, y in zip(p, q, strict=True)]
    minus = lambda p, q: [x - y for x, y in zip(p, q, strict=True)]
    need(all(plus(x, y) == minus(z, w) for x, y, z, w in zip(a.y0, a.y1, b.y0, b.y1, strict=True)) and plus(a.T0, a.T1) == minus(b.T0, b.T1)
         and a.J0 + a.J1 == b.J0 - b.J1, "join: the predictors differ at the common parameter")
    inside = lambda E: all(x < y for x, y in zip(E.v, right.r, strict=True))
    E = endpoint(left, 1)
    if not inside(E):
        E = endpoint(left, 1, True)
    need(inside(E), "join: the left zero is not inside the right uniqueness box")
    return E


# ======================================================================
# 7. Products of arc derivatives, Jury tests, slope of J, transport of an orbit into a patch
# ======================================================================
def tmul(A, B):
    """Product of two matrices of Taylor models (at most 6 terms per entry)."""
    need(all(len(row) == len(B) for row in A), "tmul: inner dimensions")
    need(all(mg(e) < LIM for X in (A, B) for r in X for e in r) and len(B) <= 6, "no-carry invariant: matrix product")
    bp = [[pk(e) for e in c] for c in zip(*B, strict=True)]
    br = [[e[2] for e in c] for c in zip(*B, strict=True)]
    bm = [[mg(e) + e[2] for e in c] for c in zip(*B, strict=True)]
    out = []
    for row in A:
        ap, ar, am = [pk(e) for e in row], [e[2] for e in row], [mg(e) for e in row]
        out.append([fin(sum(map(mul, ap, x)), sum(map(mul, am, y)) + sum(map(mul, ar, z))) for x, y, z in zip(bp, br, bm, strict=True)])
    return out


def chain(As, P, group=1, trace=False):
    """Enclosure of A_n(t) ... A_1(t) A_0(t) for matrices of Taylor models A_i = a_i + b_i t +- rho_i at scale 2^-P.

    X_i = X0_i + X1_i t is the rounded nominal product without its t^2 terms, and E_i is its error. Then E_{i+1} = a_{i+1} E_i + g with
        |g| <= |b| (|X1| + |E|) + rho (|X0| + |X1| + |E|) + (rounding of X0, X1: less than 1 unit each),
    so E_i = sum_j K_{i,j} g_j, where K_{i,j} = a_i ... a_{j+1}. Absolute values are taken after the signed products K are formed. The K are
    rounded down to 2^-P; since a K_j = K_j' + (less than 1 unit in every entry), the error sum_j sum_b g_j[b][c] 2^-P is added to the next g."""
    if group > 1:
        Gs = []
        for i in range(0, len(As), group):
            X = As[i]
            for Y in As[i + 1:i + group]:
                X = tmul(Y, X)
            Gs.append(X)
        As = Gs
    nc = len(As[0][0])
    X0 = [[e[0] for e in r] for r in As[0]]
    X1 = [[e[1] for e in r] for r in As[0]]
    e = [[e[2] for e in r] for r in As[0]]
    one = 1 << P
    ident = lambda n: [[one if a == b else 0 for b in range(n)] for a in range(n)]
    g = [e]
    Ks = [ident(len(X0))]
    tot = [sum([r[c] for r in e]) for c in range(nc)]
    model = lambda: [[(x, y, z) for x, y, z in zip(p, q, s, strict=True)] for p, q, s in zip(X0, X1, e, strict=True)]
    tr = [model()]
    for A in As[1:]:
        need(all(len(r) == len(X0) for r in A), "chain: dimensions")
        nr = len(A)
        a = [[x[0] for x in r] for r in A]
        b = [[x[1] for x in r] for r in A]
        ba = [[abs(x[1]) for x in r] for r in A]
        ar = [[x[2] for x in r] for r in A]
        c0, c1, ce = list(zip(*X0, strict=True)), list(zip(*X1, strict=True)), list(zip(*e, strict=True))
        a1 = [[abs(x) + y for x, y in zip(c, d, strict=True)] for c, d in zip(c1, ce, strict=True)]
        al = [[abs(x) + y for x, y in zip(c, d, strict=True)] for c, d in zip(c0, a1, strict=True)]
        new = [[(sum(map(mul, ba[i], a1[j])) + sum(map(mul, ar[i], al[j])) + tot[j] >> P) + 4 for j in range(nc)] for i in range(nr)]
        X1 = [[(sum(map(mul, a[i], c1[j])) + sum(map(mul, b[i], c0[j]))) >> P for j in range(nc)] for i in range(nr)]
        X0 = [[sum(map(mul, a[i], c0[j])) >> P for j in range(nc)] for i in range(nr)]
        Ks = [[[sum(map(mul, r, c)) >> P for c in zip(*K, strict=True)] for r in a] for K in Ks]
        Ks.append(ident(nr))
        g.append(new)
        tot = [t + sum([r[c] for r in new]) for c, t in enumerate(tot)]
        e = [[0] * nc for _ in range(nr)]
        for K, gg in zip(Ks, g, strict=True):
            gc = list(zip(*gg, strict=True))
            for i in range(nr):
                ka = list(map(abs, K[i]))
                ei = e[i]
                for j in range(nc):
                    ei[j] += sum(map(mul, ka, gc[j]))
        e = [[(x >> P) + 1 for x in r] for r in e]
        if trace:
            tr.append(model())
    return tr if trace else model()


PR4 = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def tadd(*L):
    return tuple(sum(x) for x in zip(*L, strict=True))


def tneg(x):
    return -x[0], -x[1], x[2]


def tprod(a, b):
    need(mg(a) < LIM and mg(b) < LIM, "no-carry invariant: product")
    return fin(pk(a) * pk(b), mg(a) * b[2] + a[2] * (mg(b) + b[2]))


def jury(o):
    """Strict lower bounds, valid at the zero for every t, of the quantities in the Jury conditions for the return derivative A:
        1 - c1 + c2 - d,   1 + c1 + c2 + d,   1 - d^2 - |c2 - c1 d|,       c1 = tr A, c2 = tr Lambda^2 A, d = det A.
    At a zero the arcs join, so the monodromy matrix is the product of the arc derivatives, and A is that product followed by the projection
    along the flow. Lambda^2 is a homomorphism, so the 2 x 2 minors are propagated as products of the 6 x 6 matrices of arc minors. This
    avoids the cancellation in (tr A)^2 - tr A^2. By Liouville's formula 0 < d <= exp(-0.3 T)."""
    b0 = 1 if o.hch else 0
    As = [[[cs[b0 + j][v] for j in range(len(cs) - b0)] for v in range(4)] for cs in o.D]
    L2 = []
    for i, A in enumerate(As):
        pc = [(0, 1), (0, 2), (1, 2)] if i == 0 else PR4
        L2.append([[tadd(tprod(A[a][c], A[b][d]), tneg(tprod(A[a][d], A[b][c]))) for c, d in pc] for a, b in PR4])
    S, S2 = chain(As, P, 4), chain(L2, P, 4)
    q = [ball(x) for x in o.fe]
    iu = inv(q[0])
    cf = []
    for v in range(1, 4):                                  # -f_g / f_u
        c = imul(q[v], iu)
        cf.append((-c[0], 0, c[1]))
    c1 = tadd(*[tadd(S[v][v - 1], tprod(cf[v - 1], S[0][v - 1])) for v in range(1, 4)])
    ix = {q_: k for k, q_ in enumerate(PR4)}
    c2 = (0, 0, 0)
    for k, (a, b) in enumerate([(1, 2), (1, 3), (2, 3)]):  # (A_a ^ A_b) with A_a = S_a + cf_a S_u
        c2 = tadd(c2, S2[ix[(a, b)]][k], tprod(cf[a - 1], S2[ix[(0, b)]][k]), tneg(tprod(cf[b - 1], S2[ix[(0, a)]][k])))
    dh = KP.q2hi(KP.exp_q(-3 * o.Tlo, 10 * ONE))
    need(0 < dh < ONE, "jury: bound of the determinant")
    low = lambda x: x[0] - abs(x[1]) - x[2]
    top = lambda x: mg(x) + x[2]
    return (ONE + low(tadd(c2, tneg(c1))) - dh, ONE + low(tadd(c1, c2)), ONE - (dh * dh >> P) - 1 - top(c2) - (dh * top(c1) >> P) - 1)


def slope(o):
    """Derivative of the zero with respect to t: z*' = zhat' - (R DF)^-1 R g, where g is the total derivative of F along the predictor with
    all coefficients enclosed over the box. With w >= |R g| the correction is bounded by the solution of x <= w + G x. Returns Taylor
    models of the derivatives of the first three unknowns."""
    Q, M, N, R = o.Q, o.M, o.N, o.R
    need(o.hch, "slope: h0-chart expected")
    ga, gb, gr = [], [], []
    for i, cs in enumerate(o.D):
        y1 = Q.y1[i]
        nx = Q.y1[i + 1] if i < M - 1 else Q.y1[0]
        f = series_tm(o.ends[i], [], (Q.J0, Q.J1, o.rJ), (ONE, 0, 0), False, 1, Q.tab)[0][1]
        w = [Q.J1] + (y1[1:] if i == 0 else y1)
        for v in range(4):
            L = [c[v] for c in cs] + [f[v]]
            wt = w + [Q.T1[i]]
            need(len(L) == len(wt), "slope: dimensions")
            ga.append((sum([e[0] * x for e, x in zip(L, wt)]) >> P) - nx[v]); gb.append(sum([e[1] * x for e, x in zip(L, wt)]) >> P)
            gr.append((sum([e[2] * abs(x) for e, x in zip(L, wt)]) >> P) + 3)
    ra, rb, rr = [], [], []
    for row in R:
        ra.append(sum(map(mul, row, ga)) >> QR); rb.append(sum(map(mul, row, gb)) >> QR)
        rr.append((sum(map(mul, map(abs, row), gr)) >> QR) + 3)
    w = [abs(a) + abs(b) + c for a, b, c in zip(ra, rb, rr, strict=True)]
    need(all(e < x for e, x in zip(o.Er, o.r, strict=True)), "slope: contraction")
    th = max((e << 64) // x + 1 for e, x in zip(o.Er, o.r, strict=True))     # G r <= th r
    need(th < 1 << 64, "slope: contraction factor")
    mu = max((a << 64) // x + 1 for a, x in zip(w, o.r, strict=True))        # w <= mu r, so x <= mu r / (1 - th)
    x = [(mu * b) // ((1 << 64) - th) + 1 for b in o.r]
    for _ in range(8):
        x = [min(c, a + (sum(map(mul, g, x)) >> QG) + 1) for a, g, c in zip(w, o.G, x, strict=True)]
    der = [Q.y1[0][1], Q.y1[0][2], Q.J1]
    # (R DF)^-1 R g = R g + (I - R DF) (R DF)^-1 R g
    return [(der[a] - ra[a], -rb[a], rr[a] + (sum(map(mul, o.G[a], x)) >> QG) + 1) for a in range(3)]


def at(q, t):
    """Value of the Taylor model q at the ball t (scale 2^-P), |t| <= 1."""
    return q[0] + (q[1] * t[0] >> P), (abs(q[1]) * t[1] >> P) + q[2] + 2


def residual_at(Q, t):
    """F(zhat(t)) for the parameters t in a small ball, as balls. The predictor is transported again for this narrow parameter range with order 16
    and halved microsteps."""
    pt, tab = 16, table(17, 8)
    M = Q.M
    tm = lambda a, b: (lambda q: (q[0], 0, q[1]))(at((a, b, 0), t))
    J = tm(Q.J0, Q.J1)
    out = []
    for i in range(M):
        x = [tm(Q.y0[i][v], Q.y1[i][v]) for v in range(4)]
        T = at((Q.T0[i], Q.T1[i], 0), t)
        n = 2 * Q.sub[i]
        h = (T[0] // n, 0, T[1] // n + 2)
        for _ in range(n):
            x, _, _ = step(x, [], J, h, False, pt, tab)
        j = i + 1 if i < M - 1 else 0
        for v in range(4):
            out.append(isub(ball(x[v]), at((Q.y0[j][v], Q.y1[j][v], 0), t)))
    return out


def transport(o, y, J, T):
    """y = [m, n, h], J, T: enclosures of a periodic orbit through u = 20 (u' > 0), of its current and of its period. Shows that the points
    of this orbit at the node times of the patch, at the parameter of the orbit, all lie strictly inside the uniqueness box. They solve
    the shooting equations there, so the orbit is the one found by the patch. Returns the parameter t as a ball and the largest ratio
    deviation/radius over all unknowns of the patch, the base coordinates and the current included.

    The deviation from the predictor satisfies x_{i+1} = D_i x_i + q_i (J - J(t)) + F_i(t) as long as x_i stays in the box, where D_i, q_i are
    the enclosures of the arc derivatives over the box (mean value theorem)."""
    Q, M, N = o.Q, o.M, o.N
    c, w = (y[2], (Q.y0[0][3], Q.y1[0][3])) if o.hch else (J, (Q.J0, Q.J1))
    if w[1] == 0:
        need(c == (w[0], 0), "transport: parameter")
        t = Z
    else:
        need(w[1] > 0, "transport: orientation")
        t = (((c[0] - w[0]) << P) // w[1], (c[1] << P) // w[1] + 2)
    need(mag(t) < ONE, "transport: the parameter is outside the patch")
    dy = [isub(y[a], at((Q.y0[0][1 + a], Q.y1[0][1 + a], 0), t)) for a in range(o.n0)]
    dJ = isub(J, at((Q.J0, Q.J1, 0), t)) if o.hch else Z
    for a in range(o.n0):
        need(mag(dy[a]) < o.r[a], "transport: node 0 outside the uniqueness box")
    if o.hch:
        need(mag(dJ) < o.r[2], "transport: current outside the uniqueness box")
    b0 = 1 if o.hch else 0
    pt = lambda b: (b[0], 0, b[1])
    As = [[[pt(b)] for b in dy] + [[(ONE, 0, 0)]]]
    F = residual_at(Q, t)
    for i in range(M):
        cs = o.D[i]
        A = []
        for v in range(4):
            c = F[4 * i + v]
            if o.hch:
                c = iadd(c, imul(at(cs[0][v], t), dJ))
            A.append([pt(at(cs[b0 + j][v], t)) for j in range(o.n0 if i == 0 else 4)] + [pt(c)])
        A.append([(0, 0, 0)] * (len(A[0]) - 1) + [(ONE, 0, 0)])
        As.append(A)
    rat = [(mag(e), o.r[a]) for a, e in enumerate(dy)] + ([(mag(dJ), o.r[2])] if o.hch else [])
    tr = chain(As[:M], P, trace=True)                      # x_1, ..., x_{M-1}
    for i in range(1, M):
        for v in range(4):
            x, r = mg(tr[i][v][0]) + tr[i][v][0][2], o.r[4 * i - 1 + v]
            need(x < r, "transport: node outside the uniqueness box")
            rat.append((x, r))
    Th = T
    for i in range(M - 1):
        Th = isub(Th, at((Q.T0[i], Q.T1[i], 0), t))
    x = mag(isub(Th, at((Q.T0[-1], Q.T1[-1], 0), t)))
    need(x < o.r[N - 1], "transport: last arc time outside the uniqueness box")
    rat.append((x, o.r[N - 1]))
    need(len(rat) == N, "transport: every unknown must be compared")
    return t, largest(rat)


# ======================================================================
# 8. Pillar A: the augmented fold system (383 equations), and the second derivative of J on a window around the fold
# ======================================================================
K128 = kernel(128)
K192 = kernel(192)
ONE8 = K128.ONE


def start(node, first):
    """(y, v) with four components each. On arc 0, u = 20 and v_u = 0."""
    return ([20 * ONE8] + node[:3], [0] + node[3:]) if first else (node[:4], node[4:])


def fold_center(A):
    """Residual of the augmented shooting equations at the centre, with P = 192 and every microstep halved. Also the period of the centre."""
    K = K192
    up = K.P - 128
    res = []
    Jj = [(A.Jc, 0), K.Z]
    for i in range(A.M):
        n = A.nodes[i]
        y, v = ([20 * K.ONE] + n[:3], [0] + n[3:]) if i == 0 else (n[:4], n[4:])
        x = [[(y[a], 0), (v[a], 0)] for a in range(4)]
        st = [h for h in A.steps[i] for _ in (0, 1)]
        for s, hn in enumerate(st):
            S = K.Step(x, Jj, hn, A.hq + 1, A.p, K.ALG_C)
            if i == A.M - 1 and s == len(st) - 1:
                t, g, _ = K.project(S, Jj, K.ALG_C)
                n = A.nodes[0]
                res.append([(g[a][c][0] - n[3 * c + a], g[a][c][1]) for c in (0, 1) for a in range(3)])
                T = ((sum([2 * sum(a) for a in A.steps]) - hn) * K.ONE + t[0] * hn, t[1] * hn)      # scale 2^-(P+hq+1)
            else:
                x = S.end()
        if i < A.M - 1:
            n = A.nodes[i + 1]
            res.append([(x[a][c][0] - n[4 * c + a], x[a][c][1]) for c in (0, 1) for a in range(4)])
    return res, (T[0] >> (A.hq + 1), (T[1] >> (A.hq + 1)) + 2)


def fold_box(A):
    """First and mixed second derivatives of every arc map over the box X (P = 128), the crossing checks and the gate range.

    X is centred at the centre of fold_center rounded to 2^-128, and every radius is enlarged by one unit, so X contains the box with the
    certified radii around the 192-bit centre. The direction e of the jets is (v_i, J') with J' in [-r5, r5]: J' = 0 in the fold
    equations, and the nonzero values are needed for the window of fold_window."""
    K = K128
    ru, rg, rvu, rvg, rJ, rp = [r + 1 for r in A.rad]
    one, Z2 = (K.ONE, 0), K.Z
    Jj = [(A.J8, rJ), (0, rp)] + [Z2] * 4 + [one] + [Z2] * 5
    arcs, cnt, gate, usec = [], 0, [K.ONE, 0], 20 * K.ONE
    for i in range(A.M):
        y, v = start(A.nodes8[i], i == 0)
        x = []
        for a in range(4):
            ry = (0 if i == 0 else ru) if a == 0 else rg
            rv = (0 if i == 0 else rvu) if a == 0 else rvg
            x.append([(y[a], ry), (v[a], rv)] + [one if j == a else Z2 for j in range(5)] + [Z2] * 5)
        if i == A.M - 1:
            f = [c[0] for c in K.taylor(x, Jj, 1, 0, 1, K.ALG_B)[1]]         # vector field at node M-1 (unit step)
        for s, hn in enumerate(A.steps[i]):
            last = i == A.M - 1 and s == len(A.steps[i]) - 1
            st = K.Step(x, Jj, hn, A.hq, A.p_box, K.ALG_B)
            for a in (1, 2, 3):
                gate[0], gate[1] = min(gate[0], K.lo_(st.W[a][0])), max(gate[1], K.hi_(st.W[a][0]))
            ulo, uhi = K.lo_(st.W[0][0]), K.hi_(st.W[0][0])
            dlo, dhi = K.lo_(st.T1[0][0]), K.hi_(st.T1[0][0])
            if cnt == 0:
                need(dlo > 0, "u is not increasing on the first microstep")
            elif not last:
                x1 = st.end()
                need(ulo > usec or uhi < usec or dhi < 0 or (dlo > 0 and K.lo_(x[0][0]) > usec) or (dlo > 0 and K.hi_(x1[0][0]) < usec),
                     "cannot exclude an intermediate upward crossing (microstep %d)" % cnt)
            cnt += 1
            if last:
                _, g, tau = K.project(st, Jj, K.ALG_B)     # includes the checks u(0) < 20 < u(1), u' > 0
                A.tau = tau[2:7]                           # d(arrival time)/d(u, m, n, h, J) at node M-1, already in ms
                # the flow is autonomous, so moving the start along the field by dt shortens the arrival time by dt: tau . f = -1
                q = K.idot(A.tau[:4], f)
                need(abs(q[0] + K.ONE) <= q[1] < K.ONE >> 10, "arrival time derivative: tau . f = -1 not reproduced")
            else:
                x = st.end()
        g = g if i == A.M - 1 else x
        D1 = [[row[2 + j] for j in range(5)] for row in g]           # dS/d(u,m,n,h,J)
        D2 = [[row[7 + j] for j in range(5)] for row in g]           # D^2 S[(v,J'), .]
        if i == 0:
            D1, D2 = [r[1:] for r in D1], [r[1:] for r in D2]        # on arc 0 the initial voltage is fixed
        arcs.append((D1, D2))
    need(gate[0] > 0 and gate[1] < K.ONE, "gate variables not inside (0,1)")
    return arcs, cnt, gate


def approx_inverse(T, M):
    """Approximate inverse R (P = 128) of the midpoint matrix of DF, by forward substitution and a 7 x 7 closure. T[i]: X_{i+1} = T_i X_i +
    (J column). The unknowns of arc 0 are (m, n, h, J, v_m, v_n, v_h)."""
    P_, O_ = K128.P, K128.ONE

    def fx(A, B):
        cols = list(zip(*B, strict=True))
        need(all(len(r) == len(B) for r in A), "approx_inverse: matrix dimensions")
        return [[sum(map(mul, r, c)) >> P_ for c in cols] for r in A]
    n = [7] + [8] * (M - 1)
    off = [0]
    for q in n:
        off.append(off[-1] + q)
    Tm = [[[e[0] for e in r] for r in t] for t, _ in T]
    qm = [None if q is None else [e[0] for e in q] for _, q in T]
    H = [None, Tm[0]]
    for i in range(1, M):
        G = fx(Tm[i], H[i])
        for a in range(len(G)):
            G[a][3] += qm[i][a]
        H.append(G)
    C = [list(r) for r in H[M]] + [[0] * 6 + [O_]]
    for a, b in enumerate((0, 1, 2, 4, 5, 6)):
        C[a][b] -= O_
    aug = [C[a] + [O_ if a == b else 0 for b in range(7)] for a in range(7)]
    for a in range(7):
        pv = max(range(a, 7), key=lambda t: abs(aug[t][a]))
        aug[a], aug[pv] = aug[pv], aug[a]
        d = aug[a][a]
        need(d != 0, "zero pivot while constructing approximate inverse")
        aug[a] = [(e << P_) // d for e in aug[a]]
        for t in range(7):
            if t != a and aug[t][a]:
                f = aug[t][a]
                aug[t] = [e - ((f * g) >> P_) for e, g in zip(aug[t], aug[a], strict=True)]
    Ci = [r[7:] for r in aug]
    N = off[-1]
    R = [[0] * N for _ in range(N)]
    for i in range(M):
        if i == M - 1:
            X0, K = [r[:] for r in Ci], None
        else:
            K = [[-O_ if a == b else 0 for b in range(8)] for a in range(8)]
            Ks = [K]
            for j in range(i + 1, M):
                K = fx(Tm[j], K)
                Ks.append(K)
            X0 = fx([r[:6] for r in Ci], [[-e for e in r] for r in Ks[-1]])
        w = len(X0[0])
        for j in range(M):
            Xj = X0 if j == 0 else fx(H[j], X0)
            if K is not None and j > i:
                Xj = [[e + g for e, g in zip(r, s, strict=True)] for r, s in zip(Xj, Ks[j - i - 1], strict=True)]
            for a in range(n[j]):
                R[off[j] + a][8 * i:8 * i + w] = Xj[a]
    need(all(len(r) == N for r in R), "approx_inverse: shape of R")
    return R


def fold_newton(A, res, arcs):
    """Contraction test Y + E r < r for the 8M-1 augmented equations with the residual at 192 bits, and the refined componentwise bound
    (scale 2^-192) of the distance of the zero from the centre.

    E >= |I - R DF| is evaluated over the box X with the radii rad. The test is made for a box with radii r <= rad componentwise, so it
    is contained in X. Any positive r is admissible; its shape comes from a few steps of the power iteration r <- E r."""
    M, K = A.M, K128
    ru, rg, rvu, rvg, rJ, _ = A.rad
    Z2 = K.Z
    T = []
    for i, (D1, D2) in enumerate(arcs):
        nr, nk = 3 if i == M - 1 else 4, 4 if i == 0 else 5
        need(len(D1) == len(D2) == nr and all(len(r) == nk for r in D1 + D2), "fold_newton: arc block dimensions")
        if i == 0:
            T.append(([list(r) + [Z2] * 3 for r in D1] + [list(b) + list(a[:3]) for a, b in zip(D1, D2, strict=True)], None))
        else:
            T.append(([list(r[:4]) + [Z2] * 4 for r in D1] + [list(b[:4]) + list(a[:4]) for a, b in zip(D1, D2, strict=True)],
                      [r[4] for r in D1] + [r[4] for r in D2]))
    A.T = T
    R = approx_inverse(T, M)
    N = 8 * M - 1
    rv = [rg] * 3 + [rJ] + [rvg] * 3 + ([ru] + [rg] * 3 + [rvu] + [rvg] * 3) * (M - 1)
    F = [e for r in res for e in r] + [(A.nodes[0][5] - K192.ONE, 0)]
    need(len(F) == len(rv) == len(R) == N, "fold_newton: dimensions")
    fc, fr = [c for c, r in F], [r for c, r in F]
    colc = []                                              # sparse columns of DF: (first row, centres, radii)
    for j in range(M):
        t, _ = T[j]
        for b in range(len(t[0])):
            parts = [(8 * j, [t[a][b] for a in range(len(t))])]
            if j == 0 and b == 3:
                parts += [(8 * i, T[i][1]) for i in range(1, M)]
            if j == 0:
                if b != 3:
                    parts.append((8 * (M - 1) + (b if b < 3 else b - 1), [(-K.ONE, 0)]))
                if b == 6:
                    parts.append((8 * (M - 1) + 6, [(K.ONE, 0)]))
            else:
                parts.append((8 * (j - 1) + b, [(-K.ONE, 0)]))
            need(all(o + len(v) <= N for o, v in parts), "fold_newton: row range of DF")
            colc.append([(o, [e[0] for e in v], [e[1] for e in v]) for o, v in parts])
    need(len(colc) == N, "fold_newton: number of columns")
    Y, G = [], []
    sg = 2 * K.P - 64
    for a in range(N):
        row = R[a]
        ab = list(map(abs, row))
        Y.append((abs(sum(map(mul, row, fc))) + sum(map(mul, ab, fr)) >> K.P) + 1)            # scale 2^-192
        g = []
        for b in range(N):
            C = E = 0
            for o, cc, cr in colc[b]:
                C += sum(map(mul, row[o:o + len(cc)], cc))
                E += sum(map(mul, ab[o:o + len(cc)], cr))
            if a == b:
                C -= 1 << (2 * K.P)
            g.append((abs(C) + E >> sg) + 1)               # |I - R DF|_ab at scale 2^-64
        G.append(g)
    up = K192.P - K.P
    top = [r << up for r in rv]
    ge = lambda x: [(sum(map(mul, g, x)) >> 64) + 1 for g in G]
    r = top
    for _ in range(12):
        x = ge(r)
        c = min((t << 64) // y for t, y in zip(top, x, strict=True))
        r = [max(1, y * c >> 64) for y in x]
    need(all(0 < x <= t for x, t in zip(r, top, strict=True)), "fold_newton: radii")
    Er = ge(r)
    worst, th = (0, 1), 0
    for a in range(N):
        need(Y[a] + Er[a] < r[a], "fold contraction test failed (component %d)" % a)
        if (Y[a] + Er[a]) * worst[1] > worst[0] * r[a]:
            worst = (Y[a] + Er[a], r[a])
        th = max(th, (Er[a] << 64) // r[a] + 1)
    # at the zero x = z* - z_c satisfies |x| <= Y + E |x|
    e = [y + x for y, x in zip(Y, Er, strict=True)]
    for _ in range(80):
        f = [min(x, y + z) for x, y, z in zip(e, Y, ge(e), strict=True)]
        done = all(2 * x > y for x, y in zip(f, e, strict=True))
        e = f
        if done:
            break
    A.r = r
    return Y, e, worst, th


def mm(A, B, P2):
    """Product of two ball matrices at scale 2^-P2."""
    h = 1 << (P2 - 1)
    out = []
    cols = list(zip(*B, strict=True))
    for r in A:
        o = []
        for c in cols:
            C = R = 0
            for (a, s), (b, t) in zip(r, c, strict=True):
                C += a * b
                R += abs(a) * t + s * (abs(b) + t)
            o.append(((C + h) >> P2, (R >> P2) + 2) if (C or R) else Z)
        out.append(o)
    return out


def propagate(As, bs, x0):
    """Enclosure (P = 128) of x_M for x_{i+1} = A_i x_i + b_i with ball matrices A_i, b_i and exact x0. The nominal recurrence is enclosed at
    384 bits; the deviations are summed as K g with signed products K, absolute values last."""
    P_, P2 = K128.P, 384
    magn = K128.mag
    M = len(As)
    need(bs is None or len(bs) == M, "propagate: number of arcs")
    up = P2 - P_
    Am = [[[(e[0] << up, 0) for e in r] for r in A] for A in As]
    Ar = [[[e[1] for e in r] for r in A] for A in As]
    nc = len(x0[0])
    xt = [[[(e << up, 0) for e in r] for r in x0]]
    for i in range(M):
        y = mm(Am[i], xt[i], P2)
        if bs is not None:
            y = [[(a[0] + (b[0] << up), a[1]) for a, b in zip(r, s, strict=True)] for r, s in zip(y, bs[i], strict=True)]
        xt.append(y)
    shr = lambda v: (v >> up) + 1
    e = [[[0] * nc for _ in x0]]
    G, Ks = [], []
    for i in range(M):
        g = []
        for a in range(len(Ar[i])):
            o = []
            for c in range(nc):
                t = sum([Ar[i][a][b] * (shr(magn(xt[i][b][c])) + e[i][b][c]) for b in range(len(Ar[i][a]))])
                o.append((t >> P_) + 1 + (bs[i][a][c][1] if bs is not None else 0))
            g.append(o)
        G.append(g)
        Ks = [mm(Am[i], K, P2) for K in Ks]
        nrow = len(Ar[i])
        Ks.append([[((1 << P2) if a == b else 0, 0) for b in range(nrow)] for a in range(nrow)])
        need(all(len(K) == nrow and len(K[0]) == len(g_) for K, g_ in zip(Ks, G, strict=True)), "propagate: dimensions")
        e.append([[(sum([shr(magn(K[a][b])) * g_[b][c] for K, g_ in zip(Ks, G, strict=True) for b in range(len(K[a]))]) >> P_) + 1
                   for c in range(nc)] for a in range(nrow)])
    return [[(x[0] >> up, shr(x[1]) + 1 + ee) for x, ee in zip(r, s, strict=True)] for r, s in zip(xt[M], e[M], strict=True)]


def solve4(Mx, rhs):
    """Enclosure of the solutions l of Mx l = rhs for every matrix in the ball matrix Mx: |I - C Mx|_inf <= q < 1."""
    K, n = K128, len(Mx)
    O_ = K.ONE
    need(len(rhs) == n and all(len(r) == n for r in Mx), "solve4: dimensions")
    aug = [[e[0] for e in Mx[a]] + [O_ if a == b else 0 for b in range(n)] for a in range(n)]
    for a in range(n):
        pv = max(range(a, n), key=lambda t: abs(aug[t][a]))
        aug[a], aug[pv] = aug[pv], aug[a]
        d = aug[a][a]
        need(d != 0, "zero pivot in solve4")
        aug[a] = [(e << K.P) // d for e in aug[a]]
        for t in range(n):
            if t != a:
                f = aug[t][a]
                aug[t] = [e - ((f * g) >> K.P) for e, g in zip(aug[t], aug[a], strict=True)]
    C = [[(e, 0) for e in r[n:]] for r in aug]
    q = 0
    for a in range(n):
        s = 0
        for b in range(n):
            t = K.idot(C[a], [Mx[k][b] for k in range(n)])
            s += K.mag((t[0] - (O_ if a == b else 0), t[1]))
        q = max(q, s)
    need(q < O_, "bordered system: |I - C M| < 1 not verified")
    x = [K.idot(C[a], rhs) for a in range(n)]
    err = (q * max(K.mag(e) for e in x)) // (O_ - q) + 1
    return [(e[0], e[1] + err) for e in x]


def fold_spectrum(A, arcs):
    """tr A - 1, the bordered left vector l, a = l.D^2 P[x', x']/2 and b = l.dP/dJ, all valid for every periodic orbit in the box X with tangent
    x' = (v_0, J'), (v_0)_h = 1. l solves (A - I)^T l + k e_h = 0, l.v0 = 1."""
    K = K128
    ru, rg, rvu, rvg, rJ, rp = [r + 1 for r in A.rad]
    As, qs, ws = [], [], []
    for i, (D1, D2) in enumerate(arcs):
        k = len(D1[0]) - 1                                 # the last column belongs to J
        As.append([r[:k] for r in D1])
        qs.append([[r[k]] for r in D1])
        y, v = start(A.nodes8[i], i == 0)
        vv = [(v[a], (rvu if a == 0 else rvg)) for a in range(4)]
        if i == 0:
            vv = vv[1:3] + [(K.ONE, 0)]
        ws.append([[K.idot(r, vv + [(0, rp)])] for r in D2])        # D^2 S_i[(v_i,J'), (v_i,J')]
    I3 = [[K.ONE if a == b else 0 for b in range(3)] for a in range(3)]
    Mx = propagate(As, None, I3)
    tr = (Mx[0][0][0] + Mx[1][1][0] + Mx[2][2][0] - K.ONE, Mx[0][0][1] + Mx[1][1][1] + Mx[2][2][1])
    need(K.mag(tr) < K.ONE, "cannot show |tr A - 1| < 1")
    zero = [[0]] * 3
    w = propagate(As, ws, zero)                            # second derivative of P along x'
    q = propagate(As, qs, zero)                            # dP/dJ
    v0 = [(A.nodes8[0][3 + a], rvg) for a in range(2)] + [(K.ONE, 0)]
    B = [[(Mx[b][a][0] - (K.ONE if a == b else 0), Mx[b][a][1]) for b in range(3)] + [(K.ONE if a == 2 else 0, 0)] for a in range(3)]
    B.append(v0 + [K.Z])
    l = solve4(B, [K.Z, K.Z, K.Z, (K.ONE, 0)])
    a2 = K.idot(l[:3], [r[0] for r in w])
    a = K.lohi(K.lo_(a2) >> 1, -((-K.hi_(a2)) >> 1))
    b = K.idot(l[:3], [r[0] for r in q])
    need(K.hi_(a) < 0, "cannot show a < 0")
    need(K.lo_(b) > 0, "cannot show b > 0")
    return tr, l, a, b


def fold_window(A, res, o, w):
    """Transport of the branch points found by the patch o, together with their tangents, to the nodes of the fold system, for all
    s = h0 in [sc - w, sc + w], where sc is the parameter of o at t = 0.

    The patch gives y(s), J(s) and the derivatives y'(s), J'(s) as Taylor models in sigma = (s - sc)/w. With c the centre of the fold system,
    the deviations dy_i = y_i(s) - c_i, dv_i = y_i'(s) - cv_i satisfy
        dy_{i+1} = D S_i dy_i + S_{i,J} dJ + res,     dv_{i+1} = D S_i dv_i + D^2 S_i[v, dy_i] + D S_{i,J}[v] dJ + S_{i,J} J' + res
    with derivatives enclosed over X, as long as the points remain in X. All of them are shown to remain in X, so the enclosures
    of fold_spectrum hold on the whole window."""
    Q = o.Q
    up, dn = K128.P - P, K192.P - K128.P
    ru, rg, rvu, rvg, rJ, rp = A.rad
    tau, sc = Q.y1[0][3], Q.y0[0][3]
    need(o.hch and 0 < w <= tau, "window: wider than the patch")
    k = lambda x: -((-x * w) // tau) if x >= 0 else -((x * w) // tau)
    sg = lambda x: (x * w) // tau                          # floor; the error of one unit is added to the radius
    v = refine(o, [abs(a) + k(abs(b)) + c for a, b, c in zip(o.Ya, o.Yb, o.Yr, strict=True)])
    der = slope(o)
    # values at sigma in [-1,1]: predictor + [-v, v]
    val = lambda a, b, r: (a << up, sg(b) << up, (r + 1) << up)
    # derivatives with respect to s: (derivative with respect to t)/tau, rounded outward
    dv = lambda q: ((q[0] << P) // tau << up, (sg(q[1]) << P) // tau << up, (((q[2] + 1) << P) // tau + 3) << up)
    ym = [val(Q.y0[0][1], Q.y1[0][1], v[0]), val(Q.y0[0][2], Q.y1[0][2], v[1]), val(sc, tau, 0)]
    Jm, Jp = val(Q.J0, Q.J1, v[2]), dv(der[2])
    vm = [dv(der[0]), dv(der[1]), (ONE8, 0, 0)]
    c = A.nodes8[0]
    sub = lambda q, x: (q[0] - x, q[1], q[2] + 1)          # the 192-bit centre differs from its rounding by less than one unit
    x0 = [sub(ym[a], c[a]) for a in range(3)] + [sub(Jm, A.J8)] + [sub(vm[a], c[3 + a]) for a in range(3)] + [Jp, (ONE8, 0, 0)]
    box = [rg] * 3 + [rJ] + [rvg] * 3 + [rp]
    size = lambda q: mg(q) + q[2]
    worst = (0, 1)
    for q, r in zip(x0, box):
        need(size(q) < r, "window: the base point or its tangent leaves the fold box")
        if size(q) * worst[1] > worst[0] * r:
            worst = (size(q), r)
    # state: (dy, dv, dJ, J', 1)
    zero = (0, 0, 0)
    pt = lambda b: (b[0], 0, b[1])
    one = (ONE8, 0, 0)
    col = [x0[a] for a in (0, 1, 2, 4, 5, 6, 3, 7, 8)]
    As = [[[e] for e in col]]
    for i in range(A.M - 1):
        t, q = A.T[i]
        n = 3 if i == 0 else 4
        rows = []
        for a in range(8):
            if i == 0:
                r = t[a]
                ent = list(r[:3]) + list(r[4:7])
                dj = r[3]
            else:
                ent, dj = list(t[a]), q[a]
            jp = K128.Z if a < 4 else (t[a - 4][3] if i == 0 else q[a - 4])
            e = res[i][a]
            c0 = (e[0] >> dn, (e[1] >> dn) + 2)
            rows.append([pt(e_) for e_ in ent] + [pt(dj), pt(jp), pt(c0)])
        m = 2 * n
        for a in range(3):
            rows.append([zero] * (m + a) + [one] + [zero] * (2 - a))
        As.append(rows)
    tr = chain(As, K128.P, trace=True)
    for i in range(1, A.M):
        for a in range(8):
            x, r = size(tr[i][a][0]), (ru, rg, rg, rg, rvu, rvg, rvg, rvg)[a]
            need(x < r, "window: a node or its tangent leaves the fold box")
            if x * worst[1] > worst[0] * r:
                worst = (x, r)
    return sc, worst


# ======================================================================
# 9. Pillar D: the equilibrium and the Hopf current
# ======================================================================
def jets(lo, hi):
    """At equilibrium J = G(u) = 120 m^3 h (u-115) + 36 n^4 (u+12) + (3/10)(u - 10613/1000) with the gates at their steady states. Returns, as
    pairs (value, d/du) enclosed on [lo, hi] (P = 128), G, the coefficients a1..a4 of the characteristic polynomial
    l^4 + a1 l^3 + a2 l^2 + a3 l + a4, D2 = a1 a2 - a3 and D3 = a3 D2 - a1^2 a4."""
    K = K128
    jm = lambda a, b: (K.imul(a[0], b[0]), K.iadd(K.imul(a[0], b[1]), K.imul(a[1], b[0])))
    ja = lambda *L: tuple((sum([x[k][0] for x in L]), sum([x[k][1] for x in L])) for k in (0, 1))
    js = lambda a, n, d=1: tuple(K.scale(x, n, d) for x in a)

    def jd(a, b):
        i = K.inv(b[0])
        q = K.imul(a[0], i)
        return (q, K.imul(K.isub(a[1], K.imul(q, b[1])), i))
    g = K.rate_coeffs(lo, hi, 2)
    r = [(f[0], K.scale(f[1], 1, 16)) for f in g]
    r2 = [(K.scale(f[1], 1, 16), K.scale(f[2], 2, 256)) for f in g]
    u = (K.lohi(lo, hi), (K.ONE, 0))
    an, sn, am, sm, ah, sh = r
    c = lambda n, d=1: (K.rat(n, d), (0, 0))
    n, m, h = jd(an, sn), jd(am, sm), jd(ah, sh)
    m2, n2 = jm(m, m), jm(n, n)
    m3, n4, n3 = jm(m2, m), jm(n2, n2), jm(n2, n)
    us, ub = ja(u, c(-115)), ja(u, c(12))
    gna, gk = js(jm(m3, h), 120), js(n4, 36)
    G = ja(jm(gna, us), jm(gk, ub), js(u, 3, 10), c(-31839, 10000))
    A = ja(gna, gk, c(3, 10))                              # -d(u')/du
    br = [js(jm(jm(m2, h), us), 360), js(jm(n3, ub), 144), js(jm(m3, us), 120)]            # -d(u')/d(m, n, h)
    cs = [ja(r2[i], js(jm(r2[i + 1], x), -1)) for i, x in ((2, m), (0, n), (4, h))]        # d(g')/du
    k = [jm(x, y) for x, y in zip(br, cs, strict=True)]
    s = [sm, sn, sh]
    e1, e2, e3 = ja(*s), ja(jm(s[0], s[1]), jm(s[0], s[2]), jm(s[1], s[2])), jm(jm(s[0], s[1]), s[2])
    a1 = ja(A, e1)
    a2 = ja(jm(A, e1), e2, *k)
    a3 = ja(jm(A, e2), e3, *[jm(k[i], ja(s[(i + 1) % 3], s[(i + 2) % 3])) for i in range(3)])
    a4 = ja(jm(A, e3), *[jm(k[i], jm(s[(i + 1) % 3], s[(i + 2) % 3])) for i in range(3)])
    D2 = ja(jm(a1, a2), js(a3, -1))
    D3 = ja(jm(a3, D2), js(jm(jm(a1, a1), a4), -1))
    return dict(G=G, a1=a1, a2=a2, a3=a3, a4=a4, D2=D2, D3=D3)


def all_positive(lo, hi, keys):
    """Sufficient test for f > 0 on [lo, hi], f in keys: direct range or mean value form."""
    K = K128
    J = jets(lo, hi)
    m = (lo + hi) >> 1
    c = jets(m, m)
    w = (hi - lo) // 2 + 1
    return all(max(K.lo_(J[k][0]), K.lo_(c[k][0]) - (K.mag(J[k][1]) * w >> K.P) - 1) > 0 for k in keys)


def cover(lo, hi, test, w0):
    """Check test on a partition of [lo, hi] into closed cells, refined by bisection. Returns the number of accepted cells."""
    st, n, x = [], 0, lo
    while x < hi:
        st.append((x, min(hi, x + w0)))
        x += w0
    while st:
        a, b = st.pop()
        if test(a, b):
            n += 1
            continue
        need(b - a > K128.ONE >> 30, "pillar D: a sign could not be decided")
        m = (a + b) >> 1
        st += [(a, m), (m, b)]
    return n


def equilibrium(Jlow):
    """Equilibrium branch. Jlow: lower bound of J* at scale 2^-192. Returns the enclosure of J_H1 and diagnostics."""
    K = K128
    O_ = K.ONE
    lo_8, hi_8 = K.lo_, K.hi_
    val = lambda key, u: jets(u, u)[key][0]
    # uniqueness: G' > 0 on [-12, 115]; for u <= -12 all three currents are <= 0, so J <= 0; for u >= 115 the leak alone exceeds 9.8
    n1 = cover(-12 * O_, 115 * O_, lambda a, b: lo_8(jets(a, b)["G"][1]) > 0, O_)
    need(hi_8(val("G", -12 * O_)) < 0 and 10 * lo_8(val("G", 115 * O_)) > 98 * O_, "pillar D: range of the current")
    need(3 * (115000 - 10613) > 98 * 1000, "pillar D: leak current")

    def bisect(f, a, b, k):
        for _ in range(k):
            m = (a + b) >> 1
            a, b = (m, b) if f(m) else (a, m)
        return a, b
    Jt = Jlow >> (K192.P - K.P)
    ua, _ = bisect(lambda u: val("G", u)[0] < Jt - (O_ >> 20), 0, 10 * O_, 40)
    need(hi_8(val("G", ua)) < Jt, "pillar D: the start of the cover must lie below J*")
    a, b = bisect(lambda u: val("D3", u)[0] > 0, ua, 10 * O_, 100)
    a, b = a - (O_ >> 80), b + (O_ >> 80)
    need(lo_8(val("D3", a)) > 0 and hi_8(val("D3", b)) < 0, "pillar D: sign change of D3")
    JH = (lo_8(val("G", a)), hi_8(val("G", b)))            # G is increasing, so J_H1 = G(u_H) lies in this interval
    e = O_ >> 6
    uL, uR = a - e, b + e
    need(lo_8(val("D3", uL)) > 0 and hi_8(val("D3", uR)) < 0, "pillar D: terminal interval")
    J = jets(uL, uR)
    need(hi_8(J["D3"][1]) < 0 and lo_8(J["G"][1]) > 0, "pillar D: D3' < 0 and G' > 0 on the terminal interval")
    ks = ("a1", "a2", "a3", "a4", "D2")
    # G(-12) < 0, so the equilibria of all currents 0 < J < J_H1 have u in (-12, u_H): all six quantities are positive on [-12, uL]
    n0 = cover(-12 * O_, ua, lambda x, y: all_positive(x, y, ks + ("D3",)), O_ >> 3)
    n2 = cover(ua, uL, lambda x, y: all_positive(x, y, ks + ("D3",)), O_ >> 3)
    n3 = cover(uL, uR, lambda x, y: all_positive(x, y, ks), O_ >> 5)
    return SimpleNamespace(JH=JH, ua=ua, uH=(a, b), cells=(n1, n0, n2, n3), dD3=J["D3"][1], dG=J["G"][1])


# ======================================================================
# 10. Certificate
# ======================================================================
# The certificate contains only predictors, meshes and trial radii. Nothing in it is assumed: every number enters through the exact
# dyadic value that is decoded, and all inequalities are checked for these values.
def record(c, keys, what):
    need(type(c) is dict and set(c) == set(keys), "certificate: keys of %s" % what)


def number(x, lo, hi, what):
    need(is_int(x) and lo <= x <= hi, "certificate: %s" % what)
    return x


def ints(v, n, lo, hi, what):
    """v must be a list of n integers in [lo, hi] (any positive length if n is None)."""
    need(type(v) is list and len(v) == (max(1, len(v)) if n is None else n), "certificate: length of %s" % what)
    return [number(x, lo, hi, what) for x in v]


def unblob(s):
    """base85 + zlib -> list of signed integers (zigzag, base-128 digits). Only the canonical encoding is accepted: canonical base85 text, exactly
    one complete zlib stream with nothing after it, and no redundant leading zero digit in an integer."""
    need(type(s) is str, "certificate: text expected")
    raw = base64.b85decode(s)
    need(base64.b85encode(raw).decode("ascii") == s, "certificate: base85 text is not canonical")
    z = zlib.decompressobj()
    b = z.decompress(raw, 1 << 20)
    need(z.eof and z.unused_data == b"" and z.unconsumed_tail == b"", "certificate: not exactly one complete zlib stream")
    out, x, k = [], 0, 0
    for c in b:
        need(c != 0 or k == 0, "certificate: redundant digit in an integer")
        x |= (c & 127) << k
        if c & 128:
            k += 7
        else:
            out.append((x >> 1) ^ -(x & 1))
            x = k = 0
    need(k == 0, "certificate: truncated integer")
    return out


def radius(E, L):
    """Trial radius 2^-E (9/8)^L in units of 2^-P, rounded down, at least 1."""
    need(is_int(E) and is_int(L) and 0 <= L < 400 and 0 <= E <= 200, "certificate: radius")
    return max(1, ((9 ** L << P) >> (3 * L)) >> E)


def decode_fold(c):
    record(c, ("bits", "hq", "M", "p", "p_box", "steps", "rad", "nodes"), "A")
    number(c["bits"], 176, 176, "fold precision")
    M = number(c["M"], 3, 100, "number of fold arcs")
    number(c["hq"], 0, 30, "fold step unit"), number(c["p"], 2, 40, "fold order"), number(c["p_box"], 2, 30, "fold box order")
    need(type(c["steps"]) is list and len(c["steps"]) == M, "certificate: fold steps")
    steps = [ints(a, None, 1, 1 << 30, "fold steps") for a in c["steps"]]
    need(type(c["rad"]) is list and len(c["rad"]) == 6, "certificate: fold radii")
    rd = [ints(q, 2, 0, 1 << 20, "fold radii") for q in c["rad"]]
    need(all(0 < m and s <= K128.P for m, s in rd), "certificate: fold radii")
    up = K192.P - 176
    v = [x << up for x in unblob(c["nodes"])]
    need(len(v) == 8 * M - 1, "certificate: fold dimensions")
    nodes = [v[1:7]] + [v[7 + 8 * i:15 + 8 * i] for i in range(M - 1)]
    need(nodes[0][5] == K192.ONE, "certificate: (v_0)_h = 1")
    dn = K192.P - K128.P
    rnd = lambda x: (x + (1 << (dn - 1))) >> dn
    rad = [(m << K128.P) >> s for m, s in rd]
    need(all(r > 0 for r in rad), "certificate: fold radii")
    return SimpleNamespace(M=M, hq=c["hq"], p=c["p"], p_box=c["p_box"], steps=steps, nodes=nodes, Jc=v[0], J8=rnd(v[0]),
                           nodes8=[[rnd(x) for x in n] for n in nodes], rad=rad)


def decode_radii(c, n, N):
    v = unblob(c["r"])
    need(len(v) == n * (N + 1), "certificate: radii")
    out, prev = [], [0] * (N + 1)
    for k in range(n):
        prev = [a + b for a, b in zip(prev, v[k * (N + 1):(k + 1) * (N + 1)], strict=True)]
        out.append([radius(prev[0], L) for L in prev[1:]])
    return out


def substeps(s, M):
    need(type(s) is str and len(s) == M and all(ch in "123456789" for ch in s), "certificate: substeps")
    return [ord(ch) - 48 for ch in s]


TABLES = {}


def table(KM, JS):
    number(KM, 4, 24, "table size"), number(JS, 1, 12, "table size")
    if (KM, JS) not in TABLES:
        TABLES[(KM, JS)] = build_table(KM, JS)
    return TABLES[(KM, JS)]


def decode_center_patches(c):
    """Patches around the fold that share one centre line y(s) = C + (s - sc) D."""
    record(c, ("M", "bits_c", "bits_d", "C", "D", "r", "patches"), "N")
    M, bc, bd = number(c["M"], 3, 128, "centre line"), number(c["bits_c"], 8, P - 1, "centre line"), number(c["bits_d"], 8, P - 1, "centre line")
    need(type(c["patches"]) is list and 1 <= len(c["patches"]) <= 16, "certificate: patches of the centre line")
    C = [x << (P - bc) for x in unblob(c["C"])]
    D = [x << (P - bd) for x in unblob(c["D"])]
    need(len(C) == len(D) == 5 * M + 1, "certificate: centre line length")
    sc, Ds = C[4], D[4]
    need(Ds == ONE, "certificate: the parameter of the centre line is h0")
    r = decode_radii(c, len(c["patches"]), 4 * M)
    out = []
    for k, q in enumerate(c["patches"]):
        record(q, ("tau", "sub", "p", "pt", "table"), "a patch of the centre line")
        t = ints(q["tau"], 2, 1, 1 << 64, "half-width")
        need(t[1] <= P, "certificate: half-width")
        number(q["p"], 1, MAXDEG - 2, "order"), number(q["pt"], 1, MAXDEG - 2, "order")
        tau = (t[0] << P) >> t[1]
        need(0 < tau < ONE >> 8, "certificate: half-width")
        m = lambda x: (x * tau) >> P
        need(m(ONE) == tau, "certificate: half-width")
        nC = [[20 * ONE] + C[2:5]] + [C[1 + 5 * i:5 + 5 * i] for i in range(1, M)]
        nD = [[0] + D[2:5]] + [D[1 + 5 * i:5 + 5 * i] for i in range(1, M)]
        out.append(SimpleNamespace(chart="h", M=M, y0=nC, y1=[[m(x) for x in n] for n in nD], T0=[C[5 + 5 * i] for i in range(M)],
                                   T1=[m(D[5 + 5 * i]) for i in range(M)], J0=C[0], J1=m(D[0]), sub=substeps(q["sub"], M), p=q["p"], pt=q["pt"],
                                   tab=table(*ints(q["table"], 2, 1, 24, "table size")), r=r[k]))
    return out


def decode_run(c, chart):
    """A run of patches between consecutive keyframes that all have M arcs. Keyframe k: parameter s_k (exact), the other coordinate, and for each arc
    the node and the arc time. The predictor of patch k joins keyframes k and k+1 linearly in the parameter."""
    record(c, ("M", "n", "bits", "fine_bits", "s", "keys", "fine", "sub", "order", "tables", "r") + (("plus",) if chart == "h" else ()), "a run")
    M, b, fb = number(c["M"], 3, 128, "run"), number(c["bits"], 8, 40, "run"), number(c["fine_bits"], 0, 40, "run")
    sp = ints(c["s"], number(c["n"], 2, 1000, "run length") + 1, 1, 1 << 24, "parameters")
    nk = len(sp)
    need(b + fb < P - 8, "certificate: run precision")
    n = 5 * M + 1
    v = unblob(c["keys"])
    need(len(v) == nk * n, "certificate: keyframes")
    need(all(x < y for x, y in zip(sp, sp[1:])), "certificate: parameters must increase")
    need(type(c["fine"]) is dict and all(k in map(str, range(nk)) for k in c["fine"]), "certificate: refined keyframes")
    fine = {int(k): unblob(x) for k, x in c["fine"].items()}
    need(all(len(x) == n for x in fine.values()), "certificate: refined keyframes")
    keys, p1, p2 = [], [0] * n, [0] * n
    for k in range(nk):
        d = v[k * n:(k + 1) * n]
        pred = p1 if k == 1 else [2 * x - y for x, y in zip(p1, p2, strict=True)]
        cur = [x + y for x, y in zip(pred, d, strict=True)]
        p2, p1 = p1, cur
        f = fine.get(k, [0] * n)
        val = []
        for j in range(n):
            e = 6 if j and j % 5 == 1 else 0               # voltages are stored with 6 binary digits less
            val.append(((cur[j] << fb) + f[j]) << (P - b - fb + e))
        keys.append(val)
    q = 20                                                 # the parameters are multiples of 2^-20
    r = decode_radii(c, nk - 1, 4 * M)
    need(all(type(c[k]) is list for k in ("sub", "order", "tables")) and len(c["sub"]) == len(c["order"]) == nk - 1 and 1 <= len(c["tables"]) <= 4,
         "certificate: run length")
    tabs = [table(*ints(q, 2, 1, 24, "table size")) for q in c["tables"]]
    out = []
    for k in range(nk - 1):
        A, B = keys[k], keys[k + 1]
        sa, sb = sp[k] << (P - q), sp[k + 1] << (P - q)
        half = lambda f: ((f(A, sa) + f(B, sb)) >> 1, (f(B, sb) - f(A, sa)) >> 1)
        node = []
        for i in range(M):
            L = []
            for a in range(4):
                if i == 0 and a == 0:
                    L.append((20 * ONE, 0))
                elif i == 0 and a == 3 and chart == "h":
                    L.append(half(lambda K, s: s))
                else:
                    L.append(half(lambda K, s: K[1 + 5 * i + a]))
            node.append(L)
        times = [half(lambda K, s: K[5 + 5 * i]) for i in range(M)]
        J = half(lambda K, s: K[0]) if chart == "h" else half(lambda K, s: s)
        p, pt, t = ints(c["order"][k], 3, 0, MAXDEG - 2, "order")
        need(p >= 1 and pt >= 1 and t < len(tabs), "certificate: order")
        out.append(SimpleNamespace(chart=chart, M=M, y0=[[x[0] for x in L] for L in node], y1=[[x[1] for x in L] for L in node], T0=[x[0] for x in times],
                                   T1=[x[1] for x in times], J0=J[0], J1=J[1], sub=substeps(c["sub"][k], M), p=p, pt=pt, tab=tabs[t], r=r[k]))
    return out


# ======================================================================
# 11. Output and main program
# ======================================================================
def dec(n, digits, up, s):
    """n 2^-s as a decimal string with the given number of fractional digits, rounded outward (up or down)."""
    t = n * 10 ** digits
    k = -((-t) >> s) if up else t >> s
    g, k = "-" if k < 0 else "", abs(k)
    return "%s%d.%0*d" % (g, k // 10 ** digits, digits, k % 10 ** digits)


def dy(x, s=P):
    """x 2^-s as an exact reduced dyadic fraction."""
    while s > 0 and x % 2 == 0:
        x, s = x // 2, s - 1
    return "%d/2^%d" % (x, s) if s else "%d" % x


def show(a, digits, s):
    """Decimal interval that contains the ball a (outward rounding)."""
    return "[%s, %s]" % (dec(a[0] - a[1], digits, False, s), dec(a[0] + a[1], digits, True, s))


def sci(n, d):
    """Upper bound of the rational n/d, d > 0, in the form x.xxe-yy (diagnostics only)."""
    need(d > 0, "sci: denominator must be positive")
    if n <= 0:
        return "0"
    e = 0
    while n < d:
        n *= 10
        e -= 1
    while n >= 10 * d:
        d *= 10
        e += 1
    k = -((-100 * n) // d)
    if k >= 1000:
        k = -((-k) // 10)
        e += 1
    return "%d.%02de%d" % (k // 100, k % 100, e)


def sign_ranges(o):
    """Parameter ranges inside an h0-patch on which J' > 0 and J' < 0 are certified: (positive, negative), each (lo, hi) or None."""
    a, b, r = slope(o)[2]
    s0, tau = o.Q.y0[0][3], o.Q.y1[0][3]
    need(tau > 0, "slope: orientation")
    if a - abs(b) - r > 0:
        return (s0 - tau, s0 + tau), None
    if a + abs(b) + r < 0:
        return None, (s0 - tau, s0 + tau)
    need(b > 0, "slope: J' does not increase across the fold patch")
    tp, tn = ((r - a) << P) // b + 1, ((-r - a) << P) // b - 1          # a + b t - r > 0 for t >= tp, a + b t + r < 0 for t <= tn
    lo, hi = s0 + (tau * tp >> P) + 1, s0 + (tau * tn >> P) - 1
    return ((lo, s0 + tau) if lo <= s0 + tau else None), ((s0 - tau, hi) if hi >= s0 - tau else None)


def covered(L, lo, hi):
    """True if the closed intervals in L cover [lo, hi]."""
    x = lo
    for a, b in sorted(q for q in L if q is not None):
        if a <= x:
            x = max(x, b)
    return x >= hi


def verify(cert, log):
    """Run every check. Raises an exception if one fails; otherwise returns the enclosures. The numbers quoted in the theorem of README.md are
    enforced here as well, so the text cannot claim more than the run shows. In the log, intervals are rounded outward, '>=' and '<=' are rounded to
    the safe side, and '=' is used for exact values only."""
    t0 = time.process_time()
    tick = lambda s: log("[%6.1f s] %s" % (time.process_time() - t0, s))
    more = lambda s: log("           " + s)
    clock = {}
    P2, P8 = K192.P, K128.P
    fp = lambda x, d=6: dec(x, d, False, P)                # rounded down
    # ---- Certificate -----------------------------------------------------------------------------------------------------------
    record(cert, ("J_edge", "A", "N", "H", "C"), "the certificate")
    en, ed = ints(cert["J_edge"], 2, 1, 10 ** 9, "J_edge")
    A, near, hrun, jrun = decode_fold(cert["A"]), decode_center_patches(cert["N"]), decode_run(cert["H"], "h"), decode_run(cert["C"], "J")
    kplus = number(cert["H"]["plus"], 1, len(hrun) - 1, "upper end of the two-branch range")
    # ---- Pillar A --------------------------------------------------------------------------------------------------------------
    res, Tc = fold_center(A)
    tick("A: centre residual, 2 x %d microsteps, order %d, P = %d: |F| <= %s" % (
        sum(map(len, A.steps)), A.p, P2, sci(max(abs(c) + r for q in res for c, r in q), K192.ONE)))
    arcs, n2, gate = fold_box(A)
    Y, e, worst, th = fold_newton(A, res, arcs)
    tr, l, a, b = fold_spectrum(A, arcs)
    c0 = A.nodes[0]
    Js = (A.Jc, e[3])
    ys = [(c0[k], e[k]) for k in range(3)]
    last = [e[8 * (A.M - 1) - 1 + k] for k in range(4)]                # deviations of (u, m, n, h) at node M-1
    dT = sum(K128.mag(t) * x for t, x in zip(A.tau, last + [e[3]], strict=True)) >> P8      # A.tau in ms per unit at 2^-128, deviations at 2^-192
    Ts = (Tc[0], Tc[1] + dT + 1)
    tick("A: box pass, %d microsteps, order %d; contraction test of %d equations: max (Y+Er)/r <= %s, factor <= %s" % (
        n2, A.p_box, 8 * A.M - 1, sci(*worst), sci(th, 1 << 64)))
    more("gates in %s; tr A - 1 in %s; a in %s, b in %s (on the whole box)" % (show(K128.lohi(*gate), 4, P8), show(tr, 6, P8), show(a, 4, P8), show(b, 6, P8)))
    need(6 * K192.ONE < Js[0] - Js[1] and 2 * (Js[0] + Js[1]) < 13 * K192.ONE, "6 < J_lo <= J_hi < 13/2")
    need(2 * Js[1] * 10 ** 41 <= 354 * K192.ONE, "A: the half-width of the enclosure of J* exceeds 1.77e-39")
    need(2 * Ts[1] * 10 ** 37 <= K192.ONE, "A: the enclosure of T* is wider than 1e-37 ms")
    dg = 10 ** 42
    nlo, nhi = ((Js[0] - Js[1]) * dg) >> P2, -((-(Js[0] + Js[1]) * dg) >> P2)
    need(6 * dg < nlo <= nhi and 2 * nhi < 13 * dg and nlo << P2 <= (Js[0] - Js[1]) * dg and (Js[0] + Js[1]) * dg <= nhi << P2, "output rounding")
    need((nhi - nlo) * 10 ** 41 <= 354 * dg, "A: the half-width of the printed interval exceeds 1.77e-39")
    more("J* in %s" % show(Js, 42, P2))
    more("half-width of this enclosure: internal (dyadic) %d/2^%d <= %s; printed on stdout %d/(2*10^42) <= %s" % (
        Js[1], P2, sci(Js[1], K192.ONE), nhi - nlo, sci(nhi - nlo, 2 * dg)))
    more("T* in %s ms, half-width <= %s" % (show(Ts, 42, P2), sci(Ts[1], K192.ONE)))
    dn = P2 - P
    low = lambda q: (q[0] >> dn, (q[1] >> dn) + 2)         # 192-bit ball -> ball at scale 2^-P
    fold = [low(q) for q in ys], low(Js), low(Ts)
    hs = fold[0][2]
    clock["A"] = time.process_time()
    limiting_coefficients(A, res, e, Ts)
    # ---- Pillar B --------------------------------------------------------------------------------------------------------------
    pos, neg = [], []
    margin = {"j2": ONE, "j3": ONE, "j1": ONE, "rho": (0, 1), "join": (0, 1), "lift": (0, 1)}

    def worse(key, q):
        margin[key] = largest((margin[key], q))

    def check(o):
        worse("rho", contraction(o))
        check_period(o)
        j1, j2, j3 = jury(o)
        need(j2 > 0 and j3 > 0, "Jury conditions 1 + c1 + c2 + d > 0 and 1 - d^2 > |c2 - c1 d| not verified")
        margin["j2"], margin["j3"] = min(margin["j2"], j2), min(margin["j3"], j3)
        return j1
    kappa = win = None
    nsteps = 0
    for k, Q in enumerate(near):
        o = patch(Q)
        nsteps += o.steps
        check(o)
        t, q = transport(o, *fold)                         # the fold orbit is the zero of this patch at its own h0
        worse("lift", q)
        u, v = sign_ranges(o)
        pos.append(u); neg.append(v)
        if k == 0:
            w = -((-ONE) // 10 ** 8)                       # rounded up, so the window contains [sc - 1e-8, sc + 1e-8]
            sc, q = fold_window(A, res, o, w)
            need(abs(hs[0] - sc) + hs[1] < w, "window: the fold is not inside")
            win = (sc - w, sc + w)
            ka = -(K128.hi_(a)) * 2
            kb = K128.hi_(b)
            kappa = (ka << P) // kb                        # J'' = -2a/b >= kappa on the window
            need(w * 10 ** 8 >= ONE and kappa * 1000 >= 145007 * ONE, "window: J'' >= 145.007 for |h0 - sc| <= 1e-8")
            tick("B: window |h0 - sc| <= w = %s, w >= 1e-8, sc = %s: J'' >= %s" % (dy(w), dy(sc), fp(kappa, 3)))
            more("all orbits and tangents over the window stay inside the fold box (ratio <= %s)" % sci(*q))
    tick("B: %d nested patches around the fold (half-widths = %s): each contains the fold of A (position ratio <= %s)" % (
        len(near), ", ".join(dy(Q.y1[0][3]) for Q in near), sci(*margin["lift"])))
    prev, ident, ends = None, 0, {}
    for k, Q in enumerate(hrun):
        o = patch(Q)
        nsteps += o.steps
        check(o)
        if prev is not None:
            worse("join", largest(zip(joined(prev, o).v, o.r, strict=True)))
            if k == kplus:
                ends["+"] = (Q.y0[0][3] - Q.y1[0][3], endpoint(o, -1, True).J)
        else:
            E = endpoint(o, -1, True)
            ends["-"] = (Q.y0[0][3] - Q.y1[0][3], E.J)
        if abs(hs[0] - Q.y0[0][3]) + hs[1] < Q.y1[0][3]:
            _, q = transport(o, *fold)
            worse("lift", q)
            ident += 1
        up, v = sign_ranges(o)
        pos.append(up); neg.append(v)
        prev = o
    need(ident >= 1, "B: no patch of the h0-run contains the fold")
    sminus, send = hrun[0].y0[0][3] - hrun[0].y1[0][3], prev.Q.y0[0][3] + prev.Q.y1[0][3]
    need("+" in ends, "B: upper end of the two-branch range")
    splus = ends["+"][0]
    need(sminus < win[0] < win[1] < splus <= send, "B: order of the parameters")
    need(covered(neg, sminus, win[0]), "B: J' < 0 is not certified on the whole left side")
    need(covered(pos, win[1], send), "B: J' > 0 is not certified on the whole right side")
    need((Js[0] + Js[1]) * ed < en << P2, "B: J_edge must exceed J*")
    need(all((en << P) <= ed * lo_(ends[s][1]) for s in "+-"), "B: J_edge exceeds the current at an end of the range")
    tick("B: h0-run of %d patches on [%s, %s]; J' < 0 left and J' > 0 right of the window" % (len(hrun), dy(sminus), dy(send)))
    more("J(s-) in %s at s- = %s; J(s+) in %s at s+ = %s; J_edge = %d/%d" % (
        show(ends["-"][1], 9, P), dy(sminus), show(ends["+"][1], 9, P), dy(splus), en, ed))
    clock["B"] = time.process_time()
    # ---- Pillar C --------------------------------------------------------------------------------------------------------------
    Hlast = prev
    prev, jb, orbit8 = None, None, None
    for k, Q in enumerate(jrun):
        o = patch(Q)
        nsteps += o.steps
        j1 = check(o)
        need(j1 > 0, "C: p(1) > 0 not verified")
        margin["j1"] = min(margin["j1"], j1)
        left = Q.J0 - Q.J1
        if prev is None:
            jb = left
            E = endpoint(o, -1, True)
            need((Js[0] + Js[1]) >> dn < jb - 1 and jb < lo_(endpoint(Hlast, 1).J), "B-C: J_b outside (J*, J(s_end))")
            need(lo_(E.y[2]) > hi_(hs), "B-C: h0 at J_b must exceed the fold value")
            t, q = transport(Hlast, E.y, E.J, E.T)
            worse("lift", q)
            # at this orbit p(1) > 0 (Jury, first J-patch) and J' > 0 (h0-run), so det B = p(1)/J' > 0
            s = Hlast.Q.y0[0][3] + (Hlast.Q.y1[0][3] * t[0] >> P), (Hlast.Q.y1[0][3] * t[1] >> P) + 2
            need(up is not None and up[0] < lo_(s) and hi_(s) < up[1], "B-C: J' > 0 at the joining orbit")      # up: from the last h0-patch
            tick("C: J_b = %s: the first J-patch and the h0-run give the same orbit (position ratio <= %s); p(1) > 0 and J' > 0, so det B > 0" % (dy(jb), sci(*q)))
        else:
            worse("join", largest(zip(joined(prev, o).v, o.r, strict=True)))
        if left == 8 * ONE:
            need(prev is not None, "C: J = 8 must be an interior mesh point")
            # By the join both neighbours have the same orbit at J = 8; its enclosure is sharpened with the residual at J = 8 alone. The uniqueness
            # box quoted is that of one validated patch, the left one at t = +1: all 4M coordinates of its predictor and its radii.
            q = prev.Q
            need(q.J0 + q.J1 == left, "C: J = 8 at the end of the left patch")
            box = [(q.y0[0][a] + q.y1[0][a], prev.r[a - 1]) for a in (1, 2, 3)] + [(q.T0[-1] + q.T1[-1], prev.r[prev.N - 1])]
            orbit8 = SimpleNamespace(k=k - 1, N=prev.N, E=endpoint(o, -1, True), box=box)
            need(all(abs(x[0] - c) + x[1] < r for x, (c, r) in zip(orbit8.E.y, box[:3], strict=True)), "C: the orbit at J = 8 is outside the quoted box")
            need(all(2 * x[1] * 10 ** 12 <= ONE for x in orbit8.E.y) and 2 * orbit8.E.T[1] * 10 ** 11 <= ONE, "C: enclosure at J = 8 too wide")
        prev = o
    jend = prev.Q.J0 + prev.Q.J1
    need(orbit8 is not None, "C: J = 8 is not a mesh point")
    need(100 * jend >= 981 * ONE, "C: the run must reach J = 9.81")
    tick("C: J-run of %d patches on [%s, %s], all Jury conditions and joins verified; the end is >= 9.81" % (len(jrun), dy(jb), dy(jend)))
    more("J = 8: m in %s, n in %s," % tuple(show(q, 14, P) for q in orbit8.E.y[:2]))
    more("       h in %s, T in %s ms" % (show(orbit8.E.y[2], 14, P), show(orbit8.E.T, 12, P)))
    more("       uniqueness box: patch %d of the J-run (counted from 0) at t = +1, a box in all %d shooting coordinates. Coordinates m, n, h and the" % (
        orbit8.k, orbit8.N))
    more("       time of the last arc: centres = (%s)/2^%d," % (", ".join(str(c) for c, _ in orbit8.box), P))
    more("       radii = (%s)/2^%d, that is <= %s" % (", ".join(str(r) for _, r in orbit8.box), P, ", ".join(sci(r, ONE) for _, r in orbit8.box)))
    more("       (the other %d coordinates are the states at the %d interior nodes; no uniqueness is claimed for the projection to m, n, h)" % (
        orbit8.N - 4, orbit8.N // 4 - 1))
    clock["C"] = time.process_time()
    # ---- Pillar D --------------------------------------------------------------------------------------------------------------
    H = equilibrium(Js[0] - Js[1])
    need(10 * H.JH[1] < 98 * ONE8, "D: J_H1 must lie below 9.8")
    need((H.JH[1] - H.JH[0]) * 10 ** 22 <= ONE8, "D: the enclosure of J_H1 is wider than 1e-22")
    need((Js[0] + Js[1]) >> (P2 - P8) < H.JH[0], "D: J* < J_H1")
    tick("D: one equilibrium for each J in (0, 9.8]; a1, a2, a3, a4, D2, D3 > 0 on u in [-12, u_H), u_H in [%s, %s]" % (
        dec(H.uH[0], 15, False, P8), dec(H.uH[1], 15, True, P8)))
    more("accepted cells: monotone current %d; Hurwitz quantities %d below the fold, %d up to the terminal interval, %d on it" % H.cells)
    more("J_H1 in [%s, %s]" % (dec(H.JH[0], 22, False, P8), dec(H.JH[1], 22, True, P8)))
    clock["D"] = time.process_time()
    # ---- Conclusions -----------------------------------------------------------------------------------------------------------
    summarize_periods(near, hrun, jrun)
    tick("all checks passed. Conclusions:")
    more("- at J* there is a nondegenerate fold of periodic orbits; first return, minimal period T*")
    more("- two-branch neighbourhood: on the certified curve over h0 in [s-, s+] there are exactly two periodic orbits for J* < J <= J_edge,")
    more("  one for J = J* and none for J < J*; the one with h0 > h0* is stable, the other has one multiplier > 1 and two inside the unit circle")
    more("- the stable branch continues from the fold to J = %s without a further fold and is stable for every J in (J*, 9.81]" % dy(jend))
    more("- the equilibrium is unique and asymptotically stable for every J in (0, J_H1), so J_H1 is the first Hopf current for J > 0")
    more("- for every J in (J*, J_H1) this stable periodic orbit coexists with an asymptotically stable equilibrium")
    need(all(margin[k] * 100 >= v * ONE for k, v in (("j1", 16), ("j2", 64), ("j3", 90))), "Jury margins below the quoted values")
    more("smallest margins: 1-c1+c2-d (C) >= %s, 1+c1+c2+d >= %s, 1-d^2-|c2-c1 d| >= %s" % tuple(fp(margin[k], 4) for k in ("j1", "j2", "j3")))
    more("largest ratios: contraction %s, joins %s, transported orbits %s; %d patches, %d microsteps in patches" % (
        sci(*margin["rho"]), sci(*margin["join"]), sci(*margin["lift"]), len(near) + len(hrun) + len(jrun), nsteps))
    return SimpleNamespace(out=["%d/%d" % (nlo, dg), "%d/%d" % (nhi, dg)], J=Js, T=Ts, orbit8=orbit8, H=H, margin=margin, clock=clock, cpu=time.process_time() - t0)


# BEGIN CERT
CERT = {
    "J_edge": [62604, 10000],
    "A": {
        "bits": 176,
        "hq": 14,
        "M": 48,
        "p": 34,
        "p_box": 12,
        "steps": [
            [467, 454, 427, 401, 388, 384, 344],
            [325, 309, 295, 283, 271, 275, 262],
            [251, 239, 233, 223, 215, 208, 202, 197],
            [192, 188, 184, 182, 179, 178, 179],
            [178, 178, 179, 181, 180, 182, 183],
            [185, 187, 188, 193, 197, 202, 208],
            [211, 215, 218, 221, 225, 229, 232],
            [237, 241, 246, 244, 243, 243, 243, 243],
            [242, 244, 244, 244, 244, 244, 245],
            [245, 245, 246, 246, 246, 247, 247],
            [247, 248, 248, 249, 249, 249, 250],
            [250, 251, 252, 252, 253, 253, 253],
            [254, 254, 254, 255, 255, 256, 256],
            [256, 256, 256, 256, 256, 257, 257, 257],
            [257, 258, 258, 258, 259, 259, 260],
            [260, 261, 261, 262, 262, 263, 263],
            [264, 265, 265, 266, 267, 267, 268],
            [269, 270, 270, 271, 272, 273, 273],
            [274, 275, 275, 276, 277, 277, 277, 277],
            [277, 277, 277, 277, 276, 276, 274],
            [273, 272, 270, 269, 267, 265, 263],
            [262, 260, 259, 258, 256, 255, 253],
            [251, 250, 249, 249, 250, 251, 251],
            [252, 254, 257, 260, 265, 271, 278],
            [288, 298, 312, 327, 345, 365, 390, 419],
            [449, 481, 516, 551, 598, 647, 703],
            [764, 832, 907, 986, 1073, 1139, 1199],
            [1256, 1311, 1362, 1410, 1453, 1487, 1520],
            [1552, 1584, 1615, 1646, 1677, 1708, 1738],
            [1768, 1798, 1828, 1854, 1874, 1894, 1913, 1932],
            [1942, 1951, 1960, 1969, 1979, 1988, 1998],
            [2008, 2018, 2028, 2038, 2049, 2059, 2070],
            [2081, 2092, 2103, 2115, 2126, 2138, 2148],
            [2159, 2169, 2179, 2189, 2200, 2209, 2219],
            [2229, 2238, 2247, 2256, 2264, 2273, 2280, 2287],
            [2294, 2300, 2306, 2311, 2316, 2320, 2324],
            [2327, 2330, 2331, 2333, 2334, 2333, 2331],
            [2328, 2323, 2315, 2308, 2300, 2292, 2283],
            [2274, 2264, 2255, 2244, 2233, 2222, 2211],
            [2199, 2187, 2175, 2162, 2149, 2136, 2122, 2108],
            [2094, 2079, 2063, 2046, 2028, 2002, 1978],
            [1946, 1915, 1885, 1855, 1826, 1797, 1769],
            [1741, 1714, 1687, 1659, 1633, 1606, 1579],
            [1552, 1525, 1498, 1470, 1443, 1414, 1386],
            [1358, 1328, 1299, 1269, 1238, 1207, 1176],
            [1143, 1111, 1077, 1043, 1009, 974, 939, 904],
            [867, 829, 792, 754, 681, 644, 657],
            [601, 568, 538, 508, 479, 450, 191],
        ],
        "rad": [[504, 26], [323, 32], [263, 17], [336, 24], [330, 38], [309, 26]],
        "nodes": (
            'c-nQEXOBFLTGliBKhJ3#ks}@wFgfBungobO#S)@of|4i%jSx#Bk*F~e2^vg%W2W~$v(ww|^xo^v?CkX3XQ%hxclyju_4xwcU*LXo*XwtIc`dJxu}}#XFumic@KNfm^8}(<1p8?}3!yEbRS^CVCrz_f'
            'l2(3o)Mnf^2q5i!KST~K-dRg|GQncaW80!Oa^Zs>z)6?2MiY6GJ>x91<J(BiZu9W`Mal@k^xvk$&Q^c0-a-S&nFflW+^u4X=?2J!;29w(g_d9LQ6^H|m_XyfCyk_rc>w<Z;v1vn$GU~Wx`xwp@1DvX'
            'Cq_FDXTXx5|67`Ff}<xgmt%(Mu%A5Pb)xf0UmP3)fJJ_&maYS2zp7G1Q}#o@%V$7ean&(k;Wv>O+Ww8K+;`1{-fRTCyhVMJr2;@z>eiIb9oO!tE-RfYs~D?Lp|rl80Ruwr`(;sI#a_}geWT$T97Sw}'
            'koTzim+!)B#s*<eHg<oByME3N?{5%;JhT4<)Z$Sw%$1Z%e8!7ku`FRa(D3y_F&4iZSE#F7)i)EOBw#|8w6jEn{M4Gt@-P5mTic*5j0CpGo0~Wnf?+=oG4(flKVaS8q2tBjMEv<Ed@qw?2-VwC(-06p'
            '0J7rK>Lo0_hfz8X5q44Nu%VOVa^pS$MCZf3uhO^pnDZRcKFBXeubd{Sb@bf_coam5hkc&1f^wmn+}a8=n*gsomH(m6lN#0~Sc&Q>;*Z&Am!Ge}mNc=j323Ngc&uSU<ECr1S#`lYW&_Aq+#<;Na%AYl'
            'aN@gpscd~(JKJHVPb`rSp-%M`z`3W$=K{2m8^2F>*WfPACHsZ00_YQPsh%ODoJ515J&|UGBAf<~oBD#NZx3KJFM<RDs@Uc>$Wt+>1~b{3xNFOK1PIK!a!olBgX;m9)+Q_%Y`YkBB@<@nU$G#-!gMSz'
            'D|zC&7~EdlZtm4BVOPn%K<tw%vxBwXCs`CVQnW9JON#4|DCqzvqnw^7zN9(IV@c3jq|NA9WWlmIau2tO0(X#_7&7oD1Eqt6nBY)?lKu>4wt#d-zf%XbJ+}}-lpjUFF&iQRiVzL;g9Nb$v4Az^hD0?d'
            '-#7O+SdK)r*R3}Iwr(}G+I4LMrxBTLmJ2;79x#$dBnA)#zs&ALqSbaB;w$QzvF&&ho2a1WbMxEbXC85?b&fL&vHluZBh<)(OzZP@gJ0b(vG?#h8MSLs`m?K{WSc!3L5BwG|DZvRB85pFbkWVdfd?#Y'
            'Ni-3LNMuMKE@<9JfAT_R1ylK*9N{!>Fra)~Hgq%(wCub8tS3RQOAunXy$j$(0%**<X+{r|qz^ywUvCP*VAkZsK7)tye$!TTkq^%!F`?+_Or84tQZ9tWY-rP5T5iKZ0EH~gstx2;9UF5MRACU}%8Yrs'
            'eaZrd@7x051qU|92;!T!i3ClXLo_VgGT9t|(`d;v;qhR6IS~hO*xd_k5{un{2Grk8M}gi!H+MdRpCj%>UG~fi0ljPp75xx~FuiQTDo`kGI)3I-SB!Sd<dY-Mu00U5f=F63rSnmWHyZv9TM20$n}ZP('
            'eBrn~7Po(`s*+(2b=Hdun>_-sokgZSz~c_7A78R!Sz+dh?ZS0l@7NP}zxdzJ$=7gPEN#*>Pj@Chl3_psD7e*1*QLG{o=dZV$P~SLGtRtf5uq-RzZOfJ1MZs(ByZl=<Z7zYEFf&H5_=nU$803z-|pQ('
            '>j0I0vFrHNN_!Bur*N{~9y?tFT3D@DrP>;wHH4$-tQ<e}!n0{~#VpSs1kc<jcUm3WLNSOp-SOECCB-^#=6LMOvEizO5e0l_2nAPqlUg*m<)~Oog5+VJo(CITaxiD#?_EGhhC2aP5ugbDPg-Y+*U3%3'
            '%lFL1L5(`ar}z<nn*=Kf-{=Td2j^7IP?{8Yc_#mwu)s-dgw2Nd#;ouD9P=#b+>1D{)HA59O|jL1*GIpe6=SleHo6?7>S$08yWoLjws`-BQ3K3q3&)YeGo}tX-P2=J^+x|xJmz;D{@?*FM(%GlsjMhO'
            'n#NJ=NFi`%sTcZv@CD8(!}l7-!9x}INM|_Iz!Nq((qzu|&{=ow^OVWlECDk&u>G?}FqQ-9J@t>s6)zF74e`(~8(|OOtJ%z#E(ENmPVo=DTmvpz#0icBj6EO6c}C<A9d4Gl*oRBi>qA%gpOVnK(*KN~'
            'Vi&Hym<#Ox7O*wq0yPu<^GoTVKH~<^9#%iOO8Gv3t!k3$l{+rs(LoS!!2}T6lE*Ri<jng+jm<{P<nk9pIP09HuoAKSgY0O+hpR7e1=5psDmV%Ak>rE!^pwDJtVHk*f)9fPa2Lo-<B*)hOFMtK&%(=R'
            'k8Y^`!DW7&$z8H&dnYWb9HQN15VI5Tb(F#j2>Mjx+;TR+^wqj4O<anM)xnHG_elff(d^uw(Zxq?s|DMYE3Avd9C5<J{m!IgmNmw*-8y>amv_A_CI_P`c-o2<0Hrl%EztnPn8f5hwY%vE6)wd`+>Y#d'
            '7=g7x!it4ww%n}zrfC+dp{7%IU)X<1w*<H;LzQdYiBrVf7no$na%0|m$v$YL_;gr)|EPgfCW&=a-pVOgzQslP-F+h_l)_%&DfNT|;gcWr43K_h6wweOKt~aah*u|w_^4g<B!k=xCTXl{5beK}36Y-e'
            'JL=r$N9CKenf=j@WV>_M<G)ZbrO=91+KWx%@;SsfP-B8v|CW2=0^U;BH&Gd$+r_EuH9bTUS_G)spy8Y;9)Ozg#xh9^`a{yhYwn4-V}Bh5Et!vBj*xNU6;X0<BCm=OjRu|6kd}FXBdR}SQ5ch>)ILfo'
            '&a1*nV%T4Tx{V%Z`fZ83zx03hfWW0`qC1mz{WJvH>c7Oi41fu;gKrq^cpY8IMP8(L0h%jC$)}J1AerfCN80#1+W*<2&25nNU{V`2Lh#>R`(y*o5sX2mUc!!sG*=pa2vgvE2M4H~V_>ZQ70!-Wdxn!l'
            'Q4NQlKc8^B0p$VtvRjq%xs`pY5b?VZc0C`}HGv7v@e8r+nqTsg0_zksRi2#oce#T<hm1G<2bF{rRq6S9Ev2q&c8G~`&OzZ_d!~Q1-)SyUT#}HY`SvI{K_JUn6~aQ6B6tM&Pme&5N9pxVD}r|cwh@vF'
            ')op*j^eab}L`@pi%BpA<`6^Ex`AyVQlBP@kUg?;E_E9Ab!bsT!LKg>=#X-?trHB8E6+0_3d>e+AhG6;I<0(5|2#+h9qICh30=@=1Y;QCJi7H|}t&Cm^v%t>c+J7PD)M8d?C~DUGG_)a{y}lN56espF'
            'dpPl9Sk`_V9hIJD7w!{wD<ZtP?Ih~oXH*>Mf;x|(BsXlo(spN*^i?BMveQ2TI4?}aEiiQ=L&=D?v#dHt*RjpD_Woir6`ink^CIz#(6y;_iQK|js)|YW?-PT;)LT3bwr`A;6{;;)vgGa~#VGx=%2a|O'
            '8~2Y&Bm{1J^Hp~47bIDpLqfX%iFDa{YUuP$dpf#R1eYz^l?C-w0_!iL@GK>US*3F@b3Vt-1-DY`dNbf8n}^E*+J#C|IA)4By%_Tb|AZ@Zh-Ul0B@_FFELjhOj1KJ{|Mhw@>tyWW*;Szdo?Bt9Kew5^'
            'K`;S%CnV+5?LtANdHNNk;CdxDSn8Gz;??8|EgD-lkeMUT|GKh%<JX_{LiXus`G|PmbSkc>Z5*QiSdiX=5L<>aFCZuGF7~r0A*~y*@f0%wNY=H2OD)>lJwfUY{@Y!EHLWVZ40!$}%88Sxg5x$7tE%6f'
            'G^#Pzt>YE%uZM@QU`UYogi1-Z{H8*M4<UH5%mve)eyv~}mhhg@;|R3}ZQ!`0ULC{uaB^Ie4wxkIPp6iFQR_oju$dfqyJ*c<XXWuXwuAKUb54BiviO(l*=a@Q&Wl8yEB!a=<Qsi0AG$%BRjriKr4}Ef'
            'kEnSb`@^))AY<=6HL?XJi@!w)lYpwu)xY>QRzNa`1!;PqvH<Q*!+WPhp4lqB({h{Mm!sBuQ!~b30|@<Q=PaH+<S3w<3XPl|;`R=0K5ZfO{EfwGiM4n}Cb2z3OaDfas7+I{^E;x1o@v&p>EnP^3l2&h'
            '3j;8?S{pa+)CEISRz$zait&wEV}^0@J0cU&2A$#zvUruE<Bf_G2)BUk@FIUW!_5?`l9ezTyIT7Sb9=Sv3rt?E_b=cq3~2KxWJ=i=1DHH}bTOvSt&stHeg<rLRYl$4>w(+!BUbCYm;`VeDKrt5znH`g'
            'R^3m`H8l*>N+64_YC<4wN61_r9Q<@ZhBI)*U1KZUErA*e+QQ2&qJJ^XmIXEhh`wB%mgo!;L;)#<RA&T~$OPo$T^k#t68kcKp+n6X3$AY5%;taj&opKtqH*zAt-vg0hKK1N30)6p)gk|#;GK_4SoQ2A'
            '1x=JA1WXgt=;NSI!QWa8Hqd>MT2ZI%o%4$=A!OAssL#hR0uP`jQFYdK3Cw5CA4HVK!8xm1Jm1qQ`~}WRMscM*<r9;du}9B%SLL<+*>g3n5B_%KjcLQ4JRi<#iGOufNSOj<!A$>k4ZJ(V`}84n7I{Pw'
            'pZE2)8=-3kc`Fv6W;aFiQayxN>ma5_tvNuT(`^bX77Oq)hXg(a+dW8Ql)JG`P5V8B?E7W#AF`=R7xeCKOWzSiS0lv}%X^v<t~398v>3+J>nHcRYecy@`bn0(?{S^N_!EDAtM+X?2d5JRC1)8l4y9FU'
            'RI2<3UGrt2B{MtD)Cw-P8TH~IJAKPj8Mw{-`Y`ec1m;?G*?3}f+jvh^K6X1&()H*^cr9^{7qYAFa*;!O-a~2ZIkb(S6cYjfvWx<6q79_LSh=1*%A;4(n-JeXnIZtoR4@h;KVW>OMhK1+1TfI^K=ySV'
            '{n38NZB|-!`;*nxos9HPPpoKd57M}P&C&(8Joi_xh4^?dF;Hsz^~RtbSxw}BJkETV9NR0pBBa`@Z|5b6DQ6&sJ;HslJ(=lY940-odW7Xjz{ARgFNXN%_42@h6}(js7T0lw&cp%|ZK`&JJK^r}M{w8~'
            'VWXKrHqD_y^_g3sYY#qIEIB+SfSBA6^qJiD5IW4Me0vdk@R1zdPdDjd3Dl;qIirH_JLTa>c}u2o6+DDe_mBOzrx|-?;fa?5=cckReeP=wW-p8Sh1bY30;P@^=kYGX*mE$iuPJsX*W%xP+hnN}U|YO{'
            'fk<(~`YZ5*bb89&b;0g~VGMgutXmAbNJlgcS(_ClAc)b<g7d>Vy;3elGHOx~H~T_#55I$^u3s>wAI-Fn)ee5?fa$6m0#)QRbvxevqAJ=r0HUQfXQo9(F-~!b$98*ZL<_Ti4XLINSTx(jb?FddQO2*}'
            'RE!5VIl?HIGym1#2NM&waa-2$zk5BadC&IJrrh29A9A{#N!H`^po_&Z=bcf|9~()H7qo}|D*jrAWHqX#Ho$1>Q8h<PX33>cEVAaolr&Tw+{gP~&KS2Ow(&i&<IY6l_VEEZ>{YOuZEc-Y1YL|K!r*k+'
            '12?$m=WY#cUYP4<x;kat9vAIbeH(aK<RH9ZK$^40h!snu<55MGn&fdFPa@x?E2HF>+w=@6%O#(utL2T?ow!&$Xs6z()&6@NFP7`_MSjDghdfFrtwE5o#t72UpUP@Iaye>D-?r(oZR_-!@8(YQmww~$'
            'eG`wze2q`V=`LUA&=>IL`-*jlSVeOHQsMTp?X}|}fd6!wxNU?q?}nA0{ksRSFa=G?uoYa~Pm7i0cF@Z*EK2u$KhL3^S+aLRYcONxY4B)-9ApX!E-X~;1xR2}xe2nci^wMduT4Osd2wZG`e9~&!(#3Y'
            'hehG^LVjDysKcx`?8kjT=+Qq#v!F@0n&cE!A)nK$-_fcI)YpX5`{T@EAUMy_9rb2gdO3TOPX!&SqJ7FrzpctzDI4n?-?=C-y)YIV&=iY>`~2{=EEAb5o@{8|Q;wUUr(5ra?fqTs#p+fMN!_dv#g`P+'
            '309^t!`WOUyR)Vb$G`M^bEl)j@=IB=I+{nw-G|OVtm3c;E*XF?6uYF=c#JVm=|Y!sqqOaI=l28={S6cUWvid-icMRBqgKdUAfIG_Z{c44r(lY|gL}oGt6DNjoAH9*ED3&$;e)RZW-O^WoYky}^&oy4'
            'k1Sh>;pWwK;XexvBp!2?o&&ogvRa?C^Vc`${<tpa{~4_yYm-p;t)5-R137-xwSh+48EWR_p>^ph9RfFuS*bE;ln*Syz+t}cj`LslI%+|v1)7d^B@%JX#B0LU6O#y0WBfY0?yxqf0-#RcN(n8c=WL`s'
            'sZYpC;X_T<fRz%N%dCk&t^H}ZiSsNF9~Geg1=0j0+pcZ{CCqx7&ZkuzPLzhqE$B-<5J!e&$UC}t_0_R~*HXjO>Sfk=|1VLeBJ0OGq_#-}eCF40`+`wp6I6T2Uw)IdCq!re33q{pZita(O2wL-hk~N{'
            ';GIoMf^IYwXWXBU<0HsNe99~9x9dOr@Pjw3(9V!pks5~{LiKu+*}16tXAFS67=3A2nkM92kZ-{hdbSWH7e;IGH)Zxd_+8z7UVrAAuj<le9W!Mj`3?0??OHYBWiZW@?J0qTzJ9bg_s=eqRPdF#%z!sj'
            '9CJ8PJQ-iEF;z-qICf%+;x83old8Ix1~yWhJ{4MgP8!rVpDO$OZIk#7gYL0hAqU~@G}jsrwKj<mz9171Nx63OzKAc_d-`csujSIcEv=sh(taPMZuZccEQf5%ahb%efpU56ob1Fq{@XXTsfL;%6OZhW'
            '>})V7v?Ru(p_L>66ru`bmSmM`<v{BsOs`)!-QLxyZTuI~q5w1`*tH<$NC#Tf&Z(yhk;-MvFU5-A*Jpyrn2F>03YQLcth`RT@JB<xFzU!@%e&+=Y8ieo%%43xC6FIA41{mDTq+HlNnZJ=MgG}xHDh*E'
            '9Kt7Xn;+tM5#8U5Q#Od*(tAir1VZOV<O=ow1cF*NDC!+2LZ*$iM^EXQT;RPCK1bW{h$SoO6KiYA4Foc%-V=u*W2lk!Vtg?1$<*z-e6d&HZUvY-Z?T-%$5PMu@4az{@i^iwD%IlAnV{RU$1Qc!Y5w}z'
            '2~wh5a(CT;ERLG)>B`;ohav8e`R6PcO^{bmWT_^Urm?9(`|_LLmp|>kJz-}SS|`*u@@OZt)g`yqq-QLplEQsZ!E#unxws)zt^M0L(YuTl(=h1e4FyOEc6>{cTqFpk#Aj#M;b1XTl+v(@{9f!W)F4eV'
            'LCHBijLE`>H#XTAk@lazm<B>@b1$cw>{qwGlf8qMR@NjfApKr6s?#<av|Q*>@Zv_av<oyjoXCXQ-xz)>ymLj<`Z$8^+gfJg#($dGG4HR=ABIh+eZwN@%7?Ouu@}-L?Qa?l5~BUCLa-(4;jb9&Q&VX('
            'WwoDjO_Nct6u=MR%@o75D?@Ls=(*k@tU_@jP{`))WB_4%86>btsjQYn&VL-oNvRBqhnY$FA3x+4jK;h2xdMArSGlo46nKQ}3%cYt{7$8!#HN}chir{VX_d~M+>poaH~uj;<SJ<v^B@o6p#xnoS+hyE'
            'ie2Nxccpdqru=jeu4(L+Cd}DfvbVWF+<nFWG-ozCxg?T%BDfO<!Q8P!jbpA@ROa`dK^dL;Yy#pi2K!l7M%=9o-u}6nSpbl+$JwJ@<<I%-IJxwK%H9cxGDtXn13+3jp?$`*Q`@Tk^W%Aves^v$#OcWW'
            '6K#EV{iut)>!cj|qRn!z>D{OW%Eo>ZEg`cR!N;<`f^_l9EEX0^h$edB?B6cwBRlC(zZ=u&n1M3}bCUeiQEdkK3F%nv&=r|?cViVo^X}d!X7-@J-d50`WW0^u=CkuWMK7uA#CwV~oSGYrYwpKI_4nNL'
            '<IbMKpUW@oo@0B>%2os`yaAX@h82YABYScWHGXQetwki8&puBr54d~Bon67LX;FH>2>PH~5_T<NC4LBe-&`^Yu~JyFJai$RHMexy!(k&{Se<XRG%E?04@4`ltER;xZ%DWMGkCX^{PLhphDd<&oeobs'
            'qCD}&HNbyCZ?={nyq}X}Ynhh`0Mpzwoc_3ybfl+f%;5Q+WD|qv>D}GFaXa0el7!Rgd^{_P)9?3c+a`}|nM{%BlgIcvgNp7I*!XRc28dGqifGx!CO2IlhgfC5av}I2&XDT?<jz2H@9!O?$6;Isja}FA'
            '5-h*}dY^p%g;HH10uIijr)Lz^1s^<?UY71{9Nz)M@md|kxFan{=&it-8=ZD5Pf0fT;a1S!7<8U>s&7`VP7b05kABjSQt_W@Do%LRoA7InhI>1-I#HOYN5(oT{*SLJ(sy;pD#M2sS4-ngZ_|7?@v7tN'
            '{9u-QjPzy{Z~lZ<Ywiu4!4G^+^Ieb-z@nNmO&ng}+KKk#;*XmGn%Ea4z|;~THZ!_D)`9%VWACVX&jw6;H`SuVm)=j<1Ll`^Yc1qI9HwaHk|e}Z{7@tK_+8x{x37D4x2%~HSe%)llc%D7t!(8#kQt+W'
            '<=OnH?e&YiBZCkl$!R;INcvYrPPNMQ!R)>|A?r*}J$6+<hH5;5asW6YG~$u9H^W3t9%W9Cg(WV3(Pl&b6+vD^Tq`1h_ll@w=un31j@>yF^onjkzS@EguyZn9><NoRTk1`v$VZ-*flt5_1!b*cIxj*a'
            '^CR8~*ok2zCDG3m5Pz{fYA7pT3(&v<8H+^>K_9h|us&R2zc&hZ!Fc0G%k?3s>5;1<Got|GNNd>lqL<E^a*oywE1qF<z;UU>p*AeuPJYgjhz~qS<^?wk1fMU*Y;)V0@3FOo@mom~=n*ru<#N)~L0{Z;'
            'i+1!3m;myAR@0Hk;jMt;v_~Ybyi+Ped(7*(OqCPR$v-8hIPfK?gj=iZ51>z2Mivq<>lHA~VU=OO%NqF_Jrb8Ea5Y<LrC!?-!CxTIsp{b-f=nzdrksKS-Vt!;4D2cVJ)N`PCEtXQ;NX)NL0!f#@g{v~'
            'JKMhE9d#h-=hp)qU6OphD@7V)-!adrXTKnUwk+q1hNf;oNx;6$o&Px1@l6nJ{=I#JVNYB2AFnM*`89wOi`3$D$?vcKd;w9;u#}iwX2(YMplJdtKnG(ye)|hRl~@H)S>xNA7*lX$;5fxIPUvmD0B?X;'
            'Btgl}mhF(ct|ZDG8oW#rCs~bJ-H%zT;PHTOY%`v!<E_sBX4lAFLv`KrJr0E*)9QL4k$dV8BRn@8Qj^CAL%$Gwe54r@^~`doCuCxNlAihw_t`|VU&>l-lkziFD#;x^Z@9Opx8L~;9bZ(v?;mw~Q>47;'
            'dq%JDM0~05zAJsfGTZPg0?-&8c#amG?geb?;X?Xg)1cZfy*U96p)w@fWUfb=`EX8S@94@^7NI#>XMivAmL_5G@1M8F=yJonV<HGToU6~6zcchT`!jCkl{_tI=dbxXfoQ=lBfZs+rL^P4*4|5v_!C{~'
            'LP>@2zLsA2X#O%|O|8~z>?K-}V~r4^W#*AoRg7x$mmLGxv{S)jrUu;x^Bg^KriNYX$$}L8RD-OpK#uj$%ZB}R{@}TJ!yuEfCH`;Hu;8Q`G|J7-!dPEc+ay|#WIFJEdj$k#v8ZlEy)k6zAlS7E-3i4z'
            'r;!vM0K&N;9F1jKJVDxJ`M~DZdlx~G^h(g*!l@ZJ-(yU`@t}m_Sb{aeytDD~f$qCTVzH!&1?g3$DM+J4Y-<FoDQ9ImUm=(Jtbm5_m5aWo!2Xt<gh$}3TWkAeNiy?<GlUHv)|@6SJ>8yBG-7Lu0d0Q<'
            'y_qwTOs?R_pdj7?ECWk%OtGf>%5OM3mz@(@qP*JVWn+5Jy=If=rfdZE0V@2LtI){duGa<AlW_1d;TI$bot(M^#552pOn1*ok^ZW_8gdC)l+WNI6xlzNvGaT$kx7~51gY_f>FR<ta@@_S`R19X<ZNh8'
            '$CX{xjY(%3`1qC}N~HB~`jshl+Kl?}EL}5k7Aw#8#3v~4gZ7Izh^$Ua=&O3=r1H3J2dQ?+5e<^?3qM3-1-J$Q>hDe6LHSEXyACInD8118n~Wzy=))q+q@`xaXAF$l$%G#lBaIOP%!D+-rW2XNlp#7D'
            '+I+?JmX2wA-5de36(=ojcJ$|`YQH)l)plD9xoQzYc;DEbu!gnI5cIx+o5}!c_1<pIlOI&@!w_yJu@^9r+!P^YyHBx(<T=9I7Xx3ZTqNq|?jHBtAH0gUrO$Jh*sHSU{84XT19@!Sa||@_U^S6c@oFS&'
            'yr(AlM+^<fP9<JD-V*GN4h1|$qR<T)GuZz$K9!aTf)@?}%7;<yS@-Z0@2qDPz8FAYcxgnyJ^kk=ZCcneP;9lw$bU7TT7YeDW}Xn*Y)U-!DVx0(DLt{h?=b}8KN;jc&Y|-B=FsX*LZ!;u3UW3c+jRL4'
            'KGz8G$w_5+$Z}KD<0wcjYIUo8X9MsdUgZ7k@j}ppG<)N$g|@PiEks2BG%Jt|&c0TL&gQ2YzMU|?BXMxtDj;(I{2CV~*@%Oyd%kiQ()^N)#^FM0%I!ag`V_`3grQvEXtd@&nJR#J#Dj4^P64+5Q@vCZ'
            'AmuC=b2!Y6S+iP)iAYh)0AN{^e+jMD1+2r(#ZTCa2IMn}CzFZ4F{|S%k6^Hb!y+nOK}?9CqS=yY!|Auy@ogWx%2A0c&|PJ2HLCO%N7g_ie#f7*oys>|l9tP49psk=J@{cNer*`}=83qyqwIdmXi`h*'
            'S<48Ts0ayT=mF-J(`@C;09I*e5-ra+T=ivvufa+R4EjAH?`tS7fWclI(c}(BoiYk-{sozb<^ck)k_tXTax0XDJP4D$9k>+8f*9X2fSXG4G{v&twO;<vAn|Y#yCdJ4{RH!H0B9R8*HMB>>P^X1TT~l}'
            '($1lYF>yWMs7REMOfr)m6*=IMp=LhyAarLc`)9@P-8fD<J4hlMSwKc*)f8JPHCnR$HCtiUHf2W3&mfgEJi~!scX4(IT)w>jYT=z;mGg8bs{<8+WKG^s_Srus>6Cxq7hH`qp*r94sh%*-Qe`1u^#>Qq'
            'V+kPHx4Yu{#?60rBllW=?D7IBAxV8u6wvS^Tce}a6SC=}YnH58*kO-MZ~wGuKk)3pnQ;_C>C3x#JY)OXM*s^*j69?J%X9fttxn#<Xt)VDIm^o!=j3LM4+8%RGNYxNRND(KL>yAbN7Pg)2Tet=)}ON`'
            '@LS{TV_q`>OAfOKBNEBT0qkMS|4su_*9Vi^YcqlNXFzsK1y1r?UnHFW1kBA*e7D<{Lbt#w@Eq6Vqx@m4Y*PdD-nkIYGoKk?t2Pb4d@V?B6|fu4?*VjR(x(1s9BA3qqEPqjQ-A0~f~IWs)cuz8q@6N8'
            '`YVIWJ)ll%ARwAfY|E{%{CCo^^@7v`_urx6v<|(3bNL^Ns2KN_1$aETCx{n$W%d@{?INMBRk@vueIt!O<i*KAVpe=k+(_;vW<!SiXeVQ_BDVjNN%}?Rvk`TdF}e}uk}11JHvku%{eKqS)4K^XBfPNI'
            '=+{SH^D6KVrj;tX4QN?9cV0U*nX^o!tAI}P3p&YEr%7=DG@pwC>Rg6sPH>wb4Cm(Q0}ifD+%)ljNp)3^1Z@0UM%F*&7KDYi20o~T0#4%xH6xW_x;9H)MJqT_^1vKIQtBw!z3MNYSv@c7S4d5V#{247'
            'lu^Yi5!7_T41D$f0HH&=h5'
        ),
    },
    "N": {
        "M": 99,
        "bits_c": 52,
        "bits_d": 44,
        "C": (
            'c-k%2TTF6mdI#_<l;wfFKa*bds?*&xP1{MDOq%v$(xkoUB$Me}wMj49r0wiXlcwM7*_rH4JI(H%L0JMK2SLur84&>i5fM3w$Vn7LK?DR`AOa$15D*c&%PP10^8DZDU28q>dmeSVVszF|vB=Mb^4%YK'
            '$2rP$dO!5c<*v^_ua=SJD2$%`+Y$pNU2+3@JuaYRsm(eoX_-!&FIJ2#{!H7Z;p7{x36x+XKn!Q-NQ>{PscMRk&-3u;*ufdmbFwu9nOC5VEj3bcQw1neWWC#{8cnqw0-ebXqfI1vIY8N;u@Zy<E0!^V'
            'Si&k`IB)f%*t_gB)*|ABIDYV|b-HAKI+-!Lyk7n0V0sd5`Y-0G7)R`mBIt2)o85O=XYi79mxUdhQMIM-#!_bDu%<6!*e<0MgyNvlcIeM|9kaT<ZLWH~G(+XY?gS+_Qg8ULOE~3-CkmEkhDw>&?mC<6'
            'ilk9B^fogR5smQ+)x^2%pHro#M5eg%I%`%L#k7;`Jf8+ZqD}T}0-v(%IcSJ0{d2FK3S3$`qd7Cf|HwF~U|@|}$JQHXQ<(xhO82M!&%y0~DvHJ)9+RA%=bpUckMPA$jAP&0(^+ITtnGVCl-$H&3;$wq'
            'lN02oh>uyr6FTpgp-+e5@RKXhoUMpN(HiayaqXX$7dLysQr(1MX4bU01IdTHZs|}{q0d#boTKfPeZ=WMGWRyL*_du0BWvESxcTsh1c`l9pql0saXvm!6HT1!{7b%s@<dOY<(R~sz{BKF7rKESXV|=+'
            'b7D)oZ?8ne)xIEQ6S=`f8;{v&D}>FFcELnnPI+FtbIn+*aTVyICb`rvQY>L?kR0C6k8h05Sp0aQz}*cHBJ_FBGv$nJ$W0u4_t81jbC_X?W1iTx4;GCV3&n_}Lb}(?lj%CF+<Y-{uBDIh`!`Qvhsc~K'
            'yFDiaZDOHIFF8+dPUfA=Qft-YoH&W@BmN=1AI!d#=U^|d-F(R`Kt;nPEs>m$1kc1wrw(z=k5}ukfwJVW&&8CUL2fy>kkX#)2ivvzv_H|f6^aq(`&qinym(g0XmhFJ?XsVdU$BzyQ!jg1jIr3E>N0Cc'
            'AJ;$QF0F2Fnv1zvRW6nY2XYGq!TBvmK*y9-!{;OphwO{%3#+GAe)2I)vx+9y)v@0#5dDl?$0fnA$7MDR*8?W(;^*1BKDSLU<7e%`__nNbyC70)w8LE;rbqVI9^#Jx((jk1bFs6f7$s)TDGW!u7+)am'
            '!M<_BicvQ%j07k<ad7MBl`v~<$-1YV!TZf}(|Tm#JR~6xx?T(;>^s)*q7#P||3c^BC=&MTcaVR3UvCEe3k;WKul#g@VRv7Lq;3Flu3xzQ$M#cPEDGupB$oW$z5qLH{I}x-20yTx>$)Sv1-{ZoxVvyW'
            'u?1$&Xtu|ueu3dH`}9;8Q%|2>J1l0TkC(6FoZ5EuaDRj@uum8{NU~5-E~_p6A||4hx0MPVQm^$(-K(;5{K~&XbMFjV$31x=je}(I(G$jJ)E_8HN~B)>KdatgBbV4wq7A}GVD0AlgGcY~D>Y5bl1h@I'
            'QY6Seul)+Tc=W84BCpd>pmJx#r#|?w_?9ry!2~YeLKQY2sTcom<BnA2ZNri2xYMN-EFXTr#w@Q!d=CS^yA@}67UEQ2YjMGNF>2YI7I`JazzzLFY&*feGWRj#T%9C^*N{HezHt#ALvU64G8Nf6d|NE!'
            'KTV0rFOG5_W0#RSoh=HozRh1RnfC|PtKr$y2982ch%}#Or5iU+ejlR~+3man3CT@ifx1G#7q-nCQ}D3gXqL*K_!bG_?Z7j}ebj6;IV;GE5Lg7DGv=i-Vy&Q{-i2yg%Kv1oUb%}m+8E}N+Pij6M3Pg#'
            'k;(Q`&+HvD%Js%Q-m)EGjLEz8BBy}~S~K=2gcNice;pjPAXZEJ4)osoYOyOmZ-E7aimQSt3gx__8(AT2`o_l?*)n>D7a)>rZR>4j4sPY@t;Yg}L_XO%B>#WM)o)zy%eLfplmIY=;(~rLI$L~xV30{!'
            '4BWF+ge_zTUE$wct;hu|4*7@U>lHqUV4lg#ha)N{j)@(uJhn(|gmrL0ArWnrNzfej{Ye)b5<vw_<FrTTm}24K(hdoc2SO(UN6_}Bmay|Zi4fuw3s=(tA?`uJcVo!8YD*(RUMy^Z4+ye@m+?OF^T>Nh'
            'U#d%{NOhKK+q{n<@rDlqlM#6!JQJ|pU(O$qB+G#7T2x>@L#VKcgO^q}F*;wrw;6OJ@HPzyqm`^V-sJ)H;)QTgzXq&{)dHKIfx#bMFl4v{0u?;eY1YKj6U#EdcwASu<UiVYI?r&!FY{LeX`3YIA{*_j'
            'py<XbbG_tN0Bnaw%+LLCs$<eqb*cHVpARXtTx4WLJyW}7pG$cM%K*4TShvtV3olo?<hW_R_#Dxhg&t&NJrJf(kK|C1;1C17&7LND`5l*JX;r?tI!}UWIAs_a`L2>_T1xE+BL<xS7`{I)CxpM7fRaZm'
            'L3nP%F&gP^mB^8VznpFz`}T#N^KTzfvO|gOd}g{kBki-zb3WeU6E2jPI7zQEojFSy(qR@IU=;TBGWhr6XGf~!5qa*40x`Y$732tZ<ItK=*kUO{s{pl=PjgMbpWfhlrM3H6?BU+F_302f`kQ?8>wz}+'
            'LT5t&sWBu6cK)ErWu%L4`|MhtPw?8x69<nB=#$;FZ|BngKUoR+Aa?nO;f(FA2D4{H19{k>W+8VSiVsZ_(xVL>?>{QL?bR*icb)mAQaazB$=9OQWj1nm!tSKd+h&7U$Dn>(GPG}eyMMBV-<GN1$PBsn'
            'TzrMg69%VhXz4?Mw$ax7WGu7sc3-|H+u+IKb;C@gwAI~eQNc+MA}n}t<QR2>uYWIU8Po^3KhM5&cuw*9Oku27AMP3_3>MMB8;df_*OGo5dACs)W8aV1>S_iw07)&{(-Jv~uzd-5`AiAjD9V48GEwmP'
            '+Fu3})X=W_4$Su!Td_tHM9u^qxX*v~bp^^lb6zKdy~`g^@fXBJ-YLlBEE;21t1}a(vx1i+?$Cyf|B<Z8a2VeIrspvAdC`5aa3y}Y*2yQ#HTHl9H+MFliTFEXF*8f;{4LiX5C`K55VCKj-<K>CCeepL'
            'T4XC=D};WlXh@fITmNt_^d)OTHkeJ8@Y|QCNa#ik)Ub0sYQ#7buUD<7tk3xm8%d{-1d4(W{8woL35AnjbsbCgwvMK>^7UQ6`QH_~)g`qL3mVEVkr!+M2`#3<a7<(0$uEBJrJDl%;#b_xSU)Dbpq<Q-'
            '*7aINSS<?<tX<cWa_zUdTDgMX_}U-}r*Yv9I;gRm%kmBq>d1o1XWZ!>_VKfbGjK>7Kma7p#8;sv+GDnN?BqV;xEWBLuk@Kt%6G3Sdil3^FJPm_kaL-JbhCM;y$%kL*qv{icy<+=hVh^3tZ!z%j{`7S'
            'Tv@+dLyw5H-l&7rlQ^Q_mBZ!?jU0aw+j1Hnu~NXDF&gfwb@WgN54GawiGyW9aD!nDHx5F74HG#`&#@Zl3C-aZQVY#=cWgTkO{5;p1(JxV$e6tQW2Yc)@8eBC)|ihMwOw>Vk7ar@6{L^62^<*6Bj};}'
            'ciG{N<nh7*VD%KC$vr@u_*!pBbdTgdZ-G{Otq@A%{t;r+$$h>bNH7l?$-_4^@n+qTai)-ZYXWeo+8s;7!=LbJm$x^M5rBQGt?M8h2<2p}$w&lQUyuUI<mKzmDE4pK(l8jYr+|2t^~_<dfY=?Js9N+Q'
            '^`73*Ss5*`QD=Xt>M+G&RspE)GZ%?D8fbL}+N*Rc;-W3|V05QuGCaRz98v^{UJWp8xajmO8!V;>Wm$Fy$*ta_hvAi~YdQZl>9Ckl7W%;XFjswtL|}GE$`_Lo#FeknuqwSPSnn+YvFvNof4_(t+~s^r'
            '7n@)jy4U!q>qv0VhZb3Ith|Ik1hVAQYs%{?N*z7V(9Anv_F#KJCM+Xw{lNj+-0)TsSuqu;>ngoHGaFUC=k(Xi`yeU3R8^hzCZDb=xP>n6*w(ts5hjol-tPBQQk0#0#n}ouz$PR5qPZ&}@PUPv$i(%M'
            '&maJd(UXw5p+&h8Z&~)x3o1g7TS0#UnLy%2G<+i>KR3QTg-FivgW&KG<*X&nLyj=0t4m&4%csb2IVevTbp7Tj?@$8-%Q<fA%8#nDNMwfK283NbPLOqo!1L2-ZQx`tM_Mrh+`_{O^B{qW-4=OzJ`6^d'
            '4afSX3YkL!`LwIGh;88CPJm(Nb>L9eP~GIoCF}GNGzBjtI2;$L=;=%~FLC^!i*f^C8*FLMN}OUF2LiXP1DbM;C!PV1R1EG+L5mN0b(7ly$hipI@@b~B`9S3%`v%6Xw>O)DE;63gX_Q^=94=c$>!=Mz'
            '(vGLyOu<sq={1WuV-!<2N6j4Cz*2|b4n(N`1>z9lEC'
        ),
        "D": (
            'c-kG%>2IP3Vu0~|U+^(A$;@PCoNO|ajk>$pjkZyhHmmJQt4K}e%BJa_T~#A(x7xPqhe&PJ<3rV`6_~>qFy=O3E^`?hgUx*!b7L+W0|sNj#x~}%4cM5=TwV3~2Y%A?jc@dAt4j3%oN=auhB+wg{~KSK'
            'wR_-_(anatRW{4O2Bo51{>hvl=2T=Mkp&}Zg)z46$-(B*BV6uANO7qEjqF2`{a<$wh*kClq^D-ksDd%OiqKDPLeLu*H$H<7jGAG%6(Qhbh2)(E#5B!@aRg&He^R@o0n_9g6}n{uWy#vvW)cu;dH9PS'
            'q{iLJ;J9O_n09SD2Z*Q|CBw4?7G~@RZ3?L6tgo68&=?}l6*0%0hOXbU4rDvN7-8oaTxe_3=qOl?P0tRo(Cf`0;fgvYtMK8-Mc^E5(j-fh5Ck(St`Q*_rhkD<g~mI%Xo)zM$Z9h?TwqYRg7<?42x&Oy'
            'ayTKJ=BY=^gYwz3nLYg2Fik-O=7464rt}(#P|E5NQj~yH%d?L5GPG?u(XC94QS@G<;p@FAYtGl28#y#C5A;%qP?q%^tw0AtM(FfrbS~qczl1dP@ioMxZ`4jCFrwGM6u$1CML?IszBDZ|I*=i`r64H9'
            'qrx$ddu*~Pb$Y)h*)3PoMX+|r#qf?tBn(^raB9@Hw3lEDlcR%VhngioWvJ=N;1}(E^G=Qj&AY2d(W?=`d3W7G)Ie1*J(5ozVUtAb({jK=L-#{hp#K~@No#>tREyVfIl*g*5R)}P`O0b}$popw(gk}S'
            'q~er|<^M(YXkF2c9-wB7j$IXms6+L!S}<lHE$uY{PxokOf7_tlrNGPoTn^DtK?k^Oj@WoA5S!YMo}B`VTr8P9Qb9774^%HO`I-D>6(IMEO8z2P4pTMteIOb?4##h`R|5u%_@jYtaf_z`9Lo%mb{=F+'
            'dGo{_fZ5zE`$vj>VmHM5&Ps?M7EJ>YO8BZo1a0WmS*91bN*#!Pf#zGck1>xWMFtG<Re5i%pPvE^B&6)p0$^o|{N^Y|jLBNICI-ZQY3kRm{lqRE1`<N+8np_LL=XF(JEo;8-bwroZbN>2`YB9UTl95+'
            '{O)Z1Y7yWn3N`CJ?s>gQ4BtIR<CX3oZYDdSy*f|{@SGkFAXzZ$WDg|hOMQ&++J2BKV*DVz5L;ZX0PzZMVUq&Ti;>FYBi5l&u-m;wX6nuTKO!%RbgLym5b?ICSioRSi`5go9b{`7F`n}eGK9yQr}4yQ'
            '4lp$M1122E9SY2`2?ODbtrv|FhQ~1JghDCsv<`t9+&<U*ubWfBoNvOCv?VEND4n9`&fRD6B<PhCKs@g$dH;6cnQGb|F|@%zYz-n+n)#tSQbBO;EDi+M3^wUk?7IH~^DvIcsY)V{Dzb63V;JW;eI){r'
            'Z6p}xA0@8tY~_Bi!*s1!0ZgwKh(ORYeOMy|<WNzX`*+xOb(e8>4HKB3{hyVTtN)?O8}xX6K<*+COT8jwR|l*+x>H-M{_2ddu2=!XX`FV^4fM1GkNY<&fkcBJC$bp>;WHez?pTBdJ%$R?4rIMuPVbkJ'
            '5S5P}*^3?#Sl^MU{M)*brdbvdt^;ImeY*WKK7B(@1v9<<>+1Jp@`frp5|=Ev0!9GuY$erS!YRGf%hme%pl$$oxJZ5oH3{Jqq7J}&Wn1De`l_Im4Uq{cn|vAMD9~DUL0EFTxT6AM){}<+bM^La>u_Y%'
            't;F}xqcgQFloqfK94O)%uvZW&crTeQrHDOVjoR|Uty>DeNX!7Tvg@6Q9AI2y&*xqo$_>1&+iKZvxOM%yRH_yspywr$(Ix|eEO%z<`MicpY`>=D5N-X;0~=yXoF2tqz<u#0fWF{B`kxIcbSmy%cVS7Z'
            '3%o@XFbt`2(G}{3B>ls?#9H-f*P+`Q-tTYA5S0DLP3!5*(ygA2RXmdbelB{F{PYCB6)`_ZaHJLP^tS}Lt@zbgrJ3JMhyk(;rI&veWnfen56;v(Gr8is>0P!04#iU|39|_BAH=8KpVn;}pZ;Ek-7V@X'
            '?@aruiaf}#HmY#}FsQptgTFwE*L2fk%6U$TyYc2C_ar%e_dGV0&~SmswMXOpY>(R!O#iz*ywStKADEeWH1|nt_u4W;1U#X(#q%>_R77CgfRIS<D41Szi>n&X!=8&lEd95`9y05GA4}g<ecw`^)N2RW'
            '+w=2n{>EsJk3FXR2Wxrg!Tp2Xdoi59ACkgTw1wLo(hY+FQKSmz)qjC42?OoF>!wh=lL`A0bJ5DUL+ZkC6)>EQZft+0sguk4-}2}@TKJok>^@ny_L^{yNTNc}i#eb4pDZi;SFl$`8JC=VESJn)UhcoX'
            'jfb6YLrjBpXYcn-fAl2v8~JHPO?*#Xv~dfRdyAp{5Ccl*rntesrAEVZp<i(-dPV!&aLaMQzIUHiE6OU+NhGQ>_o`;>^O8Roi#<;A_YvG3Y)|~)$Zl6gMkEWAg~Pv=u1;nVf2GFm!jAvAdaCFd+7FL}'
            'L$PNRqqYzEzo7bT@bDL@GkG%qQT3$7&<7@*E&E1bES*W~Q-8^F(W&;&7tP)h>qk7nd^pK`Ysc<DoQwyZ4lVvAA+{phf8lHxaFw5^<3pM$^UaMlpK#`O+MDMoKRZAhQM~7<^t4C$Db7akaER~BVmfNy'
            'owi#-@O~ma7p5rB<YwOW%!}2&*fm&wOhOsT)YrGnNUQ(H%W1=`^=UMA;3|G@bj%1&#7{WGVyJwV#i`SEAKNZk*W#x}(o~rJ(runzvNfN~Pi-{p_pLV@8N{EINnYyi)Ad5?)cDB>+3ug7efKCiL%=^E'
            'tLb#v2Lpz^n|Majkejpb4-*WScmD~qB;hF^dNxo7@wW%A$k6yguxl-$?sSk|1<~|)7=_K_A1&|J6xGLN-;N3PQ>j&w-ufNQ%uJ(@Z>x7u$il-i&rhaI#FH@s=gaI${34hEI&^*H1~;L#DHDS?=vSmQ'
            '!`;Y?Cb;+W0r7MrIs}uohV#;Nub^RZn0Jd>(&Xwmw!kpjesxV{^;cNXhWm;SH;sF#fwFddQrb6_AO{3;TJ>vB?1+yqLGAu-!-xi^EE>BOC^EuYH(<KH4lMujMpATFOi)v}gdG}3=qF{0c_dAcS~dZR'
            '#eoriDG=e>SrNqJX*hU{+om&86?I3-hGA%sEsCcle6I1Eyv8!1qmd?+nAdM=-L=cRF;loM8=*Hl{oE&33A)00Zpq{~D$cv{DTj;sh9;AfD8{Z3g~9oc8hLNl{pXTnRvbsYS6)?PEDr?m*ulkk?uIox'
            '_(&$PY!`??mUJSQ>+faPa&h{@X52VT-#Qm&Q?d`M`I{AP3_!9^FEr_Uwi+Cre#l*N*Za3}CxS-(gJ^jMqn-tGA`c!Tz295%E3}WAg<3jx>-aq6iGDA-lhMYvKy09SCS89+U^iWDPSjf2#L;-WS8#2='
            'f2xqrTyr2rhw<Xj{V<=?8trdQZsJebW5_dSp!a^luAFw@pem1nxY~UaIfqar-XXXx+)HRSzkM|If%s%dU@ecVCA9*X<_ULiMYaDP-o1&}1AL>e<ovM95zAq;vAik>FJFE)=QhVJ-}fq)0ttwM0WVm8'
            'IAfL^g&Vipu|%nV^{2s8MTz}!DU-NX-BE>U(c-6^q?Sj(-DNxV+acF;zn5ckJQEk>fyKA1t2?>a->7Yr^}6`c-h~NQT>ATnkd-+4Z8WvCgZjbE{KmoT*Bg@zU6uT9@cf7tmtcX(3QUv#+Dwu2wqClr'
            '3T0UhtXEDtHT4JB>zk>9%L1II>V6mp$n553ZvJ!2*IKV*L7eKOy|4P%CK6%i;+KH+P^YwNfYRv}3#kRD1*?;Wf-uP$OG5SI=4@m@VY0y+kw3ht0-RnGf{y^v-F_p^fXb*k2K?;LRze#=b6g2tt?@$+'
            'BG5A5tZnarX|C;{zBD4tP7Uae?+y&;Bc4$MZpPx`?5kwPQ|in@*8Tt!SflDFPH*JB8K%y$FAJ;SzHvY1c&|g2_5DUjam`4WIvVvI)*DmgxBm~)tRlz'
        ),
        "r": (
            'c-pm*!H3*X9LIeRqmy^(wW^1zsvfFFRn@97MvRDvc%FD7A|ggaj2bmYjWO0(YpqeWR#jD14?WcCVGmUiBgP(T4^_3Qdh8$4muz<?lPsmxC;7ae-|v_2@B3a@;Oyf7fzyZ)x$+VEE<MK3v%X;LJ15vg'
            '*Zqbm0`EJv5PDf0d0$07a*r_)TwoNrF@}+o;!)@<&=2hedZC>n2&@!-2Di&oSiXSin<=Pg&IOo&E5IC@BY|lf33vwE(i1pbOW<-ffoG~Qx=e`?&`yldkYn_WR)U9mGeKY5NHEZva}2e1ipP2<#Yk5c'
            '!l0q$)Kg)Z3f&1P`+zYu4=|wo6(Y)Ka3~)uluyv0d=r-pKE-9j+`<*z+{RVi+`%=C?cln`c5y>xGu%|^47U{e1h+f%DH<8>$O3oU#vblvxZe`k$nYRTvuW&~qLrcDqyjAgIY(QdBhzP4WG2uNP!;wZ'
            'nqt0yt_m0$e+jDb*I>H!2HddT!lL#&ILvu3?#DeuVEG@>v%7Qg7sDeA{oW^x!v1G*^xohE+vtyeV1~g2Ke30=6o<HY;lHd}Y0snDADXMN^mo&xf2?N>QlU*Me<4*=qzcQUR)TAFsgSLadc980p0!1m'
            'iPIi(PW23A)wv2uSxTfxAz5rXZ^W7<vbN_s<adz2h3U%~g%cE&3f7ml%EL(ULMp~e0xMfZtE2)_IaQq$Z{Qc}>B8I'
        ),
        "patches": [
            {
                "tau": [1844674407371, 60],
                "sub": '344444444444444444444444444444444444444444444444444444444444444444444444444444444444444444444444444',
                "p": 11,
                "pt": 15,
                "table": [17, 8],
            },
            {
                "tau": [23058430092137, 60],
                "sub": '234434333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333',
                "p": 10,
                "pt": 14,
                "table": [16, 6],
            },
            {
                "tau": [83010348331693, 60],
                "sub": '234434333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333333',
                "p": 10,
                "pt": 14,
                "table": [16, 6],
            },
        ],
    },
    "H": {
        "M": 99,
        "n": 30,
        "bits": 22,
        "fine_bits": 20,
        "s": [
            366732,
            367340,
            367728,
            368011,
            368399,
            369007,
            369645,
            370284,
            370927,
            371573,
            372221,
            372873,
            373527,
            374184,
            374844,
            375507,
            376168,
            376824,
            377476,
            378123,
            378766,
            379405,
            380039,
            380669,
            381294,
            381915,
            382532,
            383145,
            383753,
            384354,
            384947,
        ],
        "keys": (
            'c-l={2bfjmwLSYUr?*??-kG^GbEhy2y$m2AA|eu^h}eiBXbiE%^r(dR42m?7-a7*V0wMxYdK0Nb5h()#A{szcq>M-zX}-PBx%i%6@^jif<zIWRwe~(|w!S+sr*GexFk*jys2KVcd^z|7=(n|W$`4E6'
            ';K##ZW%Vi8`om(lxv$0P?fYTyoVTEI*lD;vZULOGskimh8*p&UO1QB3EL?tl4qP8q(r^4?w&><w*gWHVIJtE?%pX-ywf7q~ZNPaLvgi^Vy)Xf44yN8e_bwkWVHDdj?kY?gItq?{mNQ`NC4S`E2W;4('
            'pWxz#H(}0K*$W1JC`SEoh|PRs5SuxrKP;S<z4h8pV)vWZ*}ieZ*~aO84t}4UdttFW_x%*!@Ax=&y0Z7`e%W)+?~+sIEaeM7oyIndd|}*(?9B@g%cV8j_>qt2unQOdeEMYeh=E7s`tt|*u#F4Zf)meG'
            '@5-szvro?d;lF(0+@<WBW4}K*GI#KqEpp0<Z~5lqYuK5yPgGXrRxMd3$ILs=$5n4+8%A~Cyf63Qfm!nMpda|C)!W&beUF~1%-#3V2svuYCBA6GCv4x+2WKA4ojd18adOlZzH-O`c6rJDOTWs!zTkv7'
            'I;e)9n{tHh+4{@Mn%sVucZof#YWTs6$JpwN_sqJQTeWz(xVf~3@0oal4O-iN$lTQR?K8x=n^*XrVPCV|6Yt!!EOq_NU~zQv6<)dbG+R2P&8+3Ab4xDpn*%TN`Cp%9d&ajqejs&uz)@cH;YEIOe>FS4'
            'ti|<yc~vL3@M#+^@NXvnz)pQzK4MH>^>>T;>VDOH&dN*do25;5@5tM5eKNmUbB3S!;0pV4Y@@Bm^DZwQz~@f=mM<9kBRltIgIyEzkDNQl7Jhn?Z~f>hJ2k#uzjgViHymaa6<_f62d}Y>tLn`BD*wpz'
            '&Fu7Nhxm}4*ICu2+JnXxEV;6X?Y^>y51Dy`UD#22d3!<i%E_!|-!@)-0Jp5Fwdi!gqR;!YnN@4~!ZSD6^35ejH>a1*I19(tF6MJi++br)7f<*;z4^xjFy^}%{M4!&?8tk?HP_Q)4z7bQR}SY#&tGRd'
            'MiuwHk{&Z=4(zyeg$)^aogEolyzof+%s7m!%g5NPt5?~@6~%MjNv}Qf=b9-S*_1s$vOzbC7rc|+Q2D^LiEptp18Uf$Z%gKGO3$Cxc=c!3;OK<QY{Jc27nc>T-QdkSyBF5?y~xgOt-W?~@tUvQgD2)d'
            '<?8R*&AoNjZY%xIqPi0X^j^CB9IIYlfAIc#6W6p|xT(wTlc(9$;f;@c+id)t`>H-@aC!PEHgjO}^#|`7zv98ZBa^c>eaR};-@bI&Bh#lpyl<^NX7*ur^t-z+F8$-w;}7lrOuspI4?8xiOXajaljlG9'
            '%@u9!#I0=Hu<olT4}r6bAJ~0UJGXTW8@273Jr_p9_F?y*uF%h2UczP#dSTA$NwDq1drwvBdsfe7yWW5G;L!^BVCyexuIhcKO=EpG41qCKbKpirhe6AYrE|uxGqWbZp|=;n`EBhMT{A`;9n7ltyag3i'
            'i{ZqEHuHCx%Xj<)H#aPVny;3^Cqr5;U106FbQxBEw;aYDT?OCHD<3z}9&+LwY~H>BMl4wmTc$O<I@YP4_%)0;upN$^+z20>D;qq^?K|m9Sn%dPIC69=jC{Lz)<*CBuMfkt{~m^=^LD_s%Dldp{EER<'
            'aOUuraC+m%@X7H+#p>veYrA3j_otw8;vRVWnm=W9{L7Daz_Gb!;LP%UaBYfpye4bO;jQrg)oK_vu?jw|lrzsKM{L*x=gwY)<tq-r8|IM<IXf<FfTR6upkmZPI5JIM@0+*h%zAkL!>cf5{y`Y_j#)FY'
            'V8J`<V9MLqVNbt<(07V=WLe>Y*=u3k>Km|i(*YP&9lLs{_<GeEJkL!y_C*zJU6{SKZ|UikYhb|}H(~CT{jhv*-t~9O4sBlpb9dZ;npyi`z!!zz9Im^*-&&Zm?>Y>gya%oythM~j26K<Cg+p_$!J$(h'
            '!+<q)malHK_0T$~*!ClA?z<C?4r{RTOq0uahciFC0!M1L!Lg4UFPYJ-a^eQ~X7nYvUbPv%`Kf%){uVc@K7xIlE<nGJK7u)K-*#qjtF^N>!Nx=9;mhgk;pT^}*KW9d^^MIit?CR68?*-I@4I8nwL5N}'
            '*a`<%eGBtXu7Ijz?ar-gH>;`=P7XZ<H+L_E&EMR;;b!|mAMb$5UB_YJ=l_9mmpV?{b<gRKcR|hdV=(E)BIrBp-hJ~rtvt9JmQMc+R<BqH(^lQTcG7+8zup5Q-uo14rY(T$qaR$luuI?m`{DZh{c!4&'
            'dC+(Dqt!n?xcl7$FlqQFu=S(aaP@rmY4f_BJNYS`soDWkzMcY0CiGl#_BW%J9DyT0ZGpbyhC=1iKdm1B`(r~thY@2xf(xJj;lhdDr#Aj^YvmVk`S@D6df~Ah3kJi{alM9&Jr4aURw6K6wn=5Wdp_2;'
            '_WJb9#7Op4WK{8cc^eZW#oN)1#UDh5B;Qm&iEb|b*s4wr)xVD}Dc-JM%zoP(9h+1<T3eZWz+M&`Q2dr!op;0iZ>+lLM|r*QtUoz^wCJ!rRJJMdNql3`7SXqSuXi9ms3<z3-GBA|vGwVjR!yg+VvVyl'
            'wKR88`(4q){G0fcR8_;3+4JQNx5}HD8k4wg+%yNPyS@35rPdN-Bg`^t?6uZDou85WjA7Okz2Q|pO{+4`Y3Va;gPduu*W?6NAubxDwCp1=pYJw~s!iU9J#3M&K)q)i3}d5=tMcLhIRuyW9rE#~7r`-o'
            'n*9C4!=O^XD4xCRukY(S#IxnUnxfAUzpr)IV10miJh$Ej?G%65&pxVE@?V&GrS?9*U6t=^6}+ArsnCY;Jdqrx-DEE0Tvw}^V&t4wPckbfazs7Kl8udBY85N#$~LHbSmR#qQgs(=Jsa{Cs+Fw6UZ^ui'
            '-ORe&fJPPS2G(sdt20Sm&$_?Ga>uBv*(1Xl3{#i0<OyhaQ?6u7*cy0ow>-iswKt*nNwJz=W>3{$B#!cCJtLFE9{$wx&H%BV|KmmP9ACs=hu6V7!YlYl7zvThd<1_Brb2QF@5h(HyO1-DUt~LB4df5v'
            '->?&~6N;+YF?It!gR&#6icMtSLBq{#H~SC!5n3!{m24+_gS8#UHnY#zXx8C6(86Ta<v1>^VbfW+O4z}^fT`?>g*fHu(X8h%ILg+tpP=Vo&#*7mFQCW$C_(mn(52BZekS^t7V!yuTCy~zj^Xo@1unbE'
            'YNC%eQom#)?0?-8UCWlpA@E?qBqqkduWQ%9*L)m2-ryMQR42gi8ts6u^-1viM(g2*ISZa{upB;e7QvtEybs^|Tj8GtE8(-OY8V2zaz1Ynn+yCnoG2T|4?=nz+uLf1n8LcAV&@;8ruO3#p_;FI<*GhH'
            'jARGp=;d(8UMUaoefk&IU`S+_`i45m`Fb8Z9Y3Z{HO9nt4rj*_%jF7tOwP6ia5b@(A9gG9PyBgzVm`d>Urm45XM|8D$SK+v&K7H+{`-~cyY~C$czpxxQP<f^)c5o$?3ntYJyY!0FS9f13VReEXne_Q'
            ')c5S&Y^SkX4A9=O=dg9=YB^4uVNYP!tWoL$4aI{ka~G*=wUKrejE^3a8?<Ydb}2D|Ur;}=-WH>Cx5EYTqp`v`pWLr5g>Bkd<6Hl%eiq)5U&-O-P<<zVUA)b{lJBV_#Rt6eD*lBSD@Jl<EZc&6eq{bC'
            '*vroIv&<X_{n=;yFcZ&hgPnXQ)4EKCb$l7~+P(4tpUsjjd(PuyS*m{5>HKw;E@?NGpNFFSX2bbcP?9Vg$oE4@EPah_fg&g83I=YG;hksyffP5sVzVI${0lZ6vOxKijR%M8AG48QfVrIw1<uSZY#=aZ'
            'u4AvMrdY=M=uwQqm)$&gkG&kP$LHaAr!kN9&c5H9&0fs=ZR9QXV&SvS3>^QcO=m9_Jk6%Ezv&PA6WKrha!<Yftk37HdA-kJ2D|~a{GIR~#B1rB;2o%4M_mJNLA`qV2bde><?4Gd9-7}K-oli*qm?-o'
            'hQr-=nG^A6_y58kjtTYXeRh9%?Y9rQeO`I?*M6^;|N40RPrd*B`|O^*`ogo>-Fv_Khk~xXUif2Sr<Wi6W39F?>(AC|{92#i)hZhZ+u5&*bB4ly#oYzoXc(>4OUUsU!@i1FJgXaA84lC6bVTV7pNfV#'
            've$UlEZ=%At3}%BQ2{NAyoYA87Ny?319*!Puj47+rpW7XP_!xY+MSXe>RRnrYmYRQ9jlG!TC%RYoHwDf{^X+AN6<6(mF0P(*&9&)E*z;hl&^r_T!D-2R)|Y56K=5izj;$#%to-CV&9+FX{*>Q{$F+F'
            ')6?}Euu{Bk>}&UqJ{#u9P3HS`ChBc3$Su~SMyo+t&6e|R>MD7bHyXmfmzTwP{`fe4P4?wK@xd^Sme@$K6lU@t<$8Eq9EZ95lB|I3ViH@#&th8N5IfjXTp9p}<z=>>e<%CGS#<!f<X_2W59mi(CI3vq'
            '6>}s0a)o@8t+Jn3z&;n7#5>kx{^%$CQ}LrVRlK-~ea^lR-|@rnJq(1;*-uDcpFq)0n1QUb4wTp7Q@8>vK=1w*e2bi?w|)5p%mbxikI!H_$g<7{aPqZu>yHs<E7^EEp2W*4-2$(8k^D{2E8->B!SfL#'
            'whEq!NN*WD5#ic@;4w$a_uwH<@^_)D#qosqY6^x-Cygm@K?km|sn8zB$<Pjjm<VkZp^k?(swzg~=qn?kwVFUyZfWQ8p*Yr(L!q_X07<=tTQ1*(mVUV$2+jNk%0OtL)-n4-i)O{~K5gbfcH;TY?W6jW'
            '51CQcy{nHymv};Xq;ovZx^~LVRl9b`%M+d37v_l$?TQO=s8d^Q-=<L=y-n-#I(p02ts0okTDEFpHf?!F6T4xHJDb~OEn7ABi(1zy_w(DRO`<t%S~QAA+D(SqzSVv@E3mZ=^LSi`PD6!IS;vt=a@Kw^'
            'cQmEVcowsuWuK%4O|=}4*MBg_lcggd<!D74ASa>~or6?N%b&y25iS25D~a*+K3+GA7o8DJ^P#j#?O38V-e~k_?6#?K212{+hpOY7pnIcN2BpWcUJtB+h4p`6qoE&6XRDiS=i{LgX7dS+FY%Yhv3cT5'
            '{*S!#R@PtMjQ+s$zhNKA(^>05S;1EDN_Cbz%^MEo7vz7%Io@MDzb-Ga>wF+g#-(d8Oe}^O{Hk09bHo?$HoqvR!e%j^y~oeVH=ssrV;`Wycx{jTo~`4jWuN2fPsom^<WrUUr)(QPD#b~29p1}IIgHJ<'
            'pMIMi5mjQ4HIsL)<cCD1Hc7m?7S(d4IL41cHT-KUt7g|>Hxz7uF}Sc6l>gZc7hpNaUrm8iun^?!|NIi>gVNyFhoA!V+P~Nb<3KNHwF`!Uo!h7q27#Zby%GM$jpl8Dm!f`RHT==Hqs!shsOm0-$9<tM'
            'fnU3-x)2`rg_sWynhX{1KArKI@C#j0D&TIR@F_IH6u3(PJ_+tnI3EMIbIC`*9nxVV;C3xb;Ao`8Flc2IsW@8o^}%qP*Hj$>t-Qu!04~>820(LJW(<H<<>}bJ@0bJ0*dOk{%hP`Mu;KAvKj?Y<HxI;O'
            '%A@zkV({=Ul1cu+-KiwM@9tC%zvr%WTHbSKNr}Ac_WC8-9k(|um91`XT56Qv*0R3Q<hIuJjYiE|H?(Ts)~umZ+^Vd;Q-HVN<hH6;*NflY4@w;S&Wn&T>^sk~h^F4Xm2=MS-po~|+<At%Dr<ENqNZs6'
            'XtpUDC9_>o@40MOtu-5RUA^#A$oBQ(p{&5y3qEEAQN7?TUOOQQr;0||ta!g{RRHx)Xb;rUn!joN@wUi41N}+x%lzMcm^=zkw-^RniWad~yB~zn4TkUuC=aXIjHXp+N%q59zOH@^|L0_cd|B!$zi&Gm'
            'B0r5(^StlaR{33gxlo46@!FS8Uu%HgbD6rx{=pcbuR$NP-X5*a*T=IjaA~O6q5r_XRhQcXd5wOUUs9LYAF=huCh?Ox-=54CneWPx+Dv;S`^M_8&ekT`Kfx6DEp>%9!u}XeM|R2;+GR_vOpNAd)g{*Z'
            ';z-UR_*z^xP8oxe=a7GvYsZa4-Z6bJ8z&da3geizk6-3DVW#Y>4iiiG9i#YqF+_~wyf0h8uk-87TL>H2H~cg+`eM9R@k31c{aV<}E17=(I9SP-v*?{KEZ}okZu#T0_$XFT@0ZhfKUS+2o~jyZ6*L*b'
            'zl1u8I{o+_s1+@!VU<wJO;od$P)oN@vqg}n>nGV9$Wz%7HVqOARIzd3GGiAT1t!zBvcVt}YdsqP47BB}FGx*W%3d`*Si=6tNx=g4FRx6@VJ~I1)Mv4O=G^O7u$S_?)0pb%Phl^lpR=d1zo(v1Cb7TE'
            'F5W2i*T1)~+mHSGC~H{%DCXJ#DDk$!0*DkzR2nEM#jLD=(lYrzOoIA#<$O%Urj6xH7zHg_Xw%S6wrg#S!=H6*qYZ(+(6zla0AB6Z$@=%dp6u+s^wRU)yuZHmmu|7AU+C36`I{Gd_eeha_rE=nf8Ps_'
            'JdwWZrL4z_Zu{4-9!l4HwJ+<KU)&eY@fJDpL2z1@c=jL|rx{Wmfd81P{%V!X^Uar5^EwIp4>O@bp8MPOP4c3TehuY?(Fabj=7rH;e!^Q7`*(dPTGjUN-X`y<<K8t;yT6`(&uHVf&BX%~?SJ3Re|^@U'
            '3%`o|{e1Epc%gI*Y$@J_6Wwta%qZW-_d)L^Y;>nVaum9>jr_plTe0R?#VX|VXOH4+Z{rKJ&$`dlFTh^0(Ae2(jy?qz%cJHewI=Ad{~&i;Z`Yq7m2Q2iamEIN^Wq`Y&|#45bp*PPfRY!FK-)3UxYr?Q'
            'I00JsJ_uzMaPKPzp>zRs$A9uSLeD-`kp2dqd2Jsg=dvF7k5bK=_Sy;$&gHeb&W8=~CF=+BpYve{jDaQ(-1&!>?zzLi^U-^5S8CsJ&ux(1=&o|`3-2sf?7TZ0DQ5ik22A%`)e*XTdmW+bx78LxFE3V^'
            '+Pn~l@<PT~d4VcelWbK{n&dKuc`uN4<4ge@1P($`>P4BtX@ELD@?@}7JF0M~<0_oh_CYFjqM!*}GL%|4uv)IPlv*w~ptj2`DE7g^IQJzl^czW@oA3d0;|eI*ajrmaLV^;Ha}Eg_vhgq_iUW)LnuIv5'
            '`mUxyW-vIot|e&*m$+?PTrthe0J^PlMK|&O&?)0!n+gtiN!`Y$6sE+dHdBHLvy3UK-U64@4k{C(n~IA546f>ZOx!aAbfK6#!POOeIE$NLf6sDl9=*Y9`&!~-d0Vzs{H^xO;z*P2=F@f3cmHI++Nkl<'
            'vz-ypq}>46WR8Q{U1q{iZ44B2Uk)o!NBpNY!&E*5#PfS#lc<o2!u5QdOg&q{TQqT16|{}vYB&gB$mE>ilEg!V#Xv9z2i?;dD`@DuQfbd!E!8Y0lvq&=;fZ*_6wBd^ag8HzhExQ{X=Wg?fB>9fydqcd'
            '?D!u8paq4t(SNvEVT@Ke(9yvLI+lK~gnQ{<7W^N#(unhkKL`${-_g(LtUn(X9LmuB1wUcI|AI5prEy>oo)p&v3-;6Tf;Qv2BIwM5Mp{F}Xq%3!D#D2~f!7qOz#0kR0;bcsQ0qa{1(R92B4mBURd&>c'
            'FnS`m+RJ#q#%l<$(Tj7T^+3JU?!`;U7I<Y|A6KCaCyY0wtF@+^zZXxeJcH1%H$lg%tpi)-YJV2hx%pp~YijO(UTiywd7_^06n@3)`LQ~Gsih{HtmRS2sy9xmnwL9=3vT#F@qsmS4(ySN^a>4M@d`{A'
            'yaE;sJ~(;I<zAj*b0=4EH75^z{H@|jFAt)$l*_GLzrdC8CXj2ZZe2UhvdW~bI9Y~JH46ve5@!Y<jiyXRtAjIxPa^OkXv#oQaeft5Wi+b<N;m}bt<c2dG*BGUoCokRMGz#kDFldxm@--gJUwAYdliI1'
            '3C>5r1=uP9o_I;1$ff@jLW$57B8au%EG$?Ez-Hm8=^zL;1h<Yys<)zv?wSR+DClr}CV|h1@vac~9Jg@;pOI(jDwB0}CU|?nRQV)<-<vUAdkvplzKFk+PjW@&9dVVnA>5l$Y&N6NZAnSdk)Gi(x}g{8'
            '0gw>zQlEk=xcV-O>(ZRcb8XF^Dr&n%?m$@{kJZ{MZgZ36-$4U2)oLay6shvdJfXxItVVz%wWom3ox<PLNQGP35fhArYb#bl#ih8Sb0+~N$0d_n2}Q?kObu6Q04<@|iV?SM8{B%4T$kC+RG(*+8M=rh'
            '9aTujz}YYioNTVq1WU>z<N@@#xEkPqPa!g?NhymvSddqgVZoed@;l6Kh0YR8IfVFz1du@`vl0Nt!h-^|Z|w-fisB&H$}-!PU^`?2Lj;!rp=2PZ{p{9hgYXQ)5C2EOOHqSoR8<ToA_B^H98@|p1_Vcs'
            '#JFW*z9%vBd3~gHtuulqpA(9%y-q=>y@ALItq;fH8T_r*6;nmF#)*<mkr#Pmye_mRzUx4f)17XuH>M53Z{kHiC-}|(5d8L3j@4j%vZxbvvcD6J{79YgqCA?@WF$1uQ_ZVc9wf^b2$yHoK1lhUw**YZ'
            '%l+$2Je%exRWSUx3eweeCVi|WxsA`Jxp-0OViszyLIXaZv~kc-9~5bt%v99c>8Q_HYjAn0v7>^QA7M;-j-moeBpxqu28rkeN;6Tu5;83#-e*BH1ni!{Bp~&lIXL9|ATL=U5bPGLEZhMsBySe}BINR0'
            'y1{OpA>0UXYjg0cFuYg@YnbTac~}U#_*papL<17iNfv%409-{3gWT6MVgSMvD3K<~93syRqJk9Cy=-bCC3e9kgVjqQ`wz$aP>u0;4c&MH?@TrRB0<$2LduZshy$A8!}4Z0anO=(z9TY<(u3~vWh6E+'
            '8%3B4#9s$&5XE)wBL1e~55@F%@^%vb#d~=pJK3aJv6|C-19E?|!9ihir=XhYnDFZX@re(HW2&Ngg$S>cr@JTs%$AWnqWA)$2V{H{03gQ49jF2*0C~)ps0`WQ<VJIm`x|L_wy+zTafp>-gm^JcAX6AP'
            'VNz4^E+sNPpb7-Si7AG`g{Twv3z6Y!oN^KR4N5qi3_>VKuHcXiSCCL-U{V6=U?JIO0L>(>$}*W8l7R?KffD9%!0sWLhdTuOnSLP95*7xPl8FiR7O4cXK$k*;#wh&>e;QOhU;~61)nCvy^hqWKHCg~l'
            'f0ZW#{P7U&Ar*Q4A82>A(E<LG5m|waC5$Th51bX*4ReIIN56?00F?R|3GHcyx>DFbLzDOh&@8L~8=vMH_(JLjShi`H+j)U&#J7;_=M6{x&#E_8H1~7L`!vw=TODVGET?%jPe8KX0;2y~;~<JE|EqqQ'
            'qG)~!gCUxYgG(~yA`+S_FyVcC4$a2dlrCOhqT^Pii#e>(AngQ;3iZCa^$HBVYqY>=*iN%$x(rFcNg8N)ECWMWV%LrGUkUOb4M32N1V_f5h4c+!-Uh}DZsjQZ*||aHpn$<M5pc_#DH&rBL`L8v1M&`!'
            '{#gVv><}Cs$^pxqH<SDSCmw;4<KqX;AV_!?&^iy8Uj)HL%0>9o00ceRcUrP3x{(R66ktLk{)(1w3!$~ZvQg_{s;coi2C8mN$5A!r5dm0J@hYnEvQ$*<2|R_?32&WLK;f;)Ew`g5>58<XJV$r`25F>N'
            'MGT<-1g<LeFNgvB&v~J3#J@rYh!oD2^~|gWmw2&A-|ok?^d0Nbs;9~~NNz=H&*h5dWFJB-jp!8EpefSH_RzJ(ZE^vs%`K969CWavpmQSufdN3?h@y8fqPV0*nX4F4*R{FbAS>GkwIz!}s?0H&ljUK&'
            '8xE$JrlHS41;9*@l=3u#JfM6Yh<bp%2tW&|nPn6{<nEB5+0Tg?AeSL-B~uaHVtCpH;g3Yf1%a3NKUBlz(8wuDCQ1lnk@1fiw$B7oMnrzL7~!RF8U8@=S&;mMyI?w2X<Q}B#{tibkRt;G1^_)@KJL(3'
            'qaV<Er~%=V1O(U{i-`h^>43$d@fvVd>q&(`XCCMPhCw^J)sC1L{1M8GKau$xi`vbxD?k+RCc{@0_SY;|H|)b00ajw0Xn@ZDgedp38oa~H?c{BCZ8g<uHP41*lL^9=vEtPXJ$=C(JdKn0$D0}!W}yT0'
            '$pNC68QF|h(FWoYMnQs^65~M)mdFsAVT>4Y*R~ZKdwDivO|e?Ys*j2nNm^(YJq;0;nnE=|h&>tN0CJk+FbZgLdEn4Rz}vJ+=?CH#3Xq9}@Mi$Z&!Dhd2JZj+Id+T4m5}yXp!yKjg_*68@%I6#-|`Z-'
            'Y~rmuxfL}+4Qh!@x`&Cc2BAO|AL#&A%T)Fu-78c#qXj^ZM-m`8GO6^i@vEgV3bZz+(6wiDRT!f|Wv2B32B_++!{|4ycQ71P3=E0jKP6EPC<1r~T!OYpp1c!1U=N%%){By2BGHi88PtB`vG$YtB@_Ya'
            'f6I$qBe54nz$^Fy{a>=)NM7!y${W>EQ@8D+2xv4+_~`zZGaF6dG{87W{CTw=Pypt9wo7QMl>Hb1h&Bd9G&KDLzGBK?i3W-QtO26F>vFeVGCLYlKu(#XD^}7W{&#S;G=qv}q<-Rm5hNv&BThYq0?W`a'
            'iUU#qtr|b%eO%)|Cw`{F&xrLcVPIj^&%#q>3W4zWz`tW0K}Os|h5vu;f`AJCk5q1j(yh}5*9alcREjKPSc0R80z%d|DFSqAkeC?ND*9#&2+UGc0(=6@dFjwlVymibhdf|CXENQIh~%JJ_zp}lt!+4}'
            ')-t33-5N<!VEu)N;1Lu^tpn8poiMzh3n^O<y0_l+pjZLmO&-PzaP=(~7t$OU6o8j_E!WCEj2z$<??(=ZH8{^2*{RzeMh<9Rh4o*u(GV;HV#P}^lf8lpKn(N#uu#W-mDkW>x>Ltsx|gto?zo<6dU{0F'
            'Ej?!Ho*KhL)EwJ()O;Ivl)0{_w9st_-<sKu+l~3LRF5pvD{Y(RTC60cNgm6>u9@Xw@5gYk5higH8Vc+JacTvj{@~L}suDQuP&7^j1A&AGD?yKlNy0)SiO>RrK&z6V42(o@2q)f`GzPzw1S%)x4^Kro'
            'E6FfYB@((09#)eWi<0z5f~0KaG_YIk3i=rhBu>a-9BCdc84(#m4jc<5&XM&wEh*eIvFoFwRidg$(R3HDE?l7)+^1?7-+dTG$OcwN3<ImTE>z5T?C^PekqK1iGrSkw*@O`wtjT!WSPkHuX%9)sWP7Af'
            '-WnT^yaPTJe*^=9KaY2%3=Mn$8bRzhTq7pXx3h$**|T|`X+;lk^Z|Jzd2KtZ_A>=)R-MZXnZNcCsTfZ79%*P?UxFYoei1CrtRpZ-$Hr$_n;aG`X_eBWMTIFnUK&l=(GoxHCQ9veG*M)hCK4rf!`yhO'
            '*)lu3MC}w$6tQl0qKH2y;zj%wBc3k%M=47-ytkp|#p;)NmX=J#48_YrHPAdq!(@oyU^sYT&5}5emVr-&11@Qp@E8^V77pAXK(V)qCYnsKK^+7Q;le3JXz4gyLZ}Ui2+_feb|`clQ1~bsQG-Sl5=0X%'
            ';m;6DjoMClDuGW<RW6-H;|5t1YElvr;dCQkNo+?;DQLjLjaC&L5O`dr0sC(>fHZA9L`ON6wv7>CVp-00L|;>Vyb^QqN)E<>QR1QvyBEEI^D@Rk<O3uD)B7ARugAWoBGCJoNWhzlmloFFBv-926bx-K'
            'd=2UXX{|ZA0piIXq=kK`Ab1DQ0{CT*uS#_`X@PwL-GCOo!t!(@F_7h{PTqY{#VcG$oSZnVItEu)s!2<=&hV6GW>v5hxT#6(psu*lbn6&H!N_9KbZ%1jQ_-Xz%{P;FG-c+ye!iKGMpJr8G@ddWC*t{P'
            '+ju-*>Eik+*-iCR%HOnTe%bRyYO<_Dnc>7riY$$1r4VQ<<{21yI7kEALfjy<B@P_v00qIK#I~plO~e3%d$_6*(8wa;fFGd*5dcIHjFuPyO}(bf67mG4twsqSK&}N)2Ki3`K|>e|T1W>J3&^=hG-y^e'
            'pqrtXAvQozvE(HCf@oti6PZA#{3j;3MFK#nFL~erFbr_jrLHOhO#?;%g0FE31JB2|Wo7sR*y`-7s`DC_hWO0_QbFVd-kt7!M`9591gS=MW|JRuUc{?fkKj#cZ8>r#wFP-Q5`?Ze9sD_xtAT;Z#XwS|'
            'IE#jm>&u7)%q!Rmw){7Fq3Pv~#6XA@-i58d!XbEDUhYEGa-?}dMi7Y2JSO$XU>4(UvIb6ONI*o3nkQAis2~SPAf9i>i3FmhW|5yLHOr!jQoUg|4lS}1C3=T=qC|Pj%r4TN5%IL_ZTR_h|57Hh>UOHH'
            'd6BxMp2d?n5eu9cewTnGfShJ|LH=tvHI{~R=27b75|=^#J3li)kmeQzy+y!Vgdl|l1aMoFuUaPc1I#hQDSb6bO{(xXS|#~6sQ565-^19Tk`7}-rBek`fyZ$wTM<kg$h;Epk|+W<2_k1iQA7WRs}vSG'
            'odC05q7EoQ>PsB(nM@no9yXGIX8LLn0;phEOIsF6K&h)^2oMPbA+Qc(kH8n8M=p{2M?R&Z(|a4kMzwn3eHs`7!f20P&}c)7(2lx7o$-F4CmE{#XqLIMm|oC`udyR2^?59+YVH^GHX!~Pj!t4b<O!!>'
            '9H8kd*oB#3#CNF?eDJ<%j-@)gkOu6mVJyYn^bl5ID6XGwmZiA)O_FLfKMw;T<s%p5n<*1%Amt+i<VXFKSsIPz=#As?l-@R)NGbOs4ZtJ9&w)Q74U|5W7FlI&>l&6<l6DLk%ds@YiFk(49PAEr3s<Fv'
            'P)no%oIb=1;U_Z?3IQhw14c*qah3R9(wk<Y0Rlas0ZL^ExFGNcv{xba#-CAnX($1#l=3*I5Kw)F0TdAuhlXlTTA||kID(G-YVraEx)N{!B9AY10&Bnm4fxp*P+Xwnr&k<+^e<>Y8bI;q9N|YVfLtI='
            'AHz$HV(=*x4Us5%0ipq?D|TDGfvDfQ_Yv_x>^r<4J#vNWLhmySNz;3WUZ8ldXi_!0A^uuNY^TUJ)EQ_`y_ko{!ah&$$A)89h?)XuNbuV+7t4ZG*c8yr^DI}j{O?$yZsqQWTs=}S2;!&(^KovR#0b@}'
            'q`6T>G@;E3h~P5BxSfUHz#F6m&0@^YX@Y`~pBvNNw4XHnl$|6QNZE*g8f8E)iAU3B{dhEAZH<F+uNhCt#{_D@pRlh~+A}R;rEN>36)8%S7UX!EV#F|oH3wBeGYI;?2*^P6tpI<n+`=C*AT8h|185>i'
            '6|_+KGq@5;3JaJ$qY5;TH8cWOh(7?CF_Vat3~CYTYK2-rs(>6%$BBUV84n3Vqg71(pj*Mo15gm)eFaNs|1s%9RUmNjjVPz2=O$VL6a*wUn`|Hn0^(1BL0(WL{2_|9ze6%m*GD4gij6ks4YY51WJ_QN'
            't{|hEk=Ln#h{Awj=DmlvC#+X65}fW*69!g=SQyZ7FTE&w4D*5ig$fl40!3LD1i_C%Yj72cfppK37{m{w40yTAkO?A%bJ6xk@|I&pIPsg(vADWG#w?~y;#pFURYMHS<SD2!lxU)?HCn>b@*Fi@Qjo7F'
            'ict9zrEb2BMzAOvFV#zNFzY4~MS6=wc9Gg4noX84UWD(sqG_X-70s{zT$xDLZC~H=BBdpsC1Xhp0#XBJcpiBH#}K3jh^>P#ODC{@ni4VrpkSaSM774HzzEU~2)P|227@0$g$T?cgsy-zAPf;DSW<#u'
            '(FkUPiaX>9QUeia0C|B7V+4obrvpJ%fNG!x5<{*r6D)zPP<6;?fCwVNq=BFhEMbuUVK}%H7=EY*ieVG}I@$mOGZd^yRA(3jh<`WKg~)JZ0@d4zJq0~>1A{=14P@j9z9KK+eSm?lJAII?j2=`^b;4Md'
            'ZK*bBk0C3&QbqeGYFAPaa3x>@^(@JO`3}i}{Rzv~jrhA51Ww{_apB}%q~bsK3{Jfkou;BdD=THvP`zn9Y1mo#9T)fWufiBpaou!NGKCGYPzbVP!p%oDa8q`U?dR($H&BCUN-aezs5VSQ(|SMzo$P3i'
            '>?Wc)@EkgV(kIeNq^M1aW;yA6Yz#+oEQ48I;0G<L2q?=nDhALWBCMJgQUb10`y(WMs`j;z^g~mq1d_l4D;Np^br8Z*kOv%qGZJLJL4{(*C<fIc89?$2l0wITAP_`Y`{54advxA-W{vV)X8Kn=Xj}v>'
            ';9x0a0}+@)WCKzIP8vW(Att@)k}V)V=+a>OR3k>IGK^B7#Z^J3kXiM8U3DJuRoxjG5W!vqk0=1^g2?cI2+kuBn2{9}b*LD4r`8i_OpJTc78)H8f2}iVLJzWq|Dfi^c#Iz|wonk@r?wabC<h5W@C3Ty'
            'ufWmCdpR44;5b==ysa4WhJOs-+H!GKWNE5)m1S`~@+CyTO&)^^lZc>25^Z5Qu|XbkK#5O8V3Rkr(>}662@yg4IIcEBHc;Egvx}5RkS64lSW9UCaNPWcJ<C|K6u%;LB1J_WT7qQ60E>u#YC|jnaEViG'
            '7^(ph0R)+kPETV&Sr|}4P$Q5nRKlc(!1jm5VCV~i3WBU+MiLmaB!vBdz!3(r9y&rQ1yDZ(@qOSB0wqx>^XYs_P#Xqn5C&RM5z@O&M$sXHI?z-|4RFBLUjTj38NgD&#&Dp{02u+Q41y(`Ya{|@=)TSj'
            'KsVqZ5eTaxE_sh(Wq_ZbV{sTefNG#;y@40Bv&Iq;#D2gB(7iP@I{m3Sb)Fz&crV@t$^kM#M|x-2jqJeRu%QOnWyA+wL*=3RJ(h<YjbU6E_PT%x`m=1+%5EB0oa_Zm$Nt}Cp<xiz$cUxD5Se8OZvfBH'
            '?9^#w0y}*MPMc&28fPhfe!ZCLA`_@?I+`?*36kgr^c?gBDq4aZy@=dEUGjykePn`;CNjZ8!p)J-Y0;e09%&XSX<cMERuM5lEDI4fJO`P;p%Op~>i}#@OG2HNASerDSO9Y6XZ-OQgX*7L0+t0qF%X!8'
            'OwCW-olHL{aELOK{{j9%gFp$*K}h<6Ii#|WY6B_{scsB7ff_|<34}&Wz-1r~;a5O`B?zDwp&DTR2k$#=Y73w^5a68fM@xv35Ric8M#&sv<6cwaq&rdag>j68`cZ5T^}ryAOvbD=(FN+r2V?04Lu5Mg'
            'n;!d-EJ5T$oDJ0(j+!8>XK*mONa_<($FM6J9R4J_CElBy>QrI^{6iv?DAAv}Oqyg2rMn;DcjBY5JK$xvjSH_}95#HN++8>in!8#$4v2jsW~kONmL*MZ4@9s)+y@gZDh?XQn4PK@6MlX!76&<Q78M6M'
            'Ciz0F0rY&=&8Hqgj@~dDPm7jl6Imw=5&n>frr;^VO_g;+Us%+l6y+e5kF4Wi5TG0cmXLZwR2)!)h>So$0%0-ubB};{J|yz6J&>sliPu9WAYRYZ1xBV0%yfi;h9aRJ_5(s+K(BZtWB?~Opz_cX63uIw'
            'azZ6bz=AGOrcp>%@>W|Y(2k%ppojdA${&~m8?QtKB9#PK8&Wmkk|iWxXy9K8pf8MuOdy;XLT@$2An=}`;$S+-LF_98&yGz*vNDsism&1SkC(9{+c9p{$WVM#9fJVn;31-e&L~o{E8e|)lDeiZ6BA6w'
            '7kG;Jm|hs+r()PB!Y%<;2lf_p16uSN<f=|~Nt}6k3-SG)lf6r5n&B>xSe7emMNCtTgDfJ=tX=pQL3Yk=s0@OjVNCH;4JZhZ39vno#NrT{Ac~%VhWu!pg1}F!_2Yhy-V!YW5EEb!_&M?!%grf$tVD^V'
            'n-v*`lb^zdWCVR77!i^K2TgzsMS${O%j7@#y-Zs`xz*JR3kK8;>hwz))`dZa12uN2)Z+o_N{G5fUlST(Nf;Q$OdC0<_rlJh3}qwe1JVw9KS5ux1ieAr!9z|6zAq%xht(jpkvIg+<G>e^5kxr%`^G@8'
            '1!R!_VUOrmaft39V1hVx38+E@{KnOYC6Ec4q9%Ax;`{Z;45|>ZKZs0_H3P-Uj=YOZV52mk8;I=06wsaVI3>dQlZH?|f+eEXnfe5e;CmL{lct~#HN<D5pW(`0lmjjXVoy?|R*^9Lb?6M7_}7q7om?Je'
            'PVV~P9p5hedPQ@mNDmWh0WtxzDj7P1$W{sh424~m5{;KNBTvvEg+q2qjTT`)AWEJfT4W>sB_@(UiC%_wz-*exE*0&tRm8fYC(xc?e%ktz<L5W*UIbYsElLf~O6PlM46__EhJhXM0w%y-fkwuF;|`#|'
            'Z3+3G2d@!uHB&2u9brk`WErvpX+lsJQ1^#k{`^b=VXKJnXF)4aW{Lx9ABiAXs89=d9XY`WTSYh+;SS1rZebaRP7Zq*;okqp1Y{A21k_Lt1bIS?2`mYzLqMNTp&Sqi;6P5$CH@bKgSd|8ilZHf#j!Xb'
            'CUBmL>U!jD@O3kGo|qtO9$F7GxtQc2YbfaoHVv^j@W$e(I?v%fI}cH_s52D?UFh@CC&?4MEbvjMQrHHsj-`49OGIu?$Lc`Z6HyL~=zkzvSlM^^;AP*$X>j5-!ZM`31U&(ht3}c<Bl}p6^iz8vOS(k|'
            'p~6z)1ufeYvD{|2rS-gK#YJ{r3oH){n);>Df@XI8cwS?CUr^B0Zkbou)NEf+(Aa(?x3H=5yq{O!>8<3}%^3(ux3tAGO(9v*wz21V>C%|TBiJy+M2I-pCy028X5mW&u3>mUFi3<Qu}7l<#8I5u#flfa'
            'I-mr$$Pha8A|R*<t<V&NUXrXJZgVoKf{`I_bq%dxpii>3u%2Y(AcNNg8Hg!7g0c}!JHm@mWl#V}HFSnNc;$`Q(-1U^=skl<VWbCzA$E$fI>fz5066&g3kn6o9>1xfRhtL^sem~^0T3Z6Xq>>WDxbt='
            'L1Z?X0zK=yfC}EiyEC&Eqrlm*p+p5)J29g5$jHDMK0{Q{8C|N@9`A)31&ZuO9~M7PjP*v~4Brc09PFj8vHC5xB{cJ6@R{a!wwdKG0W>SobJU*4KgN!E3jVEC8s7#U7e$7fzQBrPwDcsDDB1OI!XQh@'
            'Eo|4WL=?2Xqf`{Msa0kcwoKG@3tIaPqlK;QhKb@fW{cdymS*b$T<ug?tF`(>Uac0&i_zki-W$NPn-&d)e7kO&=NrrX(zcBwSypLDmWQtnk{-T1%5sDj!S)14n~1a!^Kha(3nw(<Aovk_lYpxVkaOi8'
            ')c_G<iAV@E4}ydO0;R&E2yl1?e1w+;4drmJ;t)Ytw*mtH@D(}V3UR+RSoBK3qP{ULff0m(bO>lpAG{DtND30Pi?~e$O+uY8!9SVNR2#P;1xP9jB)vD{GO&fdPeT+R(MB>bZ2TD0G81@yB_Xg^lF${W'
            '8NNaCdPdO@%m!Q6v0I2$V%BW@fW=I{7m&f5C_yGE0@5`8y)K5qQ+Uq?i2*i^uu8;M0eS-zG<b^MpT0(o;~CU1U>^pIupOmFvu9wG87_VhqD3!Kv1QK^mc{imGRI-^sw{HM<QY-sL`!Q}sgY=W4oYQi'
            'v%&0t0jKto&;'
        ),
        "fine": {
            "29": (
                'c-jTQ_dntd007{#%1Vc<P^Yepq?{SyPkBG@&+k7W<LKJOC8-plyGwL38kbdsNW=Ihj>@Kzo$)@;p04i0VrznC7W-jDhHj=e^|eD*Ut)|$xWAI3BX_oGv6g+BrgSxO10~{CtXm!{o@y9bM*aDkz_L`Y'
                'KBUY2^%`~#B?47(2%@c&=dKi<rudzSn|p-`8RP{KXxGssch+q(%Kex1E;;hoajkJPYfn{Wlckz`O}hfTT2Lt)#EC4?E2gyIPP#{1qu`b(d=+{QTFc2~PNb<<Kz|g7d1``GTsb+K$fZX4eF-5CoKB0S'
                'dD8oActH@#_)U6qf_eeGk_+x%E|L3VtYgG;Wtv`>xBQZ5>@J+yE}IP`NqQ=n`U0vM{&EG5aPU%LUgtFA#EBS~LRnv$R9bS!POkDkc4;MhZ>(rtmpe5L>m126uabak(7Cr>wo!T+s{7rXwXq3REs-U_'
                '7agy1z*@fpkXdH*RDd`;NuE^Zo3C>>*(kjj*1-lJT-F;$3p(Y5TS}F|o$_N0)5=Eh+dzC~)xl}P%t)#4E$U58Ui)643xh0|bz8qs6jsUhCGKK7nsryu>MC~w75AD#Ww<Uf8NKDe_s?VxQ*uP!TAv+t'
                'yhc`UK<r}~v$UM)#irGk>eUcdp(AJw@d7&L&|Ch;TIQf69l0Ub3n+`Xu*DrEX+^uHiz7!kp#8JWKx#fm@Ax6&xg!5#7Kc{AlA?Nkr@F$iH!~%?3Cvwfo|l?vHly~>iM_Y@rRh}PSi|6PT+2*ma2$W-'
                'z&{AEruCvwA1=~`XEcLmTC%UlaHql8_9w)?5!?~{MC~DSM+w6==%E1Ra~3ex;@$dk)=~q%qiAY5!@d&LD@r`D#OynBgs&MATguG~!5S|2pQm=3Ab*wF-5byY4_?uptL8`1CmQEFkO6a*-&=aC0&P5g'
                '77pgj%F){=P|Y=*OHFehHn{rZIiB(hKF;zT84(fs+tBW_8mG08CINFIxc%N7`%7s*HFt9y)4l*cm84%vV%FZ#bGP6L4$>0>DHoC*%>3Qs9H%{*=}$S5ehk}6?ysPGI|+hNmGnP{q4B{-ma!nO1D|9E'
                '^%v~S*MDfnBz0G|Tn~G;S84}I%uqhvl|CFG4jmBY)iJ7X^*763ekwCfAxKydJETgywN~Bg%Dig?vm#f;K(rW&7;KX046@gcc)0*E9HjN*e8zj(5QV6r5Ds;a^_4vFV!GCvV-_O<hgByR;P6b^6OcZ-'
                'RL$;7d*#Iefw<0ta^^UE;vVOvlU?0q4rjGaQsL7lw^^ZGPjLQ4*70f_aDu*eW=066R^;h)nNwG@-GP0Gz<fKgT%h`qhot~D!ui?>V<K$?v~?BDdXJ&V(A;^j^qwp|Be+BH_HVEOex7qHddz^?Rb)&m'
                'aKih7>*-V$J+o6qVE>L{&Lv%2U^F1!H4EomLFk60pY}rEd2H`f-ar7!k=G7WiGh3Q^mEFSvDU^wQBI44I`S<aBeoO*a~Of`vzmo*F~|lnJo1FN7)ae6PFGJP-(01BJIV{ZrSY7V&U46aKS}MYF`Qwv'
                '-bC+I{%SYUXpEBH*SC+Nw4Jcs?oTvI9hX_WA;kGsh(SKqgM3}jlr1-IcOn&M(ZF``F)xN=EbQn{9^K3x0iq0d(C@%U3O)biF-!VyxBiQ(2fa9y%$7zwwD7P7ay)_OU*uDtv(3HnkFuCuO^NI)RupX7'
                '5*A5s%Xu!$o`~Rj#cCNvrt?N>^1@Pf@K@>93x3W^;sh~6&%~?C+6514Kuc;D#9Q16^X|sA^#)^GX|s;F)m<!9qmG`D5>1?V5qBC!Zw9094j@kt2)DV)bXFa-V?9>H$y$<aA$79@LitfLunk-Aru;P{'
                'mE)DNLpbmwMW=`U4~8clFa'
            ),
            "30": (
                'c-jTQ{a@J$007`C%0?1jT4hlyvR;{LebdW-bAQ8q?kCyMo6!ql$xSbmlA^k0l}ZYS-ppHuUe=XfMCnS|J<o)Z@mtSi!7&r_Tj&TSGf??*+`<89Y=fU92w`bWs;}ix0Q0Gd{B!b!;8hzFsY;R8uX7a('
                'fW=6CPC(anlyHB8(}$e6M8<nbdTshCCvWSz=5CkaN)qLZB#VzI{{6sAOh#)4KasAaP)`(d>3S*kQdO$-YiR*z7U;5MdfQ(utI$KU^q4R=bof@yEcA5b?+NO5$4U%afK2~3Y^`v9gHIe%^xW!?yvDBH'
                '48c@=Vw2E4N!6a<cc;nA4)DMBrcp_b_aj3hr49F&$d2HG=hnsVjD^Gezvf}iNxI;u`I?8nouM8{Al;#?lYP`wPgU%mFd%HcR<$Vf^;bUR_ql9gCpfOFGc4g*{)Yc<!BDt<=X;SL^lJ13Dd*tg>Uz@?'
                '=6O3S;cf07#4azki00wb$tKY-bh95=Q&SdoRD1LlM^dN!7bZCde23{h$%-E)`2EkE=kvz!8A@a?Y=6jFnnAhdGG>;W)O-0up>mBGe9~lob>_+Y3F}r=r>UyLO^Qm&MZ+jdu+C$FEp<aD11;=8Vaijf'
                'IxpSZBpE-H#0}tC>cyn8NF0D#)tJ!@$PkmPZ*P7!!{-uBebY4pPCok)!WI>BxiIrm^Cv-*S&5!~f`sh(njn^YRh#-uJ^q{_5}~!nrQ4OZ$JU`6n)nv(V!iCyq_~oKE2HJsV9v-_AZp6>^b{vn7*Zx~'
                'e4<)qz&#IVtvS&1-*TN^hIO}c`z-TRK^RlK4jXcXTw)|jY5P<>8KT6$HM&oL86$mtl@<@w2mS@`_OSC)q<afxl9l%$!D=3=RikkAmmDbz`HRzN2tqGiucvGk&kq%DTZQ(4K7RU6yWALbrRg4l`*q}*'
                'EnDG7GKF<M>H7$)Y}}m3bt0#`XxElf?HqX+f1u6(6{zW-fgSGyPZwq0ee$BB;pm`tD*~BXK&u^9UHfT4&bu))ZHe7-AV!SyP;w?UW+Ykc*klhj=1TuE()vSBUfF^z4q#HQsz@hhRs;IBD{kb76RcH^'
                'XSs^k1TT6N<o&DK`&E?lzT7$pX^VoMYhcS*p85g~Eztum>PDjQb_DF&CkuKTj<<2lxuzo>&aqb6A;WZr(5aoQ2(w(tFETztY|3=`PC8%M>hCM;vOsQ0&P`gk8#j_FacpL;BugfC88QPRkSy+#7X8gD'
                '7?4)@ltg=gFxCOiD;tHg;8{O#dR}#~01SH3Zf{n%zja_0b@#yFFTRghG6N2*jgRQy!!`alyi3aD1Y%~HJTG}8Ya=e3G0%TB4@4m9aEn$)`LPPU_ES%T<*6~Ugl?B3t^Q`Sph~pCaC@j{@wbU6;BGI9'
                'O_dJsr^OVEK~F6^g}*Z)jdPe^ZFr%hpx;-()5CAZ5%EB)I7FH9H_PleyD4K@Prfmv-5Kbkt60-xHfNKR@S{WVY>m3mv<p=&X5DcistYt*0$e#OKaLTZKVO*GW!?$EF_;%i!kz?$Ha*>%9t<{UGzj~7'
                'ZA_eT)r)5T+3Bk0i^yHE;(yv8Q}LQuG;hU0)9(Q?NBZDre18wp{tr>idS~b6M6EF18Rqs9G=)olZU8bFs9OVW4&KBE8>M`lU>h9n0}~x-;xH^V2i5rNL-#FT#YHRgFD)v%&x^NmtNCt%j`!LgA;?qs'
                'j%bVWd(Q1sTDYAgWI;dN!1NB9Vh=i_r6nKVdEB)}d_=@vV_>z~d*Qr5wt++45u*j7D#;CL=i*JTved{%>)Kx1)D0g}xbBhi*<PGQg!||wNCY&^$O~7LaA<qK`Ny~fsx(%6B4yv$2v)wXz3j<Zv$KJ`'
                ';E)a8`lPz_f0&yV@&'
            ),
        },
        "sub": [
            '233333322222222222222222222222222222222222222222222222222222222222222222222222222222222223333333233',
            '244444333333333333333333333333333333333333333333333333333333333333333333333333333333333333333444334',
            '244444333333333333333333333333333333333333333333333333333333333333333333333333333333333333333444334',
            '244444333333333333333333333333333333333333333333333333333333333333333333333333333333333333333444334',
            '233323322222222222222222222222222222222222222222222222222222222222222222222222222222222223333333223',
            '233223322222222222222222222222222222222222222222222222222222222222222222222222222222222223333333223',
            '233223322222222222222222222222222222222222222222222222222222222222222222222222222222222222333333222',
            '222223322222222222222222222222222222222222222222222222222222222222222222222222222222222222333333222',
            '223223322222222222222222222222222222222222222222222222222222222222222222222222222222222222233333222',
            '223223322222222222222222222222222222222222222222222222222222222222222222222222222222222222233333222',
            '223223222222222222222222222222222222222222222222222222222222222222222222222222222222222222223333222',
            '222223222222223222222222222222222222222222222222222222222222222222222222222222222222222222222233222',
            '222223222222223222222222222222222222222222222222222222222222222222222222222222222222222222222223222',
            '222223222222233222222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222223222222333222222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222223222222333322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222223222222333322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222223222222333322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222223222223333322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222223222223333322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222223222223333322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222223222223333322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222223222223333322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222223222223333322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222223222223333322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222222222223333322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222222222223333322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222222222223333322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222222222223333322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '222222222223333322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
        ],
        "order": [
            [8, 12, 0],
            [10, 14, 1],
            [10, 14, 1],
            [10, 14, 1],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
        ],
        "tables": [[14, 4], [16, 6]],
        "r": (
            'c-n;;U5gyYajLp!XJ_VSceS^lw>p%(7-NhvLI@$mA&%oXjzb(mh(ib=j$n)kMg(JoF(w!zj0wRHArHY%A%qY@9?WqFkq1A7;D-?MkROz)>hIZEY3{nGzpA>ry6dBB_QuoGm+)tJdiucy{Nn!JKj7Je'
            'qkqElho?Wmr)LlT4KE&_{TIG?!r9Za|G*dLXFtK`=Vw2{XXg(u;aBGm{|29&Kl}lnoj<sQkDgL?{`A2sc>Lu4D>&oq{^QeEaPo+<BhC)a?p?zEL&^>wo?OD=gX2p$;_UeT(IwnFJ-mQZ&hFnkxPXTz'
            '`xkI_OxdHOyBF}}aPI=19^N5J_itaoNBh?=;Nv?tF5%hT>zDA!-mO>geE;@q`1D}!HGFok{~BH#9#D34cuCpu5AfO1$zS35@xAZi<D=7W;nDHw7l+69UR*yqeeurGz0W6y_r84h@Z`&P4o`j!?;Re0'
            '1@9f4d<9qcxpepFCA`0XOxfL|ui^bYuI?Sagm>>8d;>S`9DW1WZ*g{$+CIENZ6Dm?j+^^0;pT_?)N$kBCEWVp?l*Az#$77i*#8!8-=yr$P3paKn@hL$e?!^9x3Ir=_*>Z9JN%AHN8iE0{?YH?Xz%Fv'
            'aC~t52RPY3`5x{cp8gRY9^d~9JU)5wciO;5#E}P&U&AlY&VPjGPd@q=yf}aMZ}{@#=l_GR;n}Bu0=TwZUE5vlUc1I=cXdrFl<2uejW%7Qwq29BYzFR1qPCUo;`dV0ij!cWoPnu-<<n|+xw~uTBcS>2'
            '?s85*1VPQa^Cfk2nUa*JQr?}<S1TS%`D#gtaqyUx;9TxX+iFf}I9x8LxZ0gI%hhy9K+SwLpHjJ;ueOJ~tLb#UoL~9*?sQ7vQv%+eua?`(<$OBjanwfj;Z%U8^SPwe^2&6&y**!UGw`-Fu2$R2IrY)p'
            '^dj15j^&ilEUAmuL9O(n+LGFrLbofpXSwnX^vde8uIn6|rY!5GD4V)0YJM8YOOyE3l%}=JODUH&Nmo(Z-kM8A-8A$jlqI1oYM^&cV~Zkhq?xA3DJvSq^U>TzQxs4Si=1f~4s+EEK@Xc8hYjS-uqm41'
            'uxy6;6-vcW>Z;^PnC_f06XjT{qVAVNg{mxiwNhE0Q>qozwaSTbC@7Uhp$II4BF8)jP-RYFWu8+f(WMHd>b%Gm5ks${=+QsqSq?O@qQM!_t;#xYazN_N2~mMW0?k!$Keg2iNB<>fMafL1HOn7Y>QV}2'
            'T{`|sUe>snEM~LGU}rH~EEcmdr4f~8GpSSOVlkGgdGDCEor!5P!)Ef9@@z4o_jo2qcXkNhgvyhh+0JY-TFfSs#m?d?y{UIXqj$zK=gxSG#*Ybbhth!R)IKJfMk9Jtng|WtZ^{#HCmJS#h%k+b=*eh2'
            'nfz=pTU3MbWVS{1!PaCv7)^T3csA-!CW8UJ2ea{LFrfAcB?4gbwy1qP8q>4jY`ilWk0v95oeV}JdXFa6XfT>l7gZ-Ss*kQx8W9zQ<0>TrX98w~bG#T4NrZpKOCHT8h8;6r;*421n^|t{2-EHVYyo|('
            '`+dy&6}>C$_xn`s_j;6ckDosMao&?wX)+zQli{hU&y5VrB~8s4wW0v&ent%_z(~WXpJ24W(S#ZWqeh@XnE>^G+B4Pb0b$89YM@5VebkPYCS)L)UuLJ5qKOm`RGsOp(HSiJ2n7wRsEyW>0b*7V#+(q8'
            'sI#2vd8RQVoGQ~=QGv#2K#i)R0#Z^vq%ql6Ml%6XS<slQ(f~b#oRAO@zX^$!@kAJxcv)OR;g+_`Hc!tMX@D)5UeX|i$c%Y>x!`hPM9aNIxC+<n%4HE?Bj`HnN?!rqW0N|=H=((XA=WU2*$l~~8>IV6'
            'Q##mUn2CmvWw36@`91VHLSD_4n$#1OhZeV}T+%NMk6`^m3e^p-4Qie-muZ!#nS%8s>%oY8{x?(<jv&j?bkQ->3mk0mQ}MqkZfy+)R2;aPv~0DWs9{hsv~Q{+$SQ^yY(^oyRTw^y&OW6cp|1vJ@L<pa'
            's?r%`1tWv4+R|IqVC3fEp30F+gQzTh6=|-K45xa<BY3uv1rjm_2AzQSnWizd^kpdLb`GY^&L-<H@NUfsH>(z7q9;opw22=`8seT%=&GZD%6LqAEFRz3#zGB1ooL&&FBw`eivSHSbh8EYmQI8!;3f4V'
            't*W5BN3&Q&m{3LIv}h(CsVpLGIyeJTOoU%kk@1l_!=6RV%F2)kh6YP7fGpQdVJXDSEfOuk@tTsAb}(rZ+x?a$CFlUa4iM<Z3R!F0LD-211^~e`k2&IY!14l^Jy^!O<H6jz0gKFF1MUPl0>of#b}l0v'
            '1ckY_w5yms;At?EgH+tE$xgb3A^Ov3kB#4ige#bGpo3!;CAbn~-3-IDo??Qo{RGQ{HK8$!HXXQm|1qK~?L#+T->{I3vuqnM=e3neZtrDT#7(mcT*(bmVIhfuNPx<WC@~J@CZc^3!6hp#W0mKth>k`t'
            'qErEvoVFAu{Aw+t7jX`<w>{We{3hmm9kR~(z*BT@T$375Zls3RX@J%qpci`dXM?;IWH#ZJosxNy8$sd?z#LfSXcL^&5loJDcZ8vUmQHQ3Yd43{r%v%`*+C52+3tlA4ve<}y@-SjjP#X}vo>oH*KEdS'
            '71be6+4?TDPB6rBWe+<>dj-L~1Rayumkc6;A?V;DvKJ9$xm~F=f-oKBv}<z^#Fq5Jp#~9PZF!~5hB(te{w}c0IsF+dfn_;5vM|z6m}(_lQ&MK@oMmmPtO$Q}BK(9M`-G{zwmTomu@_bB6gQ*7X~%Ty'
            'GzI-7q-fU{wkNaNNLxmh!1f`_N+U`bt&g>kAl2eD(8Y#Me=iGCN=;fvj8*70lvO`YpV9pQoM58oV<M}O!49GjMCL6<JJwlNKLd1lKW%XIk{20tXiE{ARtS1(eR8nYG@w9mGeRINAhEq*RSO!`B2r-K'
            'L39>B5JKJ+SW9lsffYCu%P*|weTh~Im_>&RS;K34m{oiVRZu?&)|@9UCbrVLFWX@r+TIpqYf59Ix0<cHYmjP6^mYRST8af>7OSf^LR{ZoGmC-_jTr5UNR8Nw2m@=UJW{HbUtl&yw!+wC>$LJk9Gscp'
            'z48_!(i@1eGmhTBO8neTQ?537Fp%1Hu;+Y(kq7ABR`F-R+v>zs!?rX=2PCy4srBx1{>TSHbFXk#8jbmPGA3dp{XKKy{mS`Rs4NJd0wb900zksna9!}K1~K8eSBMZyGp0vr^ZhPsDWwe_?V8)^cxrha'
            '+tSt+VdOR?7ql!^V$mK`QN=0?IxZm{+6{x%#x;im8Y@u%R*`_wCVpjxd9vLaW8D!>ne-_u)6jAjRVtLIy?>RZCk%ryW5NTG!gbq$Z@e)8WG!2Ok#-LTBd`x3VGVTYMT~YNmOkjXGDZg`fuO8s8gw0j'
            'v2+ZK-JrN0@W~fG^u%BUA=S<W5(?4VYTg^|e5sxYJ2!wAEC{MFlAuV9VtNQWT~&}x1ORX=6h;F?D~9y^MpcA}@8DIE)QpL?cw-0FG?`9tV?8fzyaF=_R^CyjS`zCv8!Rgz+|5ATR4LXzPy$|ZVi}f;'
            '9YmLO8wBy!97v)$n0RK&-Y~tjh__**)7X8`_}fNP4#W4P#(eCMdShCfsM7F&#*db9rt0BrpR1QiYy31Gnx`$J868}LsFn|3t~tSGXetBYjJ3(_D6n02DYdc$3rOQXp%u|GnzFH+pl@G7BGEUrRG3&T'
            '<wG0CZIL4%jheV(@-kgb9e=;$gq4pn#*t7TTC6J9RwbQVw$lY{D_g6QpsE{XL96Nwu}cpg2V*6A>*(_XY@za)s{t4LW+fFzodwC*PRk<|jTlscARalc>=Xlok>api8@Z6K5Bkz)DhdOez^vt$;28PE'
            'J2XB(ycT2jk>`z}@U50-zbS~f=>iVHS&D20czd>v51>1~nA$5y4LG<dAiV-1#x8+Zv?gNeU1QB|>>#pK%2{a_7cn{>qARq{f<t5jt&oOaZ6He&r*3)o{&I{V)B$e^#KQWOdCjWArfq=D?eKQ+v}f%c'
            'fHAF1lSG&Du#;`a0+OQJGGV4N_Rza0VC{5nqOs^5E)}8;vZE>-icDFHrBkocMf+QpdOf@m>^Z(MoV|YU#tl(hyNsCAm^wXaSFqZt?-aR+2%G)tc&BxIP}XiLHlWJhGl*ps_L-}n%AHpoiEoavk8OH$'
            '>)p~X8H`7wU8L8Do;JrDd|-zov)avWr6-AcST`9rFdW|)hgDhUY2Elh=LqajJc;Up*we-|rk?D--bfcfhwgLRhF)QSjg&i?%F5`z)tB!<#u2m|=9r&l@s|h3eq~e}W`0aK?k1LNJ_@wH4`Cedz>bJP'
            'cPw4Ub_1a8KyHXyCD-e4ql2!!3ULicZ}fIIz(<&(n*<~`l^`_$?Td;x9@+=pQ-SN*b`l!Ufl0su)$?>ChdP2Va)3(*ml$2(Dul_SPnsCw`3M`1Kdx;>=hqrYBzN7)LdQi7I!z2@;l7YEGMNE=gd_^^'
            '^B29I)85VmhI_n*MElxkk-eFr5^WC{g&0k6x6dJ9G|`QIdIX))lBra(CXBu-faohe`^xRI^3mJqV_t}s_%9RTb6@)s^2U%-_9nxcd|z0%S19a-coUMaE!engVnYC<?`>j8u_bxvzA)KE>sI6gQdiKj'
            'wm@^yE5ez=p1-0wc?`F1km#+QhQm=1G;Z$C6r#C~>NMo(K0~#>-eCNBEfEFmh?U#X#_6si-#_`$Mdfb?)@8Rh3OA(kp1g0ZJT}+o2Z#HF9cX`%;o*5muae((xC;so@Au`$7**elt1J#vp+sH$TMdTM'
            '@~aXl_WPEmUf)a!^wM_0eShJJ$&MDs*ADyZkmMd#+26wq+SjRYgV}P|6t|@0PEl<vS>0Spr~!;a?*kPOTqPUc2q6<QP}x9=vH=dTkFtZ=u@PS}YIpG#Wk=^c&h&9o%7PcvRhS_>QikWAFsTQ0nMEb!'
            '(a$iUw(*=Rl&GwR3}Fm$RuZ{1YgY1|LrD_Q44fQVE?8NT6R*NuryVwf$mPb)Yr|V_3$hRY2lo_RD*'
        ),
        "plus": 5,
    },
    "C": {
        "M": 97,
        "n": 64,
        "bits": 22,
        "fine_bits": 20,
        "s": [
            6606029,
            6609460,
            6613194,
            6617258,
            6621682,
            6626500,
            6631749,
            6637468,
            6643702,
            6650499,
            6657915,
            6665963,
            6674661,
            6684066,
            6694240,
            6705252,
            6717177,
            6730101,
            6744184,
            6759611,
            6776525,
            6795088,
            6815484,
            6837510,
            6861091,
            6886357,
            6913453,
            6942542,
            6973803,
            7007436,
            7043667,
            7082747,
            7124961,
            7170298,
            7218755,
            7270547,
            7325903,
            7385069,
            7448308,
            7515899,
            7587673,
            7662521,
            7740566,
            7821943,
            7906795,
            7995272,
            8087526,
            8183720,
            8284022,
            8388608,
            8489290,
            8593242,
            8700569,
            8811380,
            8925790,
            9043915,
            9165876,
            9291797,
            9421806,
            9556037,
            9694627,
            9837716,
            9984517,
            10134105,
            10286531,
        ],
        "keys": (
            'c-l;ScVJWH_x?Tadv|V<o149prfoXYbWciYODP3P0YOBzP!K2XEqgBoK@n6CL=Z&*QCxtEsJK8BQ4tjtR1g(q3HUp2il6WApVRk_gwp3Z&w0*yZ^BKO@B}>e;sjW_^;=ka?p65wmy9>JY=m>uXTx*P'
            'eh*K-{W84#Pw`XdKZhC5KMp^A_9JZGu@PU9{l>$S$==_$z$;6ChJDl4!>qrf&n<t6EP8bhd^7ntELyP|{+b%x{_aV#Y~=}fW#u0*;pxZVx!-(0ZFz;x+57<6{=_M`xNHd=JLma&!F2xOtS#i!#ed-Y'
            'mlnWp8$Ca)+sA)B_iOU}{z>Gi-)F+Pt?m!jJ|t{e^)H$9?@Ti9@MQRFm3zv+ZwbGhTuwhY`T)6j_TE{$+>>S;63(69LZ|%m2zl-4JN6!RFa6<XVdI+j>G=gK$+{CaZU4yg)1se+$Nv6;e(=;fGGY65'
            'o1gQZyYQ`WYWHC}Wz9zN?((r4fA+rp_ou?Sg}>70|Jh1DS#Z^v$9;=-z9l^N((m;BWjn~Sr9*!?<6XDr1!3>`ll0x+cahKEzhc%}-`*FN3*T-yMIWC35n1p+|4B=I$9B&Uru}uAPWtszvhj4=_NRSs'
            '%sR<$IeLb^GWP&^<8;p%ulgRIeULx@*jf6?*@I-tg6^BQ`{tZ{hd;COEd61__vGO>yUzN__w}pK^Lx*oq3^u(6PYoye*011`wuSVpIUo{{yFy-^25>ENeleTew@tDdG0iw_sVhd?$_1dF7!Y4<#D=n'
            '#wq&y*5AphqZQ}g^*{E>etQ1-zvz}lC&`!7%AWhkKj+UKbk*uV>F4kKO}>Avc-id0tR?H|pI@AyzkPn1d@;4~%O!!|e_Tx0y>pCifAcI^^i$&HgMmLcPNctod6Ygq?;o=6%e;?{1%6+3jI5gf1D*Hs'
            'c{1Th&J(MGzdf>_eDJ|H^y@b-kY%&7|NJ00XYrfliHTp(8P8oLf9{Nbav}Kc%xB4jMW4{0&Rrz$FU|b&`OvqAmyjt(-=PcE{!5n4%-H;CXxXEa$b#=*rRQG$mps2Ped+q}nPb1g8*e{H|HONKdO7ym'
            '&hYwg_rd$8AEWF4xk%QXPy6j~c>UY2!NYIPq2H{(NKSo|Hsh=CpHrWNuP>e=%ig#^e)%qK-N)fG|4fHte;g!lY&cKmOpE=sBz$qpH8bYyAhRa@Ltg$MwsCs+gSEXD&wqk^viU4|<E8XpUI;(;SN;$0'
            'orAyLI!(@hkg?#!$jWJ!FW&eB=B)dhJh3D`ZE4z?Rr)WFKM9+^{gZsLD*M!gjL)9QS@7U(&wq1*d^9a@@z$JA7uUY?XU~<hkCCSj7QFjU(Ib0X9(*?M?e~w6mAgxx-`Dx2y=|YYaL+jX9r@yP)wc`!'
            'KDxQ@FYjxgANrD<Thy@k*w{z^>GSd-`TVgxWZu?Z-+q7h+MR7vPDxK4MjAeN#p3fb;NYItqvxcj7rjmvygB;RUkl)cO+6<ql^=d{Bbjn;{FJws!2Vym&v;9IV$#!O#)|t^{k9xtpJ`hBm;CZK%gKyq'
            'X2Ig$o`h#UZ<zO-vg+G~WYwI-Fm2abI60+m!Jo>?1+&P?S60C0Gta@ZlWRWOq0TxrfxPj|dRR7pGi=&hKI<{lxg}@du`jm3zIj_={$EA2W@=CWa{_+bx*ZlDc^!5i%bzsGynXdiIQrguu<o%pVfBuz'
            'hZk7BT>2eMn7kJzta%4sJe#)tIqL`Cd<n<CJplXudJlFk4{koBPxxyee17O#n6vOh*s#TYYNavj>yP1`3qQf$iyy=84{UFrv7cJJ8$Q{341U<M7girNJ$%Ty@yT7VbkQF$?Y(_4cY*lsXYM)wz6HnT'
            '{SA|reGaF)e}BL`Z_N&P|CuxJ<@fvH!6W=rzxWp~*#>_eKL@{G`~tq1pst@9`s@AIVcmiA@a;DTVCh8boVAfJUVjaK`Qrk7vfxYj=%{_xzO*-fc@@sRdJ#U~c>tzu@jNjlWAO*C!oJro!qVkmz_eci'
            'i(ZZ|JBVk_UVta|e+HYUM1MJ+eQe2V@aEa`@crJsFl~CqN2~H)IrSPGd-ESS_14F5>aVO1zD`W}>vj0(tF!Rf@(<vnPx8(`RQTYWZLsCN)A07+@4~$0$&Gu8C%n2H<~{H?Jho>iynnFx_xWWnU)TYE'
            'ZTS<9u6YwSKUDtp-ioh3c?;fo;{=?0d>cIXUe)u<s;6w)3Gc2u2In7n4QBn@>8}%=j;-7U4_-J5Pd&XAW^C*7%HF!|kG}_xz4RmewG%~uan}VOG%Q-X8{Yi_A^Uw3%z3o?x4$$k-SHuu`sN^<`to_$'
            '`$w;(J6q=cg5bP!04DwT4E*^;zkL&XFJ7}3ewy_etbcSR{I%)Imk(Sv>D)fpyY3U%H|s%Iw6OhyM+a|53|2k88>XEbzx2?}a~>bP__Z%#``hopz6nE){WcYTI&kAhD-OcDAMSwfUvA^Le@q|SzKzcD'
            'uCyP3<JRXwD_ooHFVN-s-q6S9U+hzb*Y)>9bCu^EKZ*zREun+rgU-+7KlGKMkA>%42h_Q?Iib`1X3xjk3$`=CulQ+!nU=3?-v`(77o%$||JvRRPNZjYCTmA*X9AzY8>J5kC#;Y8&zQDXZ4qBmpLYN5'
            '+)^~j_5gXuw%)NU?P14J{$1^5({ql`ZL8#Ol=t~>O#93mmCf=>m?k}}zO4KpSzhDckrpe@N%m=UuW(eJB$=0zmHc-33sL?8R?^4h^<rQ>yhAQZ7lq_Jm_UAz_6l`(ybm8qPYErfR>I5DdA{#}Nw7-V'
            '#}8~C`=GR*A5_yeNt(qEPS*Y=9;Jga6JLw((gC5+2jY6#>e62mAEZq>Stp(+H5O&5_zOu|>@&pANv7sKBfLv|s{g3)8qwwOm%{UeC;pFwb%ZL;?ZQf8_FA_H%ZR&JST8Il;XdLjVG+r`SzjhRND7yL'
            'Z?Q0kRBna90$~>E^dSUh2{TCN55Y1;m_~|U0^uS*iSQ3V?w|ZL@*ufp*t`5nvRJGf@)!M$yh7Z;cj**rHVa$m8Io;+RrD8<Yl21eOOmU=B>FxnkhtIR#sY!+hO8&Wz<orPk#fSlLGa&|$#dj9bh41g'
            '$T4W}@C(Q{&?8NpL_UJc^W;<T23%dC{Q}RybZFGShh^|0w7I^7SumXp4(x+l=F^d(y)g77-=4k~8uv>h(>{T`J*I(?ePFE7>plB`d&!ZhegvisE>(CFtOuNmZ6ioK?Kbxlz`tcP`DcOaQ=PbP%X-A-'
            'GmorVZm%J&Z6{shToq%t1)hSE$SgRReg+2dn_++Q7xEy4|AI&B=kZ@dzfZ{7D^Ce;lNInSeRd*jk>95a$!o#`o8e2-5Bx6ru>9gNc;0$c_*7V|Jv)cIVN4RAl~>vx`4gr&CI}ChUUvPx92PlN(TB{7'
            'e7lB!Ykv-QS>6d88q0C<PPf%H($Z_Io0Q6N8TGd6>%C3R@@wtQ!OF3==2-POb6YlsLHX5VP1ojk8f%&bvFdhlJy=VJCtra;v~}<-sN>7(o9lg<j`T!Yh&a+B0Z#KoJe;ftd>pTZd_+_OE{>=k2hWQ>'
            '7vXuIL3oiJ5|7Rk&S$~k!9W}uA;hC{c&HJMb7?%sIW)ZLQt{9bc_0pU6$4KlGT<xl0vIAkSO8=v$6){fUF0aI^B62D0p2159^yG-h(H1F1I{AK1XnHsnkw>~su3PkmB*FHi<~SHk;tN$TFD%qmpPf2'
            'Re~2)4$oWgs;se_a7AQY#OsErg6I-u3NBHV6bG*fQID!A4IWWb?sut%br1e#7V8G065V;4@SNeENr5x$KN3oH`{P8ARP#ZQsA}E-0+p5JK&dFK0HD0^BH(|K`wsBWz&%bh0`ghn;sx~&8d4?W0U<|M'
            'JUhiIhdpbT)adb-%$9n(VohK1tw#2Mmq@c(Fnk9ziN&KHhk8;z_9SpzcJ(dw^-}q@<#nd=aT$%)^0EFVclB6%qqlmTwIy0T*4h@YZZ{9i@7!)i2DA$^AiL8@aUGb;2N%5zp<vtKY0yN9>Kbc2X|7Nr'
            '6e30_6ab4S5CGW-ctE!J5PaF=!oM5RAO$`_@DV4E1-anS3E^EjM+gQym%`n`Gw^ZcKs<p3&QMc?K%fzFK(q<qRm7Kp&ya=G&D7u#e4~Q~m$<+gJf$gqFx-(4>}DOwghAz~MRagfLtsIZIi6?;E~g>P'
            '1i2t`s?5Nb8TcaJBa6IBR51m)sxg`vyv(Zx(nNC*yxql%AUlu-#Dg?2`&3zp`b1Uf<&rh)Y+&(6{QVrx-NYh0+{>xR8_pLglGr_+3W9FiN+dzIo&-tJOgli5WMvHqk|;d`RN&z);3yBjg2-_^BN4~X'
            '#lHYm=kkmKF9<oBDe#?G;j(3ZEH(N3Rey-Bo><Rk_!c8~;9Syd$sf7~n&je<4<KsA?MILT8J$rCgvzm%^-B4*8THo6aqfD1<v4p2ih#8lDPV5Rs2*n;oLxCq8JAz(u1raZz*Ar@9-iC?k#Nh<Nl+)2'
            ')z#Jo()3VXB*5z-%zD|uM8LvCKn-{}QDf*M4>&|0MSyq=%zu}IAm+#j;$r#l!CX(RFzXrmDj`e+@LUHO@DPD#2~ScYfWXW6U(i!5!9O`*nsbCv1@sP(0XlO1zd%XHIWd+0$QO$&6AqDJnDZjhWWo|2'
            'e>Ilrs00jW8809M@CQR5;np~jmo)@lHc%5Zorr+wBTq2(0VyC;*(Zw<@yV)S3doug_i38BPe9Yn%fW}>|BIwHoF|CJJKVddNId>SNCB636BUpM2ay66=Tu@6H0#HpNUG^2kOWzJ5h)-FA0h<^TmX?0'
            '@)oh63ap_H9xTuB5v0I}Lc*|y{t;^&_Phg9i_2egNNjaw^qhz)kU#K8Xi*CXFGLk695oqLpt$`|N(FAKsS`@al{T6x$Hf}0mDhS3ot5KkP5w%z0+r)Tt=Xso1F!^`$7OeJm!=^FM#@ivxpZ)HGem-|'
            'gD2oy7S-0)2GWc`PAI_Xfk=RA4xf+J0S^&1Cj6q$Lr@A>9YD-E-s8aB_vtD0ned}r69=mZc*v0y@Q#iWz%a*Thm_nqG>%K5kLTE7iVRF6bdj+H4;jA50}QFOM*-kc>W>A2Pt^ee#9)kIZ}5LA04ib('
            'vc^<E<78F`Qs~P}?lq<Y7*d*#>W`dI5qP5MA_fQ65{nB}z=CNHmVhi%H6W^#3(2a<96}1@Mr7SOETUTMYr&`K_D6_Ib@&%jU33NiMhZB>^HI7S{sUB!4F6eTmJIs}qDU6&cSr%v{8mZ}-U2F#!a<~f'
            '$j!y_!EyVE$^pNPx@1A!#YZ&BaZ*U=roa-Z*5%AQEVcN8H9N&NPrP+M?P<v!v=f@tf{_!UkuMy1e<Rj`{Y(Tp-ByEjU|eY(G9X%SD<A7_bTbj~VhL!9R<>JP<ER9Kayzvv;|i)rNmC%+shwvcFtmt?'
            'K<m(Z>cyg(iW*<K#g`Ka5e+qf6J1yfcq9Pus?USz?{ly+;9zBdtr+$l6~NQMf>h<_Qi!w6$CXP(BoSSv0Uec}83BaY!SHjWAXZtxTeuYBsocgYk1G^^Rt7qJK`Q;BV<loiU_}N4vdSWAm_M>h1Pek='
            'G_3HTvdYggpOaDeIgMq$h}fezh!#wGRYxkQ2C4zee8fH#co}pbz8VRjQZ*vW5{am)WKPHQ&rh>x=Bpx_;oJrx&EbC$EwwASgBr3Yx)$Hv7v6~k@I+_x67~33Q$;eouM?BW;yeu|lWP796h&4(0|7PQ'
            'IB*gXRuHBECsG=4fVzlaInJlaiesTzWSAo_N_8%G@@Le5Xx%enUq^P^TH0z940@btz{u;G<kC^&8&LuFFa_vzQ&pW%KDM~tR6aIV$BICsy}aGl=)Y71Of4DJqf7&GD@U2yQ46F=5UU)H9gDeiP|-Sw'
            '_*+Ka(unvMRR!?BmWcvj@ge@Ij-oGXDFI;euQK_UT@D^|p9z2~rThlVc$WLA8sO+C1Sx^%5oWC;aH(WxHK0QU5KWfnDtD<Qu-vB|=`3>{ha8iVloTMsXag|!f#8aE2!#dRAEJ&jf<_Q;kx@iZ01$dD'
            'CHko#vTBb(lvBkY)1K))3kG9~162S~7dhP{^3(`n?i-l#f*z4YL1WO1nP~s4h`+TsOVyp@(=CScV@N~%_apwE@Xu72eX;L&OpEvh{9pQ_uk(`R3h$yOlf!#}SQW!Llb95X?J!yb)pQ7>sQknHAiRM1'
            'bKGQVK{IfgdQfsE3+Wcc^@3QW+tPMP^)6@PE2+&FY`h?}y5fCLke+A&#y6>jL;JAwAJGWK?K@cdSKm}okMI}NnM%h-u>iDt>zs&uy}!KO+!U^CM-Nar)^r(qL8U#r(<te_X!S_(2{4roEm@D~HxIq3'
            'QB71Os{#>=ks0xU><Rd&>_~M09v5KU_mGtNN4<BUnj-K#LmwT$CHd#M)CxTz0-CD!9W|iC26O<Aa*c@o9}hZ!|1a^G*JEt}{O1Z(CIJliRBK>KIe=8%@8|{CeVF~Y(s-(h4w0FE8MB|&eU(*nRCvsO'
            '-qK<CR9>~9W})aa!^fe4XNFJrAo@mtS22hpIMQU1I?`oT(z9e$Az2pHYRj=$tmRp{ZofOn;_x4Vblnp^OClCu#&X^zhq50LR1%24Do_aJp5_%H5Iaq+$bqxOYSP`SF<R_r!EDmd77B_i%_ku7!cM|d'
            'o_myP0P=j^!&ChkAxoBAd&Cmmns!iXa=A+mN^PE4{Q&{9|FUhQ)lx91ce7kDyfdOd>dHD&I_g#YL&d9aDyx%<+Y8VEwg+pirS0~5d-*7Py|;3dwJ}^d($pNs&^H&u$n5fw(p?#q!}+CPDj1l23ex;7'
            'L$9q<^D45+0uk9rN8_)0(D3mVlzmKlA4#P>Yxpp@{;T_`YR@ypNB56Nrwkthp4EK}h&lNm(y4lo()o^#Kxdxc=&*xa2L-6kilIgPU&iAhVGfVMjfRis{&RgOFYG?X1D;3Ej~UN$pVKhCK~|Z=V>Mn@'
            'Sr8c$co_@5cnNqc`ML}Jq3*+yZ!odPwCBNvzzeQ)Sr#0bvaINNDE4BWs+ny`i^bk4sq5~UkY_l8|3Z$%6J0?gS}6Nd-lK+czY<hFt>A*dA^aNzljO@@&6`cG*yGe{b_8E1R<ngkfJwDZC6XeW9w(rP'
            '!U2Sz<2F$pyW0)CkC(KaLZ)W&oDeGvYv!*~qsw2iOKNq+npY$IxdSGX7A=2hv{5V^p3%q`5ARXW6_0wBC4c4hMRij7sQg+}d3(6tT0Y8+$=_~m^p=mp<S%bGwM5HDvg9ABjLhvcT(~D(K3qolO9z!a'
            'f$%qvY;TeiWm#pRfT*QK5Oh}v6~OR#Sn@kkRiCLoOMZ`m-ioO{?=TQT7t7!d1<+G2pE>`O0;sIQYnN94rF;tNj&mIMUq8pP{l9X+`o0tgE?rHb%%`rxB{t|Cl>l#M7mzg;rvErgP?^GC>h=f&UDTNL'
            'r;uj_pS5>9A}{jH;*nIDcVUI+JQ%=}j%Lr7g~)pn7PR3BO*ZjGy2b7+(sgG;iQx(^0gTZlB+n7ZeUE19k^H%WM@=tYBdTJ0>4#XC(hJWb{E_^Fyxkng*h%eXSMUI_Sq-KER*P*3QB1OF6JhP(Nx};R'
            '_F(pN;>QR-)s72Un#na^sxs{97o=vFx9oMPuP4@gf$wYN5BL;Xw8EjZNiH1fttW*eyCD1{S0ntv+`hgXA*02er(`tSb4(d6<~(yolagbLH%ocWc%zc^XEzHa{&<s6=Z`lEt^VA4v0aMRmfe_TN{mf3'
            'h8$_uqIA_}cLgkVlj^W267SG)Y+)G8f9V~GO?V5d@j5eg?2xe9jjGI(4#X_#f7n?V##+Y;Ay2KCFT-=}kQH@R<S=2`3a20($C?D3(6E=`Yy|#q#V!DQyVN;+83vh&2d2Kr#9RiE&4xtQ=V8~!ti8;p'
            'JE-?OLENzfV7r3V9xDYFdL9f9V`hL6HNx}Mmnrg6AV=jDU!E#Tfut&19Yt8}<uYBf*(!94yL*|T`yYoQ!xLLeii|+^K?FZk{G{N~(#tpD7%9DcKaw(1I$czhP{AL(%@m05r%tOY_9L;I4L^c!)|`(J'
            'lUcLAfVs~Lzox+7O)cmGcBAx5`p-hTX!6aJ5~@9Ok5r`vD_#|=<c#JMBnjD<Jq$TQ{$=|}rjp(ECS(fnmXa(Xqq&&lto{-;Lj4ILMEyx2A_WsdMDZqtkm60ykkwxVA+tY0({27F&9r)xT+-xC@U`I1'
            'i_|!zP>m%^!(K*rh$bg*h>D4`XjH&f8XFXqC1WaJk^olN)C&J_A_G)p2`aN>RG9^1=MfZ!3`^S7A?xcnmfHv(yBRry7Z6pJ>WCYAKZYt>0h4w}y@F?qz}J&hKvZ!hrp|HfW-K`P3SPv)3;qr~j{=Wx'
            'f;}HYpXV^)c^q5dtvK1i^C%Udvw4N?W0o|46mUgEUht)fM8K@)g+P|fOQD2@fBz%~Pl+zu)e2p6J1ZP|uzQ8W5nByaE?0aLNg9FtlQc_DE8Zc5)U?WjEcGiVOF%O#*NA2%t$3<nGyC!nQM=U@Jwog@'
            'J-8YLz~Y=w%qG#ghDay?UlAhl^ckuO99hCUI6<B-q{$}i`;wY9?SfFIyAv<+6<WCF0VtDWb@NCT7p^@;(zsy77mx=2q5%kb5#r$tmZ=fJU8IC0Z&C>f?xf&Tf=P;)Cxw9G&!Zs*e8}p}gG^g6K@(<g'
            'g47D`tVpd-3RP+8x@K`Z9J1Ml9kXOY5v4e^R5=0IJS`QNmm*A9Q&|hlRWVxd3~5FNR;N4A7uhRFiVP{t83h=~DJ(@s0hYNPfU<@Vc*Y1k$F8!(CLN66;eX7bjDGAsb`Dv9bz9^Z>MXHkK=g6sC#K#F'
            '9UQ@-4lZPD3W>#F8iMT#XdYH4Jowug5gZ_U5P0gzlzAbNrxGQS#E@2`isrO3i)i!ISY*3grK@gtEv9{+I+qcB5vm-%+>c3_D^UD6pXW%cJSzk&S)Eo$7CxuTdlEoa=i{PPN-N(gIL)DgnY`QP$(~Bx'
            'c1Lh4qOZB1Bqp0?dlAv+O~(nR5Mc*ZG54S4J%nm&F!vS5R57X9BYz83nmf6WuT_IpBZ|am{VI}!;7_7yG+6RAV3s5J;7;P-#fB6JbfmsF!O+H)<j%W<yOrg?$(={jY?%L<W^WE8%>Ep{f^%ktDm+r4'
            'MorT--D$zpcjHh^F;PvW5;A~cj3Wt7W)m8g`YhldU+y?eWivyYDKkS=6g%=CGp-}`S>~oNW-_j(vOX19hbJ<AbTELhglD601~fyKXH!uo8+Z%80pEdk>a|D+LK*yc0edvUL<jYqb&ot#dXae$7I2Eo'
            'R0}&3=IjX?Jp7$pA$+wbgmTZo7eZMgCx!Ab>(i2|XhPh1Yox}a+5@$Q>QozD7QeH}V~Jhf<Z@;2gnFN^;5fngc;$zD(#Y(*O-$2rx*nHwIj`Fi+$qTEvOzMNvO1j>+_p&hi@e_!$bXW0ZH|mR#OX9T'
            'C}4k&NM_mmFUmg=KBFon+)m!bN$OT6{I1zzQnjWXLGZna<Frf-S5+2~aP8Y9i-xP_(1_qK`yL|HT{I{p_>+1E_?YiG6f++o7gD$*<UYln3VAeO_2)pygt({Kym?%n*`38#fHN~x=8{4ce5OTH{T7F8'
            'b)tJVnbAk%Mg<N=L0}l8+B1np1c7a`u=1TsaKf^U<Nj0oRMGCpa+aT|3{9Pbj-t({lAfhCQwhS(F?gXP!I>HW69>w4<-d2iBnc@l0MA~@sKL&Oc$Llaa1)0j_&83&aUJG6V*rjS7};2v*F5+tto4LC'
            'Qj#BG`JRrMAId@SG3j|Jy$F*&vqBTiSv8t$&8*W!Td2{YdDUizB^YdRIigoJ2Ryl7L9;JVx{%g-(yJ#5C9a&V6QwjG+2eIt=M%ktmN_BOW1?&|<#c^X^x87Zf9Ac;K>lv(b$T+66Sv*)?<Q8e>O4pk'
            't889KiNZ_AsU`t;0Kup7dqNs-a?D5Y?dhKh6`Hr`En1@nYlI|;)qYDdAzJkyO@m;`PY@D<iJ>9z<{2DkcPGSvfVlevXO7^LygAe-xw8bH$(;ormg>05fq>PW#YIfcEXY)xIeZb=Gb2SF!BfRW3|R}J'
            'A-1~FqDdwJCmssL?n&Sn+90MhfbG1b4425D5cv)oF#ko!e}$WLaN)ldbl}O-Kc(N8ljM@H1A9HY$`YGPNjymf%wD{NiojpWe0CuPd50vRqOfx;>2WU4_IL1pnKc<4>n~)M`KkkN*RVn1u+*c@2k_tj'
            'PwY9g^&%&P@-U<oiA2gQQ+abvl}4<2br#;1(`3l*NKZrcTH0KCIN0WMWM9+Q=P5W2t%0=i7in`KvtgT1;Ysw`EoE7f{T@<uv8>-tg+fukPi31qulofCewRmtusc$EoCdv~+?mwxG@^%z-L8B8Ac{@4'
            't)*b*r3+L>@Q?Ez5VWs^Oi^(?fZ*FAuL~8jH?feG@zI(b%>0^jB$EcKR?>*%Ejo&_@5~#?(%pyP`xAVCBB;oKEX;f-;;tajEYJXBfDcn00vKq-?9GHM#hXqL{IpOWf?oy^T^575<7IWDy*60|G;soD'
            'iZ7t3Qi}U2n2?AdO=YkApXFv+4VRJ>FOdJ0c9K$Po-O5$x}A~)CibaYI?|f|?*hJE2S1o30Gs5q72lESVk+P9%^4vu@T?9npNIaQwHvAhUyK1Mz&cUUNF_b~%LqR9hCa5%fMSo`JkN?e{wE@s^i1c8'
            'DYH!D%sDmqf6i;P@a9B|A=>j=4b`32*JTN-1ALZvbWp&Nd*`4~sCXv1EE4H_nD&h1bpJ=F^(FhQma~kCEB;m-YSoanxZzN7`6k6~D(U^96m;fwJt#!o>D7<&QFkbR4fT3m@qdWhX$j7xR;>KnC^d_w'
            'M|f2t++@K8lKiufNz5)B^osWMHA02zFFHah<Z#7hc@V8#L^FkO#ZxqZTK_v{zBkd1I5Y6Qu|^|DiPl;%)R=P2u^J`I6suLTa3y70qg6tVJys<o+_4&3h5_oF(JFp`5H8Cc7*MiWd<nyFSbZK<v5F3h'
            'BoV`cyVtl`f`NJFj+Mq5JGOhHF(06@4xSl4<_$RJ1PSZuSli8actT)_*x~wE^#}R?j6VX!v0cvp^#M4eWf*s~bEKoEyVM8BsjI9ir0&Ca!Fdjn3fPW49$Ij3o>*|>1}8Wu4I(BzL378mDGqMLhmd0_'
            'vG=88h~%+=IxnP`VaTghMJ3s2A=Z)>^!H_b9jdcvpiA>-4fR>V+Q^VAp4*=0E1V7O>7mXql2Pe7-8S$8BguY$h|PhTA+IV$j@qlAF}cLLYYv+zts8Slby};29g?H&WS{rMcrd5oB%cwER34|XpeMeS'
            'y8RB^956do_e7prMbnSGs&Mq6;K4Hcv6#i1JpW>cXU|$F)~o)C{j`pc*2ii{ym=0`e6hxLBq_w|SmPI~NnofA<D{o>V0xL9-xe$}<@a?Kne+Ra%j~(WrV@94n^fj6Xp<^}xT*~nv`Q`Ef}V7!yP&6d'
            'lMrtzx+UFSHmIaR_k~ErXW%}y#}Ghe4L-K|m~RH#z%#IS;te*<GuTd!&iW}mHLF3Scs9I+)Huh&hI_2vztsM-VUNyMsew($=$_@ig>B+!DS|M*XerHR^`A`$S%ZM%JCa%<+#1iP7=g1~=JVL|8We+y'
            '=VT2PNY_!C3<uK$+>;Ph+>;P30oK-s*hVxOJL1Vg8U+&gK9MB)`^+-z?h<tfd{L8yn9ABLvbAP_Av$Y@I#hqv*nk$!xiO^2wOb;t{KDJPLzQdcmaNQ%Bjm=MWdEr`drr+&XQjUBb>mN{WuBh5{-gP{'
            ');nJ}gV1v8Gn(60f6Z()!&@_CkCYou_Wn%Bjb?V*%E!W?;<GdubYx8B?Oxrxi>G$cyh+eZ9K0$<sGz+hC3vgnXQ@W@=A9LrwP?*IzNebq6Q5t=v)fie9ptxt02PqkI;cX3xAGN2c58o*i{|(Bl_>FM'
            'cabUHY%MWoH=7gI+!iHi&ux~9+_)<8<Eko{+eGVdCA4|7o5Zm~MqOfD#GJS+tIY6ugn&=SClegHB#17Z0?v5Y_8K}$J~g%1*(RNZA*E}nX%AsifRM4kX6tMWM>>W&9b;TJh9ju~j>d}ifB8!~a$ie<'
            '+%daJfs7CSs2w+V^oWcCDT{!LpArg{RRQDyI)6-i%0~B8=5^etC-}Q!$Khd{`#v_o4d5^jl^)YR3x|1uJW<4qM;DS_rSd{vy~ayL%_;*Pjb7~lgSXX>#I$c5=TZH&H~REg(QRq2d~E_``O2#&K~7qi'
            'tuO@=IlUjC_asZM{8YF;r}mn|^1$?-x1ToE2HK{=LQ6>PI~~5lxy@yh;VrY*-g^6NQ+Bw1%qF=oR&x2HVqr#Jw-bDRJgssC9}W9*SM&Cu5j@OGPR+JQkj*^ZBYFfu-XSH4IdDL#m7O`e#AZ2M^CN8%'
            '<1OWlklXqVRM70!-vNPdxv`99HyLG^!wno4%kJq(DDirG(iCsB;h3-9l(fd{lssETy^?3osG~_|yq*?$Ga7|je?}ejw8v}t;Zm$7Z#Yt*Es%5=E|brvna#3GQv^=8u!pG_=DLN=<}7T6$KbNyn2*Un'
            'Ve<cfBfU$>&JGz5cs6TAEam?gk!l;5lu(WF;Qt%=F<aPCCNSW976&+TM_ph~Z87F(Y^cMw?6DBACos_BGXc=B6Tpfu6Ndr3$fh_v!DrHVjpe=`Vd$r02xQ?u9m2ktrkAKh%B#g5FWIParm|L@nCk`_'
            'yuE3ZAv;^Hb&39#TYOryc>+W%*=4gJ%~4>Pha~9KWf3IOx_=4_peT9yTXYr_Rg8I3yr-z?&Vx#OPTOpFz}(~;^bl;bMzrBeV5SbjpoQ?GC1^)dEY}Ld&9|>rO5?R7PKu?ui9V}^{CIlj-F!y2uW%>t'
            '59_hXg5*`*zY4OQNI!}JMUZz%In?ahCDjsl-fXdv4_7@zn@FtDRl~(w9wt>%yy;<5BxN*C0~XVhQoOMchrStgj)W4fvF4d#RVEf#^{*9jY*_fSm<7mjN0|@EsGudzj4E1Zk5-6%!C#Ws8j;d_>UoB4'
            'aT*@gWaSMs|A;pQg78yF;jOWx)Y!hf##CSHsQDd;k`BC6onI=^*$yvLZmy%**ZBVedns<gF_-YaDS+C+0q&C4vlZ7N_?Nl@9PE)x{T@z#2rK*|<A8`9z&S47;=m0_UiYx(BEU>a8onGA03Sp|j}IXn'
            'jM4Nmto}K5X!#RZ^CgsiVyYd8eSZB&lmX-b?`^vyAO{CbgNT~ZIuFu~{Hn!}=c=?UgG8iDuP2}^r_V`P1r<djF3_b=QGfeXX$F+F&V(P;>l1??ftM^TX``Nm(|Wo-_8Hh^<0u|IsfXP|AA%j`f>_&R'
            'Sfh5zZM@+_sZ)N%mA?v=1$o`hrljFG?~i%1R|wXi#XDK#?Y#N4=rK`#r<6xcp4CzX=g$0Cs3YNu*GV13>)Wf8c;iPTDa9J!APG~f<_Soc!c`?0D*R}vJ;mit!6+<pbDn~bpSbdMuk0#BTjMEIV-`=o'
            '8h5!0v;v%C$kjeyzSzs*$%SE>D_6LVIC4!>!S2W|zAm2&#=8_KHhV_gY89M8n-vth)x=3wtCa|5tC^!X=isPd!a&U?0)kb+!LZqcRo<i^S4<KT!78AJC=$*P%-HI1W?XS5iQR(ZPEaU2#9KfS@EjiU'
            'xI#{#7!gjQY<20Jh|f%6z?DXErQ$=CqDB>g*Qr8P2MaF1k)?}6KZg5f5)JSYZrY3Z+-8LB!DsOTPW44W!J;6U(yL^_oYyEzwvrZAuvPWdBzx0fUGTQFJHX#|ql?6l5@L4GDG-qht7hRYZ@C2p!PT|f'
            'Vn~Mi9D)a-Bxl5aIuFXqZg@$&uc-0<uauEFt@Giq))*T2C>*w=Yl9wz6;_TSKOVJsZGGp%-=>0S%e@Pg((Ib+J`>CHlb8R&7w4vTKTC6S1LeDEEW?$1fI7okcp@)(W!nm#w-aS5Z<r<WGjZXA173&C'
            '?AT02x5@ZGl-!c|rDO|&`EAkZR=ww`+oomUquYv+Jq<H3P<F!=<y^^#zLjFpm}I3^GA6yVQFfK5!B;ZE)iu5BDx*(U#Rz>!Ud1ru=0wd1%L9;AHB8t9M#&Za4?)T5Rrwwi8(sP=gkDl%=@s3A8TNwm'
            'XqftQ!$Hm-j{1qo9dvV&&F>`C8gv6yf=&)3uMGePV91A5@LGWdd??OtL!7;4q=Maqq;Q&WH`j?PVps5-8_C1jkUX4IL3yw%?1F@9gMkM;<f%=;;%*aIkdOsd35$bG5_M{qcmprUI&x0Ll_Wb@@DZzE'
            '_3>6o3E;+y8X{)1k<Oc~o=nkf#xa1|npPs3Y&jLG*_No46<bM@W^&f_)g^E3AYJe`k8%jnp4WRI)_R+dWH;ZJCKr^<f=sPio&#B~hVBa>FVy=G%!6dskUbQIx#YUX#XE}XCc+wJWLD3)@UN-fcNu;L'
            '#~jiIJ_55XgkJU#tU$NWHWQvS<@%fM-7lACRE=37R>q62+`$)TXLWy(=4S*dPm^edBmZaO4ja)E#OhVOUlHmirpW}HoRGn}1^ALE7&nUUASla}cwF}XrWD6q1<T~hV5r*yq0*Vte;O^d<_()g86U2@'
            'yp$%#w3YKkS0yXelB+`1M$u?jXAe@LTcm7+(JQkI`H-j>X1O6zHcXxmIaNa_@}cPR;4Uy{_AA{5#d<^UxzNL$U)ZOcJ7zB^4F-i^M$}8J!Jwa0oIx*&L>PnOMN*i&PJGDCkIWGKxDpsMkQ5YQPmuzt'
            '08TT`65JRF@_}#|kQrvKg9_kOumMf2><USpBlsLmYK6Og$PA={f_<S?!S=u=@fJo84VfWYs8taiNExJpUD7-p(!+(UG9e#KN=P)BEfL;iaxp3da*!0E1g?+|W@}cBY_cbtG_w=^qU5d_V3EAdBMm9o'
            'daZ+oFT2eH8JA6h2+3`m1rf2dY5`>FowSD`;ppCPDU?MnKMhzW^2S`C3!tLn&LiRkNH$G}f0XvTzK_5mtto;}Zf&(>>O)t<3EZ?EyaJ}8L=0F0Q?-I<&&lwtQW>wm^+&O~pk&AqzB)gr*B)A!pVlyw'
            '=EgmxCrCJI$^Mbp!gBCKq=4u=0^sIQit!J9ktks*ydt_Yi1nPD9n-?kE2S|<=?_w6IIa6{e7QTb|L>&KnizJGJ%wFyL%(83Ue&Xh6pcoWC>kB<Y?NH(>*6c9%F#7aa+T35r(%S0MP9{K`uJqk2yH&3'
            'mkpyYphjHjXPoF&{T7s?M$ANwC@AdH;E&mI%fmtH&JOy)>JPgK;{*|GUN?71Bm7Q|Dqd6u$&Grz=zzh>gaXfTPAg-FIYk1RVgdlFMM@6{Qwv;~Qgle^29pOCoDzBq6a^F_1uX-zLk7Em@_@w9sMW;l'
            'SfO|aQ;U=`cu*)b4{}Ef5gWBeaL-1H@Mgu5E?TXwOx|Sn<;iAqqzvUDt41~1^6F(1mJ3Zmd9aw>O~ZA?+jFc#2==|nLt_K)3vjuEW<f|SZd(LdYGu`9kY{P&S3!}l_lR{+l0Iw+c?znM*KOdJK~>%T'
            '8_+>i^;`&t&_N7b0lUntk>ML)xiwQCwFy48iqQTnoV0lDLs!5_EkAnMLU=%}&Tqc^S*c5Y)pg5->cYeo$7y*%TGxd%8>`13B%JNaJxrWYJ-n5e!=iH+3NbO~Ntl(Z@Gno4?P55}+rN=>v$fcHxj62r'
            '+$fbJCq6<><XrJRDL3a0`yDyqDI4FXl$KoGvyv|vlZQGnCRDALF`XzG<3ODlt@qBvaAg8HaYLeNggQ4>H#VS7ToK+0ru06YUWZ~!mtNDMhqWNTM}t3V%PkCt1#dj+=d9sikTcnl6Ot9h0-1oski1wo'
            '1h<o^LrN#?Xe-=yMgl8i2O|M0237_p40bc>1Xc@RD?oK%1w~0I1~LH;2{HjK1Om<@)*ZwU@i8nE3uJ<da)6w$38IcGS!bMZ2{uV{p;%}>6c9ClZ)y&SHbqK9O|T#xOr8XfC8GqVr0He2N19VBo9#s{'
            'n%Q2}rkd?_gDsM~d6c09+ir45(LocyL*qk{50E>2F{G2ifvX@(>r}g*X#{>Ws4Q^#4V$4R>#9v;Bh;4N`7^%`>gwmiOnDJh^+i6I?kF0*35{i2`n9iPcaf*xxDDRIryj3=6@IpQ?PE8<ujbO&;N|d-'
            '+9kJjHcXVemDb(-snE5wWW;>Fx;UrLYFb(l>T;6Avt7mei8sR%f0CG^n*T{qqP*=gB}~k3Q+tfq-W7w{viD6nKiiW1zFZ#nRZo)2qiKCM^5x!~EB29MTXMutj2Bh6_A3>NuI^dNmt2>umMgA~bTZ1W'
            '@ie$9kQbq<F-GsKs?k_KYQ|W`C#uG%%uig!>POj-@NTeW_3yk5sx1wDCPFV$L4L0Wf83T^8V*x;Mi74)Zx|`z4tmi_`rT+U{q7VwQl$f(rk}CFn-UBx9e{$t0qO@y`3Z0{UR<ICyMS7OHHD;%Mn_FS'
            'M6tiHnb1|TBEs2B%tc@kLF(`-WmQ8!KcV3{QD-X`26UCE6#-<37U1k?D6xo`P$5iGCT}(CdA!x?OUPzx1gnNE3n^jEYeI6A^i)mGszDaTi+!fq-+H4%2@kx-C1nhs0Rfslb}^)p!m%qMQ>-42jL^E&'
            'y$mI;-gG-uMTXq}Hq_^gKS<t&ri!WXtgsoHT9&{Od_cE;@CMkX-B&Vh8*H!+O26qtxS%H;cYF++Y%<)k8xHG!=Z!nyxTQFT>hXuETQORWgL3!Emiy<6-K(pvet~Z&PxjwLOG`7mo+P;izRLGVG~1Cs'
            'op@tv>`q%$^-lv^jCcP=-ErRextNhHhu6vZxsJk>a%py;;ajmfn%U<GzSNsD>|Ii7ON{xJJ<U~fHws4C_?Akp;s!JpW#c2AEfqJo8hlmPIl84+U1#*ksk*@!mZ-W~zcpDqMq3D3wPU1Lv51U_eF(P9'
            'eq9+cy7rk2z08IA-MeBDi5Ex1;LV5y!5WOBc-g~2f=!Yi1XD^if~Xb94$7spLO`vc)NiMZA`}=!Xi6}E=?9jROC(@)z;dEM%2-^gA5K%sUb0oHbVz(kFtBu>y#!>8#-%ucWHFeXFz{yC!vw>Fw9!L&'
            'PER9F$%LFxOj#%xMjrDNMaYh{D%onys+X;(6(|!GmuY5q{ZQTP?Rl+52@bf+P{Jdpflr8yU4%P3xz|4h5w7^gjgTW&kK7JPOON^w@OhK|(q5=b8}kr+0Zqv}r_xWLrG75_ExZFQm#u+Mm37cK>UDV4'
            'JOgTO`V?N!hv(h*6`Zz}I3~e&@GL$_Hw6yC5wz)d?SX%+)!El?gTJ*N#Y3Njol5^|>{>n(`*f<ieLvs5b8_@sv~y)<pFc=(X{7U35-)TW9szH@5%1-UtKnC`9ap`J`Ea%t{#K0V8`(?c(tJ<(6uB}x'
            '(qp?=9?QIP9$)QGj((ez+e)tan(0RE{k<!tnp=BTlB!!1o#mR_)4CY7H~YGJYHxM*j?~<2^v|lh!MG|}KVHAPsD8Y*9CGSz5VnC)b9KgkaAsZEV<&V{yY{)ix4kg8TSGW*j+aJbf-@csbEaT842m=C'
            '$8r+(a}?Qu#PH(^_hMLKL5ko89Fq+@LXQDE5G%?CQxUF1Hkh7tP=pm0yNUc~F_>7S3JYsKm}2nQvv4A{n{e;ho~k5@s0ntH$cl(;u;7zeK(c5Nyjf2Jr=X{!Q8j1Dc9W10@j1{WQ;aIqiL5&0M4}lh'
            'Nl9PL>aH7VvASEvS<L>vw>V5;{4AD7%4lB%J}LK>Rk-C}eAn}kMJn%j8xm^QaeJY}(!2gksPPT6{sc{#H#`GBK~I#7t@H=z+q4{Zi~FGOz?WdR`U>>Cb`R{fEQY%K4#TUqv3axLB%C&?eDmNmY_RLx'
            'Jop378bSLE_z@nmRc0emrdoPeU%M4vR4?x`_)&OLx}salRG2RGX{f#CQ`)t2^2!sWyfVGVlO(q|)Ojbw3S5Q3V1b_f8w3lq_;x;4V2S@J78L4*bL7%OPnREX_L1IumDo9+7;%wS`iri6g;Y9A#xshz'
            '>Ssg$YN6)-w$2>(PRRzf_U=eGqxN23k3iksj$Y}FccKTazuUOFr14Ju-jb%<)yE;H@n+#Y&}**AJqXU65q)+-H?7CzlcArrG{1ZIaIQ7GG$V#W7K;+AKN`fjYd8pk4TS_*;^zbf-6#lt<O^j~q1dKe'
            'q6!KLas$-_yeYoeXsT@`j5&A#OAqmOxDj$mS5QNkknrRZRZ?{YD-1<l!3hJh1i69ofmCq`PLu4yl@>t3L6+DABOQt4$UzM;Cq(Q}ie!9Hw2HUcA~mwjp3^AWY{^#5>Z}=r&a<%{3DWZ>!yFzo30&rA'
            '`-8Z}AHQiOM5O$?HbOcro&;}09@lvS?1dt^`%T|NjpOp>zo0R2wfh|O%)9$N{E+!&RSV${il0+%+W^l>M`2L=ZrEe`04}@hFnniS35|2$AJ}8ulw6FToxWhN^DKk8<OO`7cPY#yvmIXdV!Zy6(K&Y('
            'GG?vy^2*zG!|SH2x{Z7RE=VJ~_gx5^ge!a0-TgD|)2(Fm&!nLtr~h11Tpen71aeDVmA+W9qi{Wm6*}^N=d(+V!f8@*xvzSf+^ICu<0GkaVb+jEV&{yat54C+(UO~AA=S>ByIHYuwLAoucUJ0WLTdw8'
            'KOM>%<ffUB-d)EA%h%i2G!<NzXEtISk!+p_#&spllfjq?6?mXN3(1yyh5g{DyA!wc{fW^-K7{US@5?8`74FL1?%iU!)_7?w4$gQi1I)pU3{c#$7}g!EMbwOH0}84QNMS#QpdX75>uPBb=>kFKPl8Ni'
            '{H)}7txQ?4-6b8wVS3_bfgN&QGfz_NAxwAh0+t*%GbC7nWRwk@ayk_pZZTyMP-D=ZDsli<azwH#mNe=%IkNB;BM+xNrX)UjAeD$#o2LrtlGTW-M5}6bR}4^X?%Lt1&D(svZuJkm&tVOYoQIr=U;hMh'
            'CikA_AtDsdfOjAZs^?*GN$_3g!7osu_PgsG)H_BrP9r_j#%C-d0}?awgQ|<j(E1gy6+d-9eBkTwsC*uVU;7pOtbGXsr@&cw!1f$8FNXQ#5BptZD`5qh>ud_GhbPH4r;A??kCSJdUi=jOLwLO*e-VD_'
            '@hknxhAD6uKGeqaLf`V8d`+LhPr?adbf2EH;Viwpcg?MbNsn%cVaK6MLsp;b3OlED9avE5>+};TsCHC7Arx18IxUu}D+ApwN?pn``)`-J6(&Yc5xeFV-TFK260W)TWzyMMgI^+n#K|1F1FpM582AE='
            'y+Rzk3F=1Z7!#ud=&I7M&cqlRpB(-yc<!zliE$w`k6a6`4bU`d4H(}+&G6M=T0&d{mq5b{B)eoX+<O5=i^FbM4%Y-53j1G?TW%|8C@vO)#l;1jEh9gdDBk>RPO|65(b8sT05xSt(YeH<s5<drDqw9w'
            'hXXX`r5%Bbp$KtN6d{P(kr`npYE9UVlnL6f^9@>YitfkqMS^CWj0Vlf8?P04<27T0<F_Jjyht9l(rM5vI|Q#8t%~2Q;`0M04WAt|>zTMRvS?5-62z}KOJu**TqfgViZ!y`p5CN7-AEp%yJC=L_tv-T'
            'PJio7x;;E#0vNW8kqf|M&A9O~2$=Hk!Osesil+g42)WZ7#vamr4zj0A?RUp{sB>IZKZ~@a-I~9ETvmj0Fvgz7)v$-3Lq-kQ0k6tuVEB!P;1BI{7&HYhf2FU3o{NzkCyaZ_R>5+z)7}z#8rG1X?JoXl'
            'WYNENr|l`cKGR;A|1eA?FX~rznug-DQ@f_eE$_jH@^$?Xy=}sneytC{S~{$E-Q7o^U$3%jdUflbGh}2#m-IgGkWLM0J&y5Rx}^7hSnAOw^YT-2zlOZgTa+OUCAWSe52>!53FpOOg*_jIxA`k$ZEN5R'
            'xxzc(S=f&Av!YvmhWoFh<3591ZV)l{yxG92T5@~j#yyZZ5fV3k4C&LM_NI>^^bqvC@k0nb1AT9M4}71(K>VRkC(XCL1*Y93)cz{;J3@*Zm&4<jCb#o9-~S9ugm|CIA)_n1*ou2qRzk3}vXt23mBrZ0'
            'mltx9x43{vw!&O0m<w_#H5J6EAQfa#D&)slhzdZnQJWy!Pl<qmquIzO$oArFJ&xK08R(cv9Qnk>?D(|<F&l2a#O&A;MQvEIVpfiw!?G1-e2Ut!Lk=Q~grE)8Cu&oDQrIeoq_EABE`+fqMtV8$0Tr{J'
            '<fCSPk?gmdD`dCVRf{3B9z&w1>h_ln(A>fLk(x8wa-;5y4V(ZDXGS|}kS!l8R=`$p-)2ZRmCt~8@#%)n3y?)cT(=o;464NbH=ct=V|2v~(i*tC^8(bMxrqLQWN`gjIL*%@!w2nxukbrRM&9@%T+sFb'
            '?%!O1HTu)gv<My`M{IYLFb(?G))IOO+4F!AQW=XrG_2ND@CaFBRAwwi7A@5KSI>eI*jJ6|e%l^+OTMm8`zCluxTas<N8unD-LGjf+<j&5s_~8ex)+Upko4}6Gvq<Oceku7-w^wE&l>WLJgi4z%wqML'
            '9u;@4SI0Lr&WGof+dH+chIgc!3kSRelZ5f{;XC0edV|0HLzskH-O0QDhN&=KxaknwbGv-YL1??vg|TcRq~VX8$&kF`07T|P?QQ!ZvK)HewI2eTVBj75!FK=#-LnUbhe*p^AA|V-@u8Ey@^4aJ_av;r'
            'RJotrJQ1FS$q?^XI_&Do23u*5PMw5sWpyQI&#f%Sl2%%bGuqMuD%na4IKf<;O$DVen}U)br+|Dy78NjkDhLZ4%@0z_A(ep3MLu!J9m2(tR3z@kl7@WZkWVN`8EBFS@`*4~5u_KYQrL#QQ`Cwq3Y)Qz'
            'MXjQNv_UFi@Ci|?mL^2aYC5iTe4@qbVpKAcBx?1Sskq%#CHtMeI@#~dYEixZlFKx&zh=1R4L4q^yTg6&GTa&XWfcy4_SmK1v*+H1A6&GSPQkB#Ni%hthqfn2>iQtM;UefW56(fYHtd!;q|tFh(NfZu'
            'd4Hc(WKhW?u#G%LMm4<%uL=*7u|q$F9m*uqe%nbnZvGku&%rV_6YE*)N?1)EG43mS8b6^q*Jw-I2rrT)Mw+}4kB=KB^K<YF`NJrUKZTr{Zo9nGVwAE?=4*OQ!n(FZxwZebJ7I@#^A-424d0P#uITvy'
            '3>n=Y9qwI2`jw&cy}WnPHDB{r_DWuTQ5@F0=(<VDm_8MEE>*|(s+$Q<sJHiOUJgr@I~xYPfZqaiclpq_;0%9zcKgSSPTp|`U>4G;Yzj;!)8TgEj^l98o$?(gpzVI+uH#TM8Pe|h8S-XB5&p=02<j)m'
            '5ePjAZ4>Z!i)@3zQ?NS>{Mhl+v4XTtg0H~*D+!^3jhIQRo1cMA@GQPHxqCWnz^~LPxT12{HPzj1rM)|MhH!P~PMkfvQzbElky?toyqu%<(n2a&OAB$zi`1gH(<KN(VFtRT{FnfMQiUOm_NX9;s}!s9'
            'Q!7TOTvqE+QiXvqsp3<dLw@loz2YImj-!6$mx@8wXv{7eG{dfXP@uFBQ>lm)wOKNysMW}!G3>Nx%xaW~8D@W#7Im8IRKMTXBzygNZL&95GEnx0Ye!nV;g*|pcLu9)-i%R;z~j!oX%*6{U;^ORqF77k'
            'z(<f}>a-NThosc~F*pMir2k@=Me5YicRWT~J+~&-lY!}TVe}R<s%ka-N;Z;lecyuV;(Bu9*dJkoI**K-gj#dhauh~Bj3V@%?G<QU2QQJG#x$sT8FrG{#(?zKU>BKhWa)3fdt@RujISX@x7tfHHo^w-'
            'H&SaQ%HLYc&AsQr-*7^?_sTmyg+GLQhmG0_hsm8o2CRTi*9~cz4O`&qE9xi06LfU{s@vBKBQ7tydAl^GU)7!Km7Dva7kWy)yMN<Dut=Q@J^DTiQ<SODb<j3gC*50)pC3QN-<^BycgU~1gEt+4MaZv`'
            '87QYS;a=&!voHzE6mDjmg#k0cGYNag3fvEvhClNjf|6<Ydu1+%rYYD<raudp&A^|bT`+PM{tTRiQFGup7%vb!e+10`kO1o1)k|nY^CtWzl&xew!2L6kaC4DnrNeIM(%o9zuc0dqR(I}<;?=1WXNq>N'
            'L`zj&3W}|=7~NEP0d74b;iy!ci=Uw{j-z;$qJjy<QOabDX<3SENHfUwGOqbiva-GCuyVb~wQM)~@oXo0!?+!FD~^T>`G>82h7G^(CBu$J3aO_fhtNnxt!Sh&>{tS0HZ2o_o+D-0j0CQHMO@tKsv;TI'
            'aIGA++v-ub0xhyXnCPnogH^*V{%F(n7H_QWE<G3<Gy`1DIO>+mS#Zbm5OS6>3zcrGUIbr4j=AA6_#Kk8*D9Dns>qegU>RvrufF4X(${x?`Ws|$&O>nTJ7jF_3-CC8S=LQ`_rQ1J%jA~pPvUOkGIGl-'
            'SV9h4|AbMiP^WenZ$RJ8@F6*3EP&cK;WIMX7@G4A93rP}d6o~byiK)J<y|~~)?OHU18MlPF{JZGRJ3QTxAt3xjotxuA`F{`)_;vS9Y){u9-JWej~V&`MDM<;bvb&y@xvPD!ZCW?u==TRN*I4--E_Dp'
            '-9DstHhiSqeMR#Ucpl%Nf7@D^p-zW>1GmB{c{+3(^)Wml&4lXfzk}cTiI9)J>S=m!_>R9}74ofSF_!IxC^y11m`$d^Ob}<`uQCw7aAywwta|`5+4p%BJpyI(Q2BCJL-PXsnf4M4T7cr4z6VA=h`nj('
            '|26d;U`^fc_jx}zdjKKCfPf)J2phtV5T<~LqKE?#6%cV-v}&zds}`+wD-PVa(c-9e&$?G#-LCH4+G_Xw_J7{c{-59D^W1xp6>?9`dEfJn{7obH-0rOCw*tsCHcBB(fa710ib~GX4LU2<kTi#u(Gglr'
            'i9=k~Pv?~ylS}gp$?7i5mm!$X65e*V8)d32mrP*<@Du<Z1k)9RqGoE8LQ*9o6jOldNJ?bsOtu4QP8(wmA}VtRBW`ERQH%$D0l-(31xX(R57Y*;F~Wji%fbBS0iMH%2tL%P_EI>^>UMkx(u9K5aPaB`'
            'xangRp+>(1DZ<!3O%dwtmnnC6TXXgH0AqpP8XVFKhxl@Bpf#gbA8akC_X@W6VODe0t|GtSm<cTu6aZE`4%DSCrMIY)DQhErNzuBZ7Md+mRDD~iN#u&5&2&I?^LcvmIngiZMGAUH)WvV64fMXK&pk``'
            'rT4_ts*mW5>UA-F`W&%SzgJ9I1)=!N=YKSAKV26qO|MhMIl$~6-xZYoIz1BK7;D4d0eIdtrun^x^Pj#-#XBI%U4Aj4w}HclrUCAgbY2|sdA5wBwClP>G;{^-<|E}I8a@3Z`di>U>MVh*Mh@Ob+r;xD'
            '`)r`Y@@d21jh|Ca8`iavPO6_D+I<cEqIr>qBK|sx`oj>|Uky0-uena&sT-+y%tLBYEh6{C@97u$0*aab4;_$RBr9v^et@s@da&|JkdS6MtrH7@4($qDpohbMITSt{uG0$8aQsfn;9MnqAC)vwqX;`g'
            'gV%y4Lmtw&^#~n0E)Zjy0am{|qJnc3?_E*{w%ndQFZC$73N!W=mcU7i06Yd?>M+-^X9`P=t^vix3R@PyXO79wm+7qeIWkRfmRnMov(gdxyHi1U?qrpubAj~~=`r9s7veT4HNr!E5Yj{&`e_oam?(8x'
            '5w|%(eZq;pAQ2bffg$)W#)5A7IE!HFgA3t7AP#B?2fZS~jGDQ_r1VokSKBKbCVeNB!>o_iM3{V|H4dX+3Sij2vn<N!pDB+p+6uhvW@Cxg7TlqaI@p?0qqW+z$9M&YcAxHJjVNDCzQIv->&ZVLZt{L='
            '9{{eqMjb7#CVHR3z4Kb2rLl(MgS1?9mIfTAR*@?o-a_X@Z=dI;+!IyEqx4^jG4Xro6g?JGyIrSs^2cH()jpw@)epc8vvF_s7><e=&2$PO|9mm-IAHgc={8l~rk{~2Zlr>HG)p>f92fr~y(DciX0-bl'
            '=g)lAFiBsKZuv#n9?*~CqThh5o510D<MRWK<40ZBFQbtg!KH^(>*y&KvenXRnl$lU@>xcc;I-cq3ut`#tMrHbC3>p&E?Nja8;x}F5A`A%*?S)~X&Y&H#R<BiT}{<BS829(9Ss=ukUm$hq0)&@07BRZ'
            'GiHh3uqrW`dF~+4V4nv_odXKH9-zBo7i}g*Gn8>HVteftIw9(?ZKwtR(G9l6Zt#1`G0JWsjG|tqKD!Z*M&74Ut$hBS@NDl9A$tTYo|i@YzeU}CkgDmf6vilBKz~XDDn9}_J`smV19KO2xR0{Nx<|f1'
            'rGt#FA!U8Zo?lvuEs#BnWZn@)g)&`0Q9gpa{2Wpl^W8{5a{xw79>Az^I~9_`?NpJ%9Rcb~cc^5Nn_-#G;hu{TnQDXPCNmu-f)3@$K%~qWAQ+aI>2Ly(1VpN3ab|S)$CyEaF&5;WQ5J-DaTaK9lttfB'
            '6=R0*Mwxx$@qg_SRB>jIV4Tr6TN!7HD9}a(n!0Lj){x$MduT$Xm(89%%FE{HKE>A>3VX`W8dbX%$GC}mDJVFxfnK8!i+d?FH{6ofOg~V9cj<1#bZMG_yQx`p5u;bpaZ%zkt?qSEfn-c`PmD;~Ll5a='
            'F#$NdD1RVk)P4`w;R^6L6G+)(*dnGh<1WoH{y?L!{1GwRIqGwcz7orPR#5IuJlQ`R#>Bn@xE(We3AzV-Zua(<^Z7@VW|$Vg_bpDmiCh1X&-fn4aiiDiU!oy9@WWqHHPYC{h`Y{<)%4W#hv-dSP2<O0'
            'rC+3#G`{Kx9aJ{bQ<bmKH8nn8d58|cAAf4_2|B6UNn=5NS9CAa$T6SLm)cio2=dR9ntfE-0Nj0uWpsH<VYlp8>?G$3pygv}Gubu*UJbZ$wKr*jgnhguPJ^zG(`E8|4Hqa6M7~B}h(2#p#yOmGA5xzS'
            '^qENcg2r4yrW5-o&A3MQMf6s&lwRkHkFW{zCZ3e`$E4}66Q&{e$iolf*<wd%WbF%Lm)I#`E7Cr^(!W4FSp0ncb1P}cNK^jU>LF4@>5%?paSiA%Ge!(3m2~#9VqmeXP@yvQ%u{H*d*mn-nqs#?q3V$e'
            'RW3?I)=}uxC=~f|Sj3VSg|Xb62o;GOP^2u20htA8iY!KDI#4OngJpb$AkY<vo?;w?EHw~-Ob$d4m>ht<^W*>!W1<C|m}r3un`rh5S0!4!B2`YaPb?*y+9e35MVq8dG$$r`MFpEXYaOBf*=oBzyg(i5'
            'NGQ>UhNe|$ZBe-+d~8uA6aB0)<+HIOED;F@c(HyPG&z0pVe06eGxZWhYKo^kpd{));!Dbu4^R4yy81qo_&@61aRGwp*`hLKJ8h8vL4&)Up|h$_siNjx`bK+=`c3!|e%LnZHkW3J)w-F~c`;PzhN>=h'
            'Iqvm7d7rQqP^arsZqRyA&0R&L?-r=qF^!zq6WNMDqM3tzeNo&h2;x8L;dyi6jogtx+Y|0X9Bgt(@D}LhpsGXE3TYk!*L1dKH4UwJh4$*Ug7S{gJi{wA5|sCg;S3G0e@O2eZqU%_Khrz<J2ZrIi3Z)9'
            'RMrHf&DGqZoGrj~i}E@-_ahEHF273Fg8<M>bc+vuonDmA6P6ksM}~6%sPH|BPffl|VW)BKbB8*=2DZ<>OC=WoF<`Iu99}%}f70|TI7e>~^I<E!DZ<`{kY9u3wtrQccnR@|WrI9=KLEa!&d7(?{fP{J'
            'opg)v3OR<?_ZcdFHs_gTG;o+PZ}gynlB37K0U|JcK&i|a)wd_yxW2`tvy>J}z+R3ddH2Xts0_s}1!)RhD#jjoFy9ILtq}4o<w2Qcd7=0)hhswqpvXc}B1^YIirWqhz*OWTj5xl+@MR(&k}V*^L<>^f'
            'WD9~ppvzyC9DqF6835x10E`9-ePi(nUk0E$LFu$4rfH+B0l=OO*mKw;yJ_wA_&!>jBcsyG9$ElKjOsPn*BZlFNN^m&LjS<zdMy1iyQiL{aAV#~x=pc~o>SkaBxyj+W6IVKkN%6g`A^H4FM5Y90eI$$'
            'inLwyru=_Y)$1a?sQ#L2>OP@8x=Yj#3F1S2Gj*MZQqiy4*_5#ycYBs<6lzF~;*L}v#-RH|6ohO9*nXEs`?jDc@C5UlyAkp&(OXTsAyUWm`BBaIJ$E!ibCx5s+@yG>bT%TU;d5vJjEULO0va;n6s=M&'
            'qhU42=v(zV8eWMgPq&?hV<+l0{VOzl#4TEHI7K7tKcS!W7irk^-|1`Jbs9JyzrRI$i%M6}F7cZB2BYt+_)Bq-;#z=@jq<Y;%+mWl7^3nD;)WB1rAmhZvR1&*k7J987YT{_L(%IxrJcr?X568Y)8MtF'
            'hm5|rMf8s}<u!mVdbQxf3efi^(02ttJ!q#i;S#`ZYLthyBBkF%hvcJc|HM<UM7lwSoydLfg8d4gagSd@1BRJ$h7B4-j-rA6WdX_k`-1t(dceTzS&W)?k9<;j7w0kX(iM`f$fZy*@W6LKAAqNkq#O_F'
            'aY~%S5X^F*r`pY#NjeUUIT=_E?RKdg9Hs^%Gf4*XL7p*QnG7ig1knov^m$1TU|*0P#*E|4+Kw8KUYN!i;1%uxp5(OnC*kX~X=*TEXRnB0Q>Hr9-ac1r4-N0GwmXvg>Fo~WBep2yz}ARfGkk;NV6XWH'
            'CXQ%EI^vpuB9zHJ{Q`w~7tMH&;sHLmzhX!gY6#k~o#u<~?Vs<zSd>SvL8ODqQ}!#g2&<-R``w{8)!$LoxJUG(?i!)vYL57msc$JjcV7$YTgB9-92LJ7>h`l39JwCn7eq-%j~y&e^WO~$+KgSl2M{X#'
            'sWTh*bFo367qc5d<u2{8EVhS#R!r+T4-~i^`RG6x7VjYssUCNg{!)PSYR}MZ^#&SNcZS~6?xK++F4BC!Z}g};fZ-_`KJg1$rN2zWX8cLZ0lz`>@yOoMT&12&elyh<DU0KUHx%c|*$P@}ke?#!eqiYe'
            ';8%W${uIZ+NV20q*>2#_=Qv1i+<AuIUD4|*r5(qYX5OLhr-3rS5B(x{MEv(O`2sTj@J0{(u8Q!hg3a~IqWxBB;yJ+2vP2$+W&X%N_Q;1-{ft-K9O*h4wj%(%g>0ngnXIQ?qJh=M^kD-BO7`LbWioSW'
            '-<~pWM`;gKKYJFU*`h~2gts^c@GHtvNX&br$xl^~D&Gm=&2b|1%ZpNY4y?2|xZ(cEfIKKIYp#nK&}GG(w~IA5HNeAr2z-+*$b_M}YMIl5rYvUw%2<g^esKZXAQc#}BV#ZOp`TAQ!!KUtgz!?FNuMT<'
            'Gsk7<qXI3NpgjMsYI|sO39gbV^tRB<T10|fC;Hl=(6$Tqt6C2BOB@5uwWLmg=9+U5tweekHqZk~Q1qShm@-6l<!tQOecFGq=+*v38rvi)V%On`ZxS^H$LJQ8pN|;)Hf_~Brn-qg(<wbNUZ%Z90}$8*'
            'puM7<OPS3;+9O4M0v94SiNVo~yv@`*Y&Ym<kCYK~0Fb_+3eq133_j4A3>@>VHn>AMXrHC4&SA&zj&fSr3WVz4zz7-CfO=Oe^3$Oc-=_B!YoM=J>417OjU9EF4g!K>N8O+|uwiy|{e7AV2#%cc4MM-O'
            'G!(|2IH$c#0~dpemuoIl&s9MC>#FmVw++AiAi8Zpf!D=jP+stU0BS$(TE!LmUAzhmN(b?mZ(|G|2IkO-*zqXN-7iuKW3Tfa>UI+6g!@!;8blZQgeJd+bM!JX8`jo!(djxcc!4pvNvc1G^ve8_Jd9s`'
            'n`ozeWYv#&z0E?92@JlBMC1?^KAk@LCF(oO+dXu^04cPvZ+|2r&|YsxSq~W~ut-u_dgMzAV=>@oC`wnTfI$R*`N>F#^PDP~A}<Of`5p>%JNN(!B)1)_cHK6GBwVnZp}kCeft;71nvawO7)%VntPzM$'
            'F5_&3k>^EDBqE?dR4$xmPc{NKCeDK3kK;Z~oXIbNfWZ`*)8v(=jx)yqgTdxp2yh2r&=$+tNasqe-NA8RM0aR!RQX);hxVd!;nCg>mUJjaCsR%X9GPfc@oe~NNvi(S|DX){(29kktIs6;deIM&-y9?+'
            'RY^OMzc!0eUC+}p<x(-K>J#*p|3Y<B|DhKQH>rYcid}{sRI(m7cmY&6a|_V60Vv#oXZ#G+#kSzppH~sS7vQ@nazl;+bl)pG=}$rm59w5@*Z6EmwI7EQ@`0|}y&s@GqMFuoJtD|6$Q=i<k?{+yq+v5r'
            'H#n+5{Tq4lD)n|6Iqq#*j3$e*_3u)%?p1nf;wN-LcZx<&{T}*!k%rDiP&re3kp?crgS@9cPo-<|m^P};FcY2<s}#q`xf?k7SUN)1y`ZyZps+VH;VV!_V$f{^9KnQl#TcOQBm}qDWlA~@^krUWCcGsQ'
            '?ot(>qrahv48F)^Vy*{;VOMc+2_~oi2C4o6{z%gtd3Y;p0Bx0ztoac_{I>uKx1xe}6--$8O!{b${t#n2P)N3-{$*rNEh{7Mh@QwktUZd5f)wSUl2(+1IjBOnigfv@NQd)Ti1UzwNMJ&lA`482>_cJz'
            ';;-SHSmv@L69yB4`aHp(=Mac;2Pejq$WTOfjO+suAUqtDJL15E9QU<@-Xa~2LprSRpb&@un9$Nbg%Zs^8FHuDneF8WwiM{?wxI3+V01qKFs%wC*kzoTEusY8OdPx!zhI}wo8gAT4gu*i&<A45Z$L^M'
            'ZGh-~M=3O5>Rebdqx&?8?tar`TTta_ge%c1YSR!bOD$ql$#r_DY!daOzM(tX-)Kw&IPkLJHdU<vYF+^hyKh0L^R@<^i7kk@FUlvRuv0N?L@Wp3ohl;_gMARdhn&W3e@PkH?h3@~Z>&_fg1djm;I#1#'
            'JER}zI*jkys-9NL9RRB(ID4y5?LA8CXe8UyOBGvb?9>nF2h}bbkLu~yNF<+{h>x|$fW9wiq3#Tg=DNit?O7TQPgz{T`sG3VT4`YzHsK}lhw==^gD1pH#VLm2Rq+O3XgdIGt-y`zcZGfx`@l{fGTZ_f'
            'da*K(^N``&9x`M&rrn^fOp1WvU?#!XM>O#@hT#&B;U)Z$VHW{I4;cc6uL1RzIr5IJc!@F@4zGFw?f6?@vSKsH@G4MWG(LSK$Z)8^RSg)17WVHeEY30{BB2muU0{zwQki>rV3>u{TVcAyWC(XKFBzF|'
            '9^OU+GOXfw5Le(q8D%*T1+pNw#e*&!<f-T!04-wt8$8I2h%rh;fzV=*Aqpt42%To77m^M%If4<}sbV~WY}R+wI4$}}z|bci{!F_hMU1(9XDQC)lc{u?VshD)>7os_2XX$JP_DPxJF^ydnE-dN_e^$W'
            '1}|kT9<hTu1iGdiMJAFp8%9BxF@GL?N(s82bLlVYtQaz7G3p>=OE!w$elL(=uc!=Ljgb7HsOx-)zL)ljdTd49qgpQ}jQgGT>HeTm^I)4S@w!cen*qQhKw_^}JlX4j#N55O$xoyyDF;wsQ;fmZ^E09W'
            'yvPRh$lj6XfWS?PB!9Loj$u;$Eu8Ngq5^N??k+G4aGe8nG-{^x+>d+qJCInt5n<hgO*E4InUCf0TjnB1zpdIs<7a$9mo$fP{tCc5Mo-UpLJzcOXlw(pyFz=OhAqU)r3pwJxB~3cpgu!AHv)+dfW*8V'
            'cvO$&hd4C6Dz2c5-o}KukO}b$>~JPTi6cS}5>J8|L5Lxok(B%^%bB;R+i84D(p{=K$AtJjO}xPJyaa#k1t!Gn|AmGgLOjE={C@}$sh9Xu++advBp#ytNv_dzsQ*x7di8*Tk_|{iXjq2OFtle6_|%YP'
            'jk&lGAS{9%V<>bhNXIF$Co}{hsw9Ml%!MeN0E8^dsF}#zp^#+{2wg}@C>=dfa0)pefhU7Tb95CX24lh>ga~bJiwcpM#03J0F=nktmOC&U!!$8wuSgsq%TBXjnj+EEJ`J+$lMPvp>*5m?Z0Qap!l$;`'
            '6DqZ~h|E!5_K2=ie6UPm9y^0IYoW`|al4_*sZ&srvt%{UI}~Xwnh!3F*Y%wb<0V5@J$bF@qJFxd6%{!Y4vvbd=*`f<(_&oiDcU7JEGAccL@%hfiOEx55R3FP#f0Tt(C~VLYIXp3ud+1n2h!eE&!fzv'
            'c=j8mscDDtALSEMj^gw=jYv2R2#U(^Yq+bs<k@)RnvcXIjj#G1oVSk*c36d<i4P2A$?T&o&_3JqBozEB7|BCg5J`n>qR~yLkL?8#pPr8ddbesHO_~i0dkdgAX(nH2Pto`Wd}=Si_|$xe@|VCM@ViVr'
            '1{;D}w~F@>8kTNEh;Tu9f^v2M^AF@FD6tif?3{FnO`11724SCTQ0JE+mmV-S<HGAW(&KTbD1<@T{W2wRdffR2b$hKXMjXuN$VZ%~+~Pc?ftd3>>davD-z?R0nrvPm@6?v3?2?a$I&W@M=j~AE%bq;N'
            'J$wQ6uWnOky9bPk9(86~42C)@EX8?}g7Xxpb2<#dJQo;|Gi1bwaIAA;aFxZhn8UWU+rcSH8!e)Zit`kaY~{p+y+Qah>|G;dOl+e?B?pSE&g>0>8==mD=>0~X0)K|hYNw^mpGg8h{gWWpK^geEcG*zp'
            'm~O~Z%n)XKhu&WB2CKY6L$k-|5gtzUu}76JWH44in61h62O-RE2y-V(&Ro<?B8|mM5qqVm`Y)uVB9n$q*@8{b&t@JL<w1)m`GTm6-GwmilBn-`l^)4o6H{uxL0{z#F?A*^m7jse`n3?!1>R8TRw(N('
            'LkpE0#eG<YdDbq+fu~o+)XpbyKMvExlymqPHRgm%V7|$<3AX{meNsWEdvL0kXgcUWh9KTDSd1UT(cb0N!+8&|oTGcTm{sn+qLGGhVx0_O<}~IzX&*hk0vYxHltAHP5a3MBF?wb`GMm3Nr)bhVpm07Y'
            'aqN6h;swn`8qRgMn@EzYQU4H^RA;I07DS}`m8U3gH}LVE{0JrQ#Uniql}3-myB;{sgps*j905Q=mgAS9d_s}@YCw}j3U@AdJwjd9<Kv_g)QiuN=c%R{zdHO5joXNG*f%tVKMq+Vrfx&d<o}7NYsO>r'
            'J|%@OMW8VU<<HVyXYeArA$F2s8dr~3lDjN!*i*%Y23J{+9Ler3N*4h!g)U*T<tNJw0eOjJFd-Jy8Qd|F#*h;OiH0AeQi1<es&pIF840mOE~`p{^nx8z1EABX7Ov-6Fv#XKBWX!CsU*46s30V|NMD?2'
            'Etba_@g^csMoAJ;-grluD6FHAM_}}Y-%<-#I#Tg_Y)Nv5fpq9jP<YEjy>%vKsLm3owtFYq)mCFpqOe#@E{x4svNUFIdlBaR<H}Sfook53Tb2Km!CUG%&08m`7m?AR9lrs+%KBN*o&cTS8mNNZJ7^zr'
            'Qipe^%TPb3IpHDlOIJW9rV2#9wbvYRS(L`qJb`gGBz@}WC*r9d>uC#QW!ms_bWi<_cmcl3W7^?+UOe|Qs=9lFW{J_)=?(F%eHRseK;Mer9L2$p(1p1r!prXqeB2aXk?}U&7PC98rMe^dmMcL=QGZzm'
            'iauaEj(7SRd5~V$HKRaMG@DvgGihQ>zoW{2RhE=<s>trTpjM4MO)g)ovxoVZ59*8kLgN0XAFYfp{t%@WRrbiQb(=_6@*-W+?jsGRbC+sPkOs<n6FG_sf#qQ&%1YMvACM^fu;On6>bkW8kSkFkm$m?_'
            '^KjwSj0=2!2ksxsewkv~0!Vs=a(CbyeT;f-gSv*@pxWJt_d0$>6Iv09hO844cOz_R_lc-#0U2XgSjQCr;Y)N^8qn_+ni#H%J)~JcjUd5wls+_h;H2VGU1C{rG1{?;3&|W+l;<fMV>BwqjhHaUg}(JH'
            'uGG0ed75-sGpf`W1ppT%aqU>eJqvJZQf*kxkc^HQnG=nFXj}loP^lAwdlqDIY);3aJ4+sA@w6}?9E>ty{5r~n1)QiN>+vB*?;U1%)e&aUAU7^3B22KUBTPtAB1}HfQiRDrRu<*$m7t6;InwlYiz!2G'
            'wfg6xQz5LI)@qIKqYt#E4b}(RbI17vI=W5w3yA8+%`(o)CUlA>*PzMI;2v?3q7{Wzx6vnBTJV56YlrB+qyqo(LmpGFuov;9Kc<SzP4tQUQ>yHJ0z!O^Do5O>zqPxm*Yro2tDH@_^KjdasB4pW#Nl_*'
            'FM1xNuvzpApNquyw4ySW6Wo)^s#qS5X;IWBG=UJlr9RQyz+<mSDINB5PrF*HJctPJk=BYgh(m^~=@G;C?5tvRUK7}D7ESB17=-aP?q1)Ss4Kh$MjSNtZ90z1?;vz`w!pR-H2FU4o2}G;>Sy$uYCDz9'
            '_?}j%c2ZAnr*Bbir5x^bX~kQHB`(M7>NjZ<MXdl({t)XZxCuzw0ne=4UW9HdX$|4+?zW=jv5CRASyXPK4t(yilcE`X3HvBx3n(@E1ohd0bEm6RvkhSD1n_Z*5sWusH~zqOABn2n;9%1+sRR2?FVWl5'
            'fZn(8lw3whTJsX<4s*)n9_k$UbWvY#XI}<iR$-Cwj>*rH8SFXeSqR8;%h0m`TiTeFjGl!oWW%cT7({^XD5S(_R{+OBZ^?zq2qoH~w}~i)Akc&8GVYM?N?aj^I}_K|H3J03m=Oy`aj$6<t^hQ+)KO-1'
            'YB_*Fzza=Uz#ZmpP5K~}1K?9Rj9!tF!`m+!2yB;tPk1GPA0s+z8GPE{K>sev;Nb8Q^pz&`(*}ojuJs8B&8_#bI7+7bSz`JvrS@iLRWo%ky6O&4m>~xaf269Y@-0e{_s#v3vVDdtA5*vX&rbS{`ou0l'
            'Nc|I)XYQhPim$1v{32ae-=>N&AJ8FP3nAJ0m2RLS*JVCl(F@ddXkPjUBv}#7B=SD|ZARU9iouZ!@j8F3tczcYC;xMxk7er$+(*uQZ;4EFpzaj^sM^6a+=nVlFj@&;7IU=u5qrTT+m*xI&4A1Y^nA~y'
            '_<37kR}bWwuJw$*84qbb`WXgIxlezoHUNzu&^(}U;PlVHZ(FJFY#7}?0d>U<_|@}qkv|_Ax*qUDx6l&tt+b9DY^wi&&Z&U4Ah3;qUl&fRmZ2O?8-cQU;3X~Fo*3k4zXe~Cy_30b1H&(y&yh!%`__o?'
            '>r~r<bEhw89K$YTr2q#m^T2N#;AcF+-1jGXnctTBm*2qO@_)E*4Y{fl2Tm&L>7CrSsF;G?MQE9c<CYm)eim$*EapCUIvSkQlhLo0o`?o#ZkYl1!JBa*3sxkfK|zsd2N09(NJT(<BufldaJL{*VQ!g`'
            '#i2feZW(+CH&Dp_<3718%8d6GL8A;hw~Sag5rHmLG|KS72<`(AI|6>_*TNx8<A7BSeQbx_?cQFUl@6l=@Cz_ygYo<ev{qYWiP~yUsL%)4GV1if_O28B0wd6g>t~57$FK$Phsi%<YTZFBZq2H@MzK<H'
            '<vmK056JwQvb~0@exYt5(=fC^{bCytm;FIi1$*d@;!CQkxIv3FuTvGe>%L(Ca(n!npug<p00`dtGJ(&ZQNQS=0A#aNf%xWc+6dZP2tYQeMkH`6^A6>h6mA4uFV!TlRDDI=B9DUhPN_QhorZ(+x7MUO'
            'i7erkHYfBbq;8pNSo&^I)miau&$ak@x1sMyoF38p@<tlSP0{Zt*U=Cr#G9&3GzhI-9|L*=W_(5mK!9M%@97?p*JB>;{ZBw%&O$(N9!y3L1V07@Jq-9YAQ;SroweL9v-@8NDwqN10v=u)+ZZsY84%0`'
            '18xK3CA>_T%zTl@s5e6pAxjN2A0SxYg2x=PT1;dL_xpeuaDnhXCWSBrUt|dOxsFG66`79WML_TsFrceCdC;W7GJ})lH#iGDGRCO<9E{lKWyv&wIq8`E$wD`Rfe*TLMqhdiFqayGVlXqHl*;KZ8dhae'
            'vXyOUkMhEZ0S+ZbAL?{*7A%L3X+s~YF?v;TfKdqYlaq%5Bj6E&{LnHJ!7YOk+zlPd3>fN>UnA_n2yef56<P+9WD!Q+6qesiFPp`btF;EU?}~20=-yD?luC39X4d%xIJ!*su|)KONo|R#gh_2otZ6}e'
            'y{qmdC@^otO^T-;<sVXK`M{LN7|<AP`in|BJii$;h2=@BX^r$3)ga1lRDMf!HFxM;%}p8%|92BgbA6aj-qcO+vI5WU231Xx=S<~jse3^@kjkT(@~$asV!8A0f@(|>=L_#E>r>ca`AHg)#zSOts00Xn'
            'ReYli_rHMq{zR*iF5$dH=dztdZu7gU+PxQd`DJNZ5mVuGWQklyZUO*dU4KQ}lxt|nY;>8lFaT$Q9A8s`1ZM)IOL0*)8(ecvxtV&*^$_qT%3F+w@t1sE8w4Mq5iFt!jP*H0H-Jk$%K^axX2C{gK}Ou%'
            'HWu70DmMQM!R-{wXJ)}>Krb5aOUn}jVON<20m08`0!MxwSF;E=3jYtp;B9zvO#hz+-<A3z0(^p0Z5N?|5yeoB0IL&+JX2I=NbX-;B%y1yP?+NK^T=S!$-=}C_Y9h{Txi%zPb5%bqJkR-(W8(a#Z<^W'
            'gM3h=+C3r+9R4f9z#P!WaUXfQR@=G<L4~jeBP<@^$^Shd0@Q*4;ZSq%#{}r72sQu5f<RxGCe(xp4~Gf8_zqLMBq@R?TOq=k*p~?i23y;A!y&S_Hqe$*1p>_G;II2s-+&0frJW_FVl6sj64AdF;_V)F'
            'j>1*>weL{8qO{^m>Z~3T{|goPj<?Mgy)k-q0zK1}DOjE%HHg~o$LLL{b6wp-+Ke~!tw9gKo4{c2r4W~ky6IS_x?0><)+BJdW^s8ekGZauSH^PI_>;0Of#dG4RpU~)dvmF3Lg#IO;05`(&OFa(sZ2PD'
            'RCI|lp#wV=53#}hbtKcbbjiUNV8wi*9+-R>BE3%jOz}3{%#JTne+~)nNyv#=<sYMRSKWZ%@Gs>C8qxqvZUhtuHUNRY0eJoAAp&S+1kT6n;0;FLLOi-3fWTyK-+4<~LlI1ZpQ9Pfy7pfL=C;CJT88LM'
            '`cH@Tj5urv3G(Rhc8cWiFX?5<VC1!t;A)tFRK;;E>+lZzjU7A)Tq68FY9m3ThXjBB7lGID5E+3A4g(J%)Jz@fs(z-hr!l#IVX<UwYh5kO6S~km=x_j-P=zoMIS99|a{9qxpr?5nu^{Ilk_UX8gS4d|'
            'Xx(p1Ke&0CWO2dd(P0QLCnC&*%zx;hMg+)VAX=u)+`no<pMnE92x39CAKIfafe#W4;nvkK1*abxhsieqOc;b+sz%=o=x}JZm(7eCNpNuc5+E?P0^m!-G)QQ6Jvyeb5wcxiRG+1sf51X+k2lf6Y_)g#'
            'C=9A;3P;^T{!!NFJIYj7NB)nx`cI0PFZzTdQKQA8s`FO*84#@NbD37F9@8lF-8}*XYq=@wAKaBb+%kMfHzl_jH(-r&F!*hykd?<a@y(SFj%LGRqiTd_^m?&+B0jwY2FTP*?$uhQn4EC{0^F+#_RI;f'
            'N0HI-CIZhRTD|f%Zp}Zs2=g^W>bEp~6HkLB7bu=C+K+F`febeT$_vpi2($TDI;lV)xEPxDo^lhn_&=f9%z~T(eGKUJor`<E9-r#55XilPFV5#qvM=RpD4kQ0+hD;MX2B1^dV!2V9u+BIXT6az*zCdJ'
            '8tz*~;d?W+=ZVfP{|WIv%H)qZ5B`q@IR-=?T;IwpxQ1iFMmArN2QTvE!K*whcwZ{3xP=FO7qK83f!5(A&lpUtezvf$cXIz8#WGtCVnL%bKTmku@^WOlz$_QXf-cz7ZdT)eV?h;p)L2SJ7NSUIHBJom'
            '1cXe5hy}TQ8bIXou#*Xp!$73KV8JLJ(Dg_%4oVLTvKo5`Pz(5>N`hFh9gv3tiGwGSkcEVU1-)WHkL|Fu(}X%5FqkRFhJr5o&_ENyz~J`1^ue~+avaj?d;;xVCU^ygA`J93M`3z_(-3S1F{O?;PMr)n'
            'V_v6NRZ;DSlqT!n`v=O@4)53?y0v>Y4{b8xjkvi>MNRfT_@?v3sPe1ykqQl|6CTkKw8>QQD8)|0dg{&hY@KdmF5jseimHT-xG^Q=(TugFiowyGb(~X;LiVvh>{U<hycYN22i1%W4xm0(OwVR-?=+1`'
            ';|kV!c|r6|c!e)&eSO}+z1ga_nce~zk7!HdE&&lQD4)(h2twQn`>ZcB;yDo2peDQ;8kh+e;t{uk39ILOz_*EI`e(!eo2Wm3Y9TI4IcYi#Cd^-o*Tm;QVKNVz-vpW?I3xKOT8waTomk2l$zD%5xRMkb'
            '{|yKAoRL)g8xDdAV;Ozu=FQ|V5Gd@!C=3S*J!t%fP?cZCZVcuMmxy+sF$!N|6n0vLSH&#)NGdD81^T`ZCZr_@1<#@=>OvF$b48`zu7QQc3Ts|bkub;P<&e$}6he!^gcjCfZ`NWRYq7=^2ReisLn;?{'
            '%OD|^wZ()yzvLMs@kD|QMF9ndAOnv)P{P;?Xd50u|2{YIb4J1$um^=+QWVd{Ik-52fu$f-1pCp<gy`S*jRqe5Sccn!3BB88Djg<A7YxV2kG5Jn^wI{~;w!xZ?HMEV!J%EIz=J74Bp4V|u?lUf&e~Q^'
            'hDV(S3iC#xTS3#K7R?H>{w4pTE?%Sk7m8j%&y}tcmB>ZbiB+O5_Z9j~zF5>(yiKpDf1q(wex(=nSE!DAw5|h%eb|}!T{{tN?Ay^1Seej*8`DhX(aek&6occ};|o7mjY{F|6R!h?ELF|w+0=!<aJLc{'
            'hXKSLVnQyLRPRW=W8Z*TeO?pdcMnyFv-$wdd$>(2b%jy4!IJ+d$L5_z+T4ht#xi!?9wU|?v=NZH263(Cgl8U0@>1O9YhXb%4E|2XS&~_aX9I}Hs^^HqKy5xZ)P9KX!rWG)cpX5DS?d8}BL%YnuWAD#'
            'J2S{j_|II(bhr%{RUSIrEDCl~<hFl<!j^yO(32A1qFScGu&)Sq;2P0!9n;}T;s1rGWoh<4FNHMW@jU;DR94As_!-y`BP*NHA-kQDhq^~TS6FIF9r!OBk~y&`UwDVYlhFj{r4z@5l4RtA!Oi1L>2VT6'
            'kPSf)p@Qc~Bu`q>rp;Cl1i^exo+poES@uja#r^BaFdHHx!C;e8=3zs=Vt>#}LL}%5^;L3OqHmAEkv2~Tc8u980TU(dQV=J0$dE8hk_$F;6zD?(%-z9;L9k=2302x)d&U@qg9TH40wa2(E`o4yBl(+>'
            'Yq)99qs87iV;*2$u4f(hYz^r)Qxxb&do35eJG?+6*Ne*dO{iRL6r;L9C=^S@I7Ea0sDGjfGybMK`fF6T3eWpzhE>b}d&G5ZeI|Ei?vz&~?P#+S<5_e6Qq;t=M9)>%C-M19^^8mpK-CSD%>m(e%6U|9'
            '7;?K@nx1<Fq2OJ_q4xm1U)9k;AEQ71s@|aZ7){K->heS10#p938kutm;Fu%LqOt?P{wg@wgLVK(3+1c1;(@#eY*)P;x4Bj6x%eA~;3iIGW{IDW4)^3hbw9qQa0Ol(5Aa>-++}-{b$LB=G=OO3j>jej'
            ';(iYhSF%67-Q!Q|x8Pw9-bC%$kH$bf+@(z-WnWu@42!TgH$g^Tr#eq|@`xtvWqsZ(rtHNpY4=D}?d8}IZ++MVU7khQ@`4HKN2pKkAyDsTv~g|6SX0*6Sya^D=pItkLt)P^Dw3NLVbT~vVHD~Da}Xh#'
            'bJ9VHZkRMWk1(e@d88?hQHYwH<ceq;s`Jb>@qsnjGt!CPLBVV&*rdUDI;STdqmXCR*&bwaRLeLo#$1zH>oIAV68+hm4gu`EI>MTPHw`w7RWKAG+Z{6C==gO}BSY@yWe*4_@v>Tj%8?hx*ZKs9X4C_U'
            'U1z|b>4gOb0dbXE(7TmfhyFoh`lxFd5iT6}AvSZD*8W5p${_^{MS<@mu@-M0@)Dk*EuuDQD`r8qh;iM{(?^QsVshOVSl#sl)pI+_Cc_0np=rDL)3Aa&6<!r<v}3aOBcHu4RV1_mjHg9;EZ?kF<SZ;('
            '+tl?b9Kg@i%)m|C08lQZu6yx?dsPdm8+Q`^A~jG~uB|?#5uM)w`ZlOjI(-V0=(3(rX8s;iPN~)hDC+&K9+u7t%s<leJ((UmFQI{4N`4(~3%VN?hywszHM`);!H(#fc|kM*ivxM=@-aSD%A&lNNs&eQ'
            'LtxRh7LV*^8!4_6pE4FX&hYq!+;y=Aq^Q~k2rdRGs(0Y;uG&f+c=8XV7`?l#R+7!_;jw3UwrPV1yF<0?aE3i$ECQ38#pDBQS3eT9>>C=dOQ;Be6rV^v2j77>|H@Eo#OTx=v@ax%%o+az6_%N@s(Tcn'
            'qp+xu0uqs@7#y6Z1n00_?e?%@GSAs1G9Kgj5Y;wk2RyP}or=~O#-s2+k&=VkBpPDPL!L;IA<>@5(37kLurM<hf+Up^`!pExM4>o>SrN&KKdv}Nw4ikXRw0kr`QZH=O#Uf~DDR+5iZQk?;2055w3s2x'
            ')()Jaq+ql&G<%{?a6~suH3i1>Ll1v|6A?;~IT^)~j;5^o+Z3rQ8uKMu`1@AP6q)j2nM={XHA%NoRCHQ`XTC+$p@o07v_sUx*4n9DAtu*9qCMIl2=l{@;tRt$s@uYo|6WU}&jAE*?`lS59ze$Xy(mxE'
            '4}dI`%44}_|3hVMJQK!g^@KDI?3Zh1Qs!<pKr{;p$-pl0rD_$GaI$<)zK}|I2xG{EF7HFJUR4!@f6E<Jdad?5oEr^s0bhbYe$@<2eFqZ$xBR)DuK~nSz~Vvtss<2SHOGz(0NhZHN`HepIE2%4mh1tm'
            '@FMyYbcn%{MPfJdm10n;c%SnX&h+0v?j6H)_$7GI$^y-!#<^T9UPKFsR^huEz`=Tsd&^gnKj&WA8@PBpM<n1qAJ^j?xre(dXNj=0G<YMA8s8@@Qko??ED<>WP5y5S{Qs}y{j$_?F^?MGkc!IB)7yB7'
            'Z6FLjZvriDBIls2(a+@+n_L4iYHZ7cWoU}ab7RyvD;?wQ?o`YhyOUwsxVUnX3NG}-h>B#yh^oXkZH81knGkW1h_hvuWd<Mu#i+oxbcL-N;4y+XyhM0LjZMHKhT4@lU@@7)W7?QJ=?Y96yAdmbLcQ@8'
            'lA)gQcCOfAz&HUBWKfC}YVb{yJB$(8DBD>I@V03F-7(%CUXI-fDOFw;8&ulj=rXmPIjZ}7<jT%o8&RuE?Xw@dU9x(gqiCrp`!=O0`?voPMU#=vZ>f97X%|tl?U%Ni&R`O=1|yAUm2XgO?VGel+e(Ak'
            '2mVGsy*qQwBVG42z71!TN#We}S03GgR|)J_CWY`|$Q4c3u<3Vcrmix6`rC9(H@P!Dx~-c>UASBNL(K1%a3OE8x``c+1!A5wk4g^X#(yFW&c48%*P8H<oA7pj)Oll8?X37rlVv*x<~^dQPCW=zKle=G'
            '7X12yC|09$|93ixnNLvO6BL6NQ7KOcaBUBc^&@1}OQ?{?Md#uoowJwM<mk&_XZ<(^JR?}W-$6w%U<KgS00d@pCj?eW$#|2|<mbKE4C*t7g683zwumCRb`#x5SV8{@g{`B4c{q1`naby*<tXGbRV{{*'
            '9`uN67h`pY-#*cMF&qfppQ7W8>r}l#O7HbDGUSVZxbm4rm@QdC5q;ew$Gh`Q>1C*qV7NUMbrV;r%wTgR!?aFy0(Xfqp2aYp6&^%7&-RWuXt07eDk!kM11mfLIf+HLZLNaCqTmBQj4&Zf32ocs0o>t='
            'cf#<>AtRzgTw#TWH%uFwkr%@lv4EEk3f>Nb%|Z}on>U)dYzE{jHgB&mg$--Yu$o98ueKTN3Hm^jDM=X+;EVUg4D5)vO9>9^uD4jD`*|4=EczHjQ^xpuJ2EEw>*CVp@@g~G(86R{L0HACE=J!~ir;`i'
            't&|xu`g>}juCdR31gorj!AiQSY@lux81B>z&K-3g<+}I;Y_r>>(FRSqitZ+z*SKS}L$1&waKEPU(w8?<vp%d{uNP^rp`a7qs^@b<RTAC|;xEJWF8!9#al>-zRkM{2>NZkk{VDoZxr(r?<~}KB^lAot'
            'ZYfLB_JU<z()#%yfL?Ca1glyA^Sg>15Yx|?!WiIOj@y2lM!V+HyYxVslr`f9eJY=pGxa*nS4_*Aa-IH?Kku4yhu)GupNusiE9B2PrrxC{EK$II$K&ET^KATpd$=_jOM$^z^sJ0`zD#~z&kI3IULgMl'
            ';HL8&3gdJ1B1&k$<Lk7B3g!bpA=|09=X{p!g1gk=8^#&7=Is*r|2t&(RfJ5vOoLWSslB$thdz&NO8?9fOwKK$&{FsC@u@jRS6RACVRNUa3UgGtQyA>2aVQI8=MeA}=h<NeM>-CR(Nr-G%#2_=j3mXN'
            '?@EdSv=mYQZR{XNfCprV@vsSo7+QQqykv;q?wog`g<>&`;6+yduCKxYZ7HBRn*q&&HUmJ$yE|~DZZBEA^&R-oQDOD=#d|8EHcVE7K3-T2q1a(%HmB&#7N5>ab6`k;+8h|(O>YcFV}jY11bo?3#<Vj;'
            'q)qkL#Q<L&6fP7hI>~a{H&eX2$k;+@e*K5<rp%5bXJKHcYtk%w5xc&-7p$S*u`{JRrgLA^mgm-Aq!YTxc-*{C)XJbK7onCK{kT`L2}7j@Y9463y!tGodHQgFY<2!k4}i@9&Z-jd(KW;LY%Er6W`F^U'
            'mjJNx`V%N$Y^1?+aieDAU%w{a4x{Lo$>!}pnh-QAED@h*jIvfh?!3|!$Phaw`bI4ULZ%K)ZGb$jm&UrM-=O{Sr`@=(U&^0N$GWnQ<<nePt9DZUtP^{&=3*@j#-A2T&scFfEGC&TgnV22f9V_Eod'
        ),
        "fine": {
            "0": (
                'c-jTQ2_xDI008hOk|M`sUMj3qD4A^2rG1L`1>Q$^pFo?IbCW1X&U9~u9I3F%nMw6WhnOq(q)<qCzu#YfeLVmljAePQ35uV@EnV?s|2v75<y~Rj=*itP)wgQ)Nhhq~GOu?b?_w%{xGP;OCksp@PG>>f'
                '_r7O0B{;w`8_9x~GFdb7<gB#+79||Xwf+0FUv=Rv@$(B~09rIyzU!$898dz%w5C>kYzOreuKZ<yUki~yC|e?~Y*8cm4t$HUW~PbsB&V<JWsKIRyIW}zG5oNh`bQTiG>;mZ%k&?nTg`ZvAt!wDQ8CT9'
                'mk_N9lwcOrx0S2^N&0jHv8f2$8I<YQs~tb{&`BTP1__(rKd+Jg46<W}9K~z_Ak26+Q0>;Fc1>=APc~lCWygr%QQi`O>-mx~yaf_VsC7%QI{{SDQPZ(n-ZqNe@}nAgkoks^FLAni6yh!x_{%S5h`go>'
                '+hay#gcWQ9KlTv$8<i^M`?GVHTgO@$hxJ`i^_Q$+RZ%0C9JVuUPi343*oGFiefQctjCF6YwuQ-)-L>-J?D{Z7(vRfzmjvXf0Wthrs#Xh&o6;uTAgzbt5@m0Sm@`49qoHi%jBOfXSpAto5mMkw_Uz;;'
                'beO3_f+b$T*HkL*ar+iV+jq7{jpu6#VLxSa3leIEs_Yaym-6+Wuokg?oNeSoWe-*B$H{&1<UknA)4h`aNNac`Z2_;gWz_rCqG>yH@*ExMC-o-^_Bv64A?#o*<FP(nUXLFSQonIow+5oN7ZN+A?jBP@'
                'KJs~#5*#n(wdIcSkgB^f+aLPPb8XWMNZ*d<4&n}hH?rY^h`7XT%r(`+9FG-T1zG0;-$$WOK)TvWl09X}=8BHaD-$B-$Ogk<16v}gyN!%}Q<df$<F_6=@mR3;3BJFCo#oI(QT*cq7znZ_`Vq~1g7YSC'
                'Xa}j`5IGy@)(#v{Um^1oB%U`zdfePu0jDRae;zmPtqveZex-=(QWr))uDV})4hkJ>tWyoTx2`f2DUc6TYm}5ZLv5Q8-Vm%>{{9YFM0lNfT>*qY0Bu;J>#i_QGN`Maz89|WaM&X*5WkKMY+(2km;(Xv'
                'ZVX|Tvn2`Qn5$?{%pCjgnNRlKL(jC34mq?vfs-^+db>$;CK?~Jcty|$QiCsV#a@=T5p<|v{b(&p^b(hpWhz0YUJVO|@w08{x?pAdDbWU`&%c!PS@S&clFd2nU2C@B92;uS5jTN&-yyv2nvjuvvzVut'
                'Ee3q36MeoVlH_TjaI~0hVbW)34%d;@2-N6&X&2YvvnVF9PI0cX)!$)#T&!s?BfeWXp(qS%kiu`JVO4QJ2Rm6s9CHy;JNj#D&FN;2GM=(8s^Z_gYT3><a<g>1=p$9iTni)|paOR(_bc>gFZPS`L*E*+'
                'OJ4iAqc(a_{$lyqxmGBWW?ie{{_`aD6j*dY+YDyfM$>Kf6#v~DpEBwC1TknSi6jt<ml(|)#cDwtr>g7trI)J=WwbW#$~JDM29Ds;TN+RHLB7nGJgjch;U*3lF%EHTo#^1?@Na1`K6v`&Z<Q1CV;s6@'
                's&bji4NJsXE4q0NqC97Ao2kpciaPpe$`EcblyltqHo5^myJx$MRe_<@c{8$aIp5oq6?sNKEMz^I;f8LSR#Ft<lnsRPMNyDo3bs;LxZYi1*dp!s)-)POQaQ7Gixk{u*%zp{k!)``w>enk0_Z+7SR-ZH'
                'PK(tss_lr<HBI0S;a{4OK1XR3$af?PmSXSXFYx&$(6TV=vouNXe*JKU>zuCoeVn{JUMhbq-Mq?_HWbI4NvjVZ$2h4g?h5B3;lTxcXrfto?>vISW^3k9PpQ~WmHIwdgvtK{${`O>'
            ),
            "49": (
                'c-jTQX*a3~007`2SyK@bDN*(%MMYen=bZT;bLL-^vPR34WGBl_NJ*i^nl)RYcO-LNl|5afB9VEX-+uF@{dCrCXd?v&B$F*xX@i?TsZFm)<t(z-oNS*?J2b&BykONp?T;{V%$)K0CvTFXyry#}h{ya0'
                'z8Ee3<7gPGuvfUcP_50;$L~4&vlXM)pq|_Go_-obf;Wv;HY(5nJA&oTof3jhJn4+bQuPtmJ0I&5p+c>o+jYXT2ODxFov~3$GpbRZAy^?=bojg3yrBuqjR@Anr_QYvI!-}MBT02pJ!47OFe5g%AYHr!'
                'n<@RLCu`LX=~sf+b`mBf6;?sXM<2AoR&1Ik1LKG_F3I#1KX8tco+ci2QF*Rh)l#Nk0N2aWS1)yIJ>W1vHeAv~OL%~j1ALE{PF4E%VGEk-L0{p`XzHUOb;zC0ZUb-k6S}@9OSs66UBt08q02yf@W!8S'
                '#Sh;@IP&DzlW2Az*`cdtb*5@V1g{xCcwON!68FtnM-7#YrjiRzA!juA(}bEmPv!;VZn$OZ22$G!#<_uV3ctPhYcG0{uGRwieT2f0J{iQ>x%j7{y73p%rLc5rKCLI5Bs?V?HsB>4$Q~0uJV=*yWQ2Ru'
                '{g2?UV9eHK4)dUpXN_t)Cvgl2V5UkMz{!{-(F*+To!Y=cuQubhw(8kWSjk<sVLWY6o3rwiGC4<)`A{RrMEeRjbWK_Piez*ZH)m*`LET5#U-x<HixlZW!TMPJ<amu7$Y<@B?GHm=S25ju*vDp-{Ut;C'
                '77hH1>3@yuSjG)mpuXeEPGOCXAYtHH&McWaMdZsKyN7hlBHI{n@n`aaI9003^6=yDU73!#%3DkH+iKP>P#_$lF*)!#d#%P=^3{;C$coyYOKfSVk<G=cfxNNH$_Xjhs-gnTAZ~za>MP$hB5lD$m#pl?'
                'SKfP0-}BO&kJDOCupfV2%)^u)rDv1hraKGYf(c4vWZ0M}?jrX(Y7drZ3lEuJOVIE$MAekAtFIG$rCZ$9OIOJbMFOyx)xMNHswuX*V8)S@wg-%Exe9o%Rp==SUdrVTUG*#5$EPpoaNHw$AY5{Oi}R@B'
                'faiky|M25uRd2)9!w-pvy_iis{Dc>|Hv_eHl<7Jk%b2@f%F8aia|0Cgkbh|_xl=f+Ano>nEc7GpX227Qm;n|ws6igNDL{ZMW>-8eMBAjrKQ$1a52m{;ejmxaY)6mDBlYc2{z+ztQ#@~n9eYU5E8O}a'
                '`K`Usr%DQ{%b3AzTVJllT&{MPJ4T~U*6>PazIYfcvJ-^;VEgY(Rpjy}>Tgp%<CP-cN3<P+LV;M08tG@CyETxeIb!R1`gtcwGnlX5Ng9%7Ki<Y~9i%7?be$-Eb~{$SSb8CXoG@di`rxCMx)xCpPZz;@'
                'u4e?`I!)<GGiHcQlwTu`brCyj<&CoZy9V@=EK%pLZoPmSPoZKK(en=_=u2Ffq3ZQ<8(xy%5Tk7^w)^Sty7HUF8s=lvn-{5e5EtDv2e&+=Ocgw3Xdkm=Z`G!eicfaZiUD%N1xbWB%{_GOl-R~5Z(q}7'
                '9|*|?LAz6DT1;AZVVC+TuPRXZjL>RD+it6Pd&$}xh^8k;{X%JXRs1lPt(_uT2kM=(l<EGe!<Fc6Ac-LWi>A<8FJ!YbYq2fPdILXmBt3j!n$}SkTM_3G`5MM`_T-Bv5*h}hu6HuVn=qE8=)iM?_aUw6'
                'iM-tm9o|AM?-v>FVA~&6iw_l{o|wj?%=z&Q36I9-mg`Spd+sXWlBx*N4m+^!0BK<rIkQ<}bLL&W=l@`UjJ7)WQz~yPmAOJtn4|66^?Vb}FF~q>W$eLk2fQNd9&)q=E|{eK587`Bh5'
            ),
        },
        "sub": [
            '2333333322222222222222222222222222222222222222222222222222222222222222222222222222222333333333333',
            '2333333322222222222222222222222222222222222222222222222222222222222222222222222222222333333333333',
            '2333333322222222222222222222222222222222222222222222222222222222222222222222222222222333333333333',
            '2333333322222222222222222222222222222222222222222222222222222222222222222222222222222233333333333',
            '2333333322222222222222222222222222222222222222222222222222222222222222222222222222222233333333333',
            '2333333322222222222222222222222222222222222222222222222222222222222222222222222222222233333333323',
            '2333233322222222222222222222222222222222222222222222222222222222222222222222222222222223333333223',
            '2333233322222222222222222222222222222222222222222222222222222222222222222222222222222223333333223',
            '2333233322222222222222222222222222222222222222222222222222222222222222222222222222222222333333223',
            '2232232322222222222222222222222222222222222222222222222222222222222222222222222222222222233333223',
            '2232232322222222222222222222222222222222222222222222222222222222222222222222222222222222223333222',
            '2222232322222222222222222222222222222222222222222222222222222222222222222222222222222222222333222',
            '2222232322222322222222222222222222222222222222222222222222222222222222222222222222222222222233222',
            '2222232222222323222222222222222222222222222222222222222222222222222222222222222222222222222223222',
            '2222232222223322222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222232222233332222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222232222233332222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222232222233332222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222232222233332222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222232222233332222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222232222233332222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222232222233333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222232222233333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222232222233333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222232222233333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222232222233333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222222222222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222222122222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222221112222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222221112222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222221112222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222211111222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222211111222222222222222222',
            '2222222222333333222222322222222222222222222222222222222222222222222222222211111222222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222222222222211111122222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222222222222211111122222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222222222222111111122222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222222222222111111122222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222222322222222111111122222222222222222',
            '2222222222333333222222222222222222222222222222222222222222222223322222222111111112222222222222222',
        ],
        "order": [
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
            [8, 12, 0],
        ],
        "tables": [[14, 4]],
        "r": (
            'c-p;O&x;+$5$^h?SF6=%pG_c_;FB@I7-NhPiwQm$u?QiASQfE}MHnF#A&d~l2V+by#u#CYF(K!iLQXjZpG{bV2_c8zlMg0;O=fz!yT0n~nfG?R_Uyj-(Lbwux~r?cs-Cx=o;>}BJUMxKDo-Ci`Hy^f'
            '^7IG!_~hx2^6AObpX75ndGbGbCXeFzr}6y$k3;yQ_x~%O4d?IWlgE$$DIYz4d@3J2dUPsJ#?zyd;q>6-<hdL_98O0MA3m3Z2gB*sg9p#$W;ng~-tc&TINiQ~|GC^bzJDqQ$H%8~_ug<ix_9qXj>pse'
            'qobjyyLV6J;dpv<_wZC6A0C{_`-gXi+753G^&Z|ll@Aa1pUX#guRoWM?_M9MIvP%YJlg-)K;^v~;e7M^f$rm5&&Tua@8r|tJKxGD_YeLm9~>WkBM<K%esXYp`02Id!_Vb+#|K}?%lC%UOZN_*$;(G~'
            'zLZyv?tCRL-@W~nymEN^YkBqX*4Og-!Ek!*&aH3c_1nYg&D%GJ)2*9-k~eP-cW>Re@r_)&KAiU6z45i|y)&HNetW#z+y6@T-WX1Q`2F>-<n5Qn$JPF`@$T6WcH;}#dv$*}y|(|k?7cpo-WX4B?SCeF'
            'Z;q$8ZakB{Yx`fzJJ<IAEc<)c|01`qz56#gdT0Mzd2r*_ck<-m=-=|uy$3%GO@HwCC;3tyfADv4!vPo0@#5lv5D*{X^eLr?4~RD@4lV_mw8;M)uk~{BOpvWF1;ko%C@5`+^26QbNZRF?-X~&}T9lP}'
            'CqT?c-60OKP$<c`G(Gq+(uWF=yDZ*m3lW0il>(<KWG5YcKm2y+==Ev4r>LH<y$#iKU#9LkzAqwrn<?e&xB0QRku7pG=lHlApI;aoFdSR4o~_v0EkklY){q+A_fvoL{g8FLPgHLAy&EnP5{$p?NcMJ5'
            '?b)9CY>3?6F~_#Hd#Y`!+VN23A!^2g8Qb6yOfTFXC<Zzu2Z|>yh6^+lKrjx<DjCXoGCg&aXqXL1IYn~;L|>PttAsRxMtDi%9-)9R=p{7(oS6un3dvns^$MKfAr;do+k=WpP#}1I!Zni4zM}Lt3+4cx'
            '!H8X!e$a$zE}L0zhtnnQY{b4FZZ1u)Qbsl+v6P90#YD&roZiK7k@N<`8%kZPE%uon(*u||S>n*h+!L7>#rxH8Tpf;8_#aO6v<jEi6c%n`RLm2fW3tthbc&o(g(6l{OuVjA+4)MPQt4X8D%H1I=`WL-'
            '>WEQSuEr`-372DoE>U2nWR;t(F=HXa&E+e@;}vb}i>a#1!-Kzi^~#v#a_p0w{c5ChbyeH0b*)}pQ3q?EOJHuy<P-1iiG%l%C&z2wYo-{TgC<^?BPPx{EduGP%Sq4cgI=fldK0yy1(;<ZGV{0$gx~HM'
            '_}j1+Or^Y_e0W+XVhiFql(XB@Iv4)7Q|XbMvE+&2_gj(hDfjknVE=hR>9wm;vYrU$il(Rym<P>1=%RpjDl?zcoJ%VJnl)j~s$vdtv@jG)gkfrzE#nh!GlNzIUb=)sLt2Rq_W3SV4)K|TO}r;%2uoNN'
            'vJfRW?j>ft4$2sm7ep4cQm&C%OXLGFHqY(Ev##dZo#$ufBo*6<6<j3_qFgRlYH3>$mn1$I30C$MvRuiGbKnHA;uizESp{}-W#V5-$8dLr>dx%)#Yp0B0;?K$TVl|wz_LQ(E13ml7CzOYJSuS|=C^?z'
            '#mUkqp{&nSHM5x<*eid@;X6GiDX)}qhqLEXRff)5O_Bw|s_00#7Q4&!Z8N=zOHiphK?v?s7bHeH@-voKL+;((m}F#jPRr7iJ$GVAMl3Cf*vh*5%#Qjbb0BLyP&Ey@nnzU&ta+HF9>__fbQQy$K7*dA'
            'vZTWRhOeX~Vp2A$;vW$(-CP>3K1i69ob<-2T0hj1NT50*A)ZvYQ7KbZ7MUn<C1C}<WsJ(nK@Jo18#r4h6Mq};)1eP8-Z+iqR4I*%DV@nf={UcOH8@EUp(e4knIZ;C(|tEZV?1}`Z+PC4>1m7_TG~ZY'
            'LO?e>c0`hEv?9~k#RjF!<L!11npz5%nmW}-Eipfla)Fak8~0JI_i?y-KMfv4RosWC`177#r!TJHlrcA|G-aswWmp`&X;JfL82Lz&k{L<#oT76%&UctfjHQK$OR*dmLmVoKbv{5*3B)c71;i=pTdj&j'
            'IqsF%fzHvSs3ef4?z72Zl{Bd&rdh?%NHz@x6S2Uywp`H+mz3jJSk}L`NNaAj)YlY`I-V-nf#Hnra!9)sTPaAIVBmM@S}1A;j5E4zr4X+b6Je#og~T||dt7|S`~qa|g_3Hm9V=}aSG41;tcwz&fr_gt'
            ')rt%AfMjBlZAlg_U^^5#^<o!cv)8heP~1fvICo+xrs$>gVj5b;IHDtjA*~W6&8IHCL@2r{G_^<xLDmseTT0;xI4VG)EG?MfjB4(noLL0@!DI~d8Kn(59T*tI8sN@g)&^#FxkXHE%;kx4pP?;eA|yhB'
            '1f^wgN??1zGhCG*q)t(3r-GKETDifFBrVfbaD|v;=8uuC>?)$Gi6$ak5LuFA@iccFi?~^IbyjjkPU%eD+FWiIoXWQ(oKF2bik%(uvH~BkM0i{~C#gh;XHfqjtnoUICIUT)>NN7F)H(}H!?a87NV2*+'
            'Y8(Pf{0bHgZ6?c{745Yg)e4Rh0pVr0M1W!O0G_sqk9Rsd4L%Goelg7+WfpBV5CSg84iz$fNgDOebh$IS4e3X!W;kb*CVHtffa?;B{Q>pd(*;Rq09nC6quCg{a;-E~otZq$n&1eNfitn7xt<e`Bi%bY'
            'UCgZ07m*9})aq=ugE8unXzRGEsP9-wV|CXWHeuItRij;1nqftx9n&-e3mUAznht{DF3xe7sZvQIHe?I4H<2VMbyqfnmK;X;3UNfcn&w7(N7}V>u6zM$SbN*|4h5&K*t4!3+y|=NJH<ltB4cQE+(8wD'
            'VXVtMiD1`+ynK=6n=RBJx@gMeSwR>GiV5p@*-WWK85&q-fi780DW+9BjDGFy#Flt;dS`W1J1KblJ88ph1|;iuYT#@Z!`to8TG&p3%k2;Z*Qj(Z`I<sTFmIPAC=1>xGVk;S`d8wdI~n>U8$DTC)HKl>'
            'E4<o7GHAFc(@Q*yxy0M_r1+4QW1<T^NvKB20meum6vX)@o`s1@rAkqsOg4mEoG~(IU?)O8Q#h-moT;g;bd%LUYRo|wD$#qAlIMC`?2C{^^=m;7ler`!i`rZ4J*m39(sN}ay-+IcI)!)UNt(rolAK2i'
            '?C2|vGuGoL^}Z2KDvJ)dcQR-x`I!Mrj&m97B*-v9oH3=Mp(#fm+QJa2&7K-f_o-S9(A*iaOjVhxCBu~xapF8%kw%<MfK*5Jw)|4W&c)P<h#zV9iRnp}s1tsK1vrO*D?&ZJGr*{i_$d-Z>3xNU8vN81'
            'XlY)WJtg*xp89Ih;`PjvwBai#Hc{gV==B!bb&7HN3i9=_Tu;J@XCPN4K%bM90w+oM-Y1F3bP6@vSv}aPShf*VgEQki7lR$ic{Ah@C<SFgL$rydxq{oU!pJ@`65aZ;HqD4lrI=ZhQQPI}%oyGIk+rIo'
            'jd+>MDeDL*`b(9>uHp4075XbKYrd+W5h@qo-{jcDn5kKiN#_CqWUN1KVmAQnSa2;oqqs5<rk)0+>7erDqkO9V!Z^VuDA3tP@r7X#2^=s9Fa~qbQ7Fb-!SL5yw?rcSgk&4!4%G3L)@Fe+<M77wgcU7o'
            'xSchcHjKS+tSnl)bZv4iz(NB=>PUpKbE8lU>B8|oaobBVq9eUA>RQf|uIjC+y4eZdVg<AmIbBd(T7+EF;KrTojMU^TN>i{@%Q#RE|H_ZMo?xg1x;ine>t@>pyz<*-S8T(yBKwIf$J6xl1_LJ~wg&3K'
            '4hNI@EOj&c(;CRmthWRqkXavSqwoYO>XL7<y268=-A_@uvGYr1QW+1a99wI+(yVpls}Gd0C=9}?qm5xuZ4F?a*{97FN)-&;ns5$ggD}2bZ5+=Sl+{8|aX)OZxN<km>XNufyQW*PQp=(o#Tq<lR>%xp'
            'Qchbbg#N<(JZ*TO9SL@N(HI7~5rN;fv34%^JLV1g7uUay<@$_o2ZfKNC%izY-DtlEpz!<8f|VGt18nXwmNmNyx?)R+!6i`}o0&<O)zzUu5G$hq3`|)-lq~?<u}!eRo}IPgIfZIr>}i$7j@-1=$Y_ic'
            'uuDE8!EE|cs_YU-h_frb&A`~JD=dIUZ8gXe9RGuv6s#%N5d_Z`A-g6yw#>|IX>e?aHZ}qk)N22JyR!%=Y}jT%p|P6z$&h2{W0A@ii@R65qm>OENo?L(GnaR0`q-JZ$7si8?{Bh~W6?JTHD6(&!sv%{'
            'H5kyoaFcFHN0z4+o7wV4v-TDl)g_wRL%oScg_vT=C$qg>6H0+v9SoecA7Rl!2(@<EaJXo6CT3m2Fzc*^4Hg`nVfBYq#H#fMwI@?4p`%C-Ve6x{Y?8MM>^?AK@G5Yk!nLL8z_;kRICr=WLTae2PE?pc'
            'i^Zj+$vcZGG6;!T&r8J!eW8~6(uy1XCz_Qzi{iC<fSg{+TeS*iciYO$VoWbmN`WHQ?M({nj~Z)43=S{WVB`pmPT+JK@E3a)N<z@H5^HP+lFbn!Y`h8K5bGm3?*P~gfGa&dip?w70Cptj<I>$Z-gM-$'
            '+!;6Qj>Ed?F8l_U=dMiM)n$Y<9Xmlgs?wQqb9&7@CGGSfQ!=_-!?dbXZ|g4Icew#heZ%=jFIKE&3T%HcLksKdO~yxCc<9t7t!itM4pb@3Wzw7>Glr{dP^_KAt!cAdU5kdu66`I;WGHNSDSJ!SSq5Rn'
            'H5i{Mqurxg1hF~(ykxPIii=3Iz02jy@Rc=n%0kJ8b2>E>8%77r8eEOiCTqOMi!FIz=f`^cxACKC31{oNM>e*l%$lWTHldth7)ZOAMPs!Xvm@3}JU3b)4PmL!tTChDZ{p*QGufzQK1LQRllHTm2h@-?'
            'Gj<+Bl7&$YJI7G$ZfNdKHMW@K2FZF+bB8`Q>UH^9MoC#5kPCez=co>A31w`^H+NY`)3+6_t=z#PItJ>lc~&V6p`jh&oU`I**oXyZ?`t{p5Rq9PhI(Soewjl7toe70!dn`~ftZ}ztFM4yX?GK9Z5EX|'
            'X5IjU2C{+D-ihYtd*&2hph=!FYt%d44g4QCMOSbHpf*M|KoyHj@}2|Ux4HNU71K`*ub1MJL0ern{C8X9H5}n#D+P?PQ(#CIE?ZMr44v+B=#*wEbxM}grn{|FO#II|(xVpA#R5~nRwk)S1!iiy95bep'
            '&d|_tt|2bOORQC5ZsA`SeiCY)^ogjCbWyiS>P%8|I;-<YDj^g>8dVqdlkgX!);d96$hxtHW3_`(n`mTn0<s@sOD=8j7_2jA6yF{Ks;_5lrXBxEhy2X9C3P|9YnspOP)a2V<)*&^ZRB{sTC+<-7h2}8'
            '(qezX_Qqdk*WU&Cfr0&XRb>EtgDXpVNy6f3v5ga`m9=`QZEr2Abh%%zr*YvmEKLS+Gn=$(PKPC>sp(f1KUW1dkHYMy1qvDk>o*nu+Cv@}QQVSHJwFPXd(-2daM$>xqBADlqMr-9A5eWy$Sv%&J9ihN'
            'v6FAU)o9r6>#zIFcCnrFvbZ4~XPJkUl#M0~VV#fW_WJT(wY9Gv8~U)EecZxfwtsLg_S8}(G27u-qjkdRX76&#sIdZ|=JsrxEqou_9}q=_AOV|oIyOlHx9}mtMR&X9uY#4|A#{r};d%L6{awSR{wXt}'
            'WkZM}4>#D|#z6HohVwGu_6mZ{=g~|tXl-adQ>pDQj%@6s=DNxw$+bQQ(8ApcA0f0p<J%rwOS_`h@@1@L!nLh`opTswKFNYLU+ZkVOf(oEmKJi>1ImTe*)0XN`xu(c62?QyRW6vDN)TB1N{;<T=>}Zh'
            '`W<b!%)2?9c!SyIT9Ws&FJF35!ad$l+KlG}@4sb6RF5z;b`;cJI{3vm$gGh_ei6NHagigJ!^*Qo=H6u<&C>XcL;1NA`>E~q?b^T?n~jCFg?a6MNjal!K-xw$S(mP`QdESl-O`D9(-amR-ehL2#Luyg'
            '%{s7bX0F`SqIQ-!CUU-+y3Ul!Af8Cw+iQhJDYTf<3WS+{U9h?5-JtRKKfdlde*'
        ),
    },
}
# END CERT


def slope_T(o):
    """Derivative of the zero with respect to t: z*' = zhat' - (R DF)^-1 R g, where g is the total derivative of F along the predictor with
    all coefficients enclosed over the box. With w >= |R g| the correction is bounded by the solution of x <= w + G x. Returns Taylor
    model of the total period derivative."""
    Q, M, N, R = o.Q, o.M, o.N, o.R

    ga, gb, gr = [], [], []
    for i, cs in enumerate(o.full):
        y1 = Q.y1[i]
        nx = Q.y1[i + 1] if i < M - 1 else Q.y1[0]
        f = series_tm(o.ends[i], [], (Q.J0, Q.J1, o.rJ), (ONE, 0, 0), False, 1, Q.tab)[0][1]
        w = [Q.J1] + (y1[1:] if i == 0 else y1)
        for v in range(4):
            L = [c[v] for c in cs] + [f[v]]
            wt = w + [Q.T1[i]]
            need(len(L) == len(wt), "slope: dimensions")
            ga.append((sum([e[0] * x for e, x in zip(L, wt)]) >> P) - nx[v]); gb.append(sum([e[1] * x for e, x in zip(L, wt)]) >> P)
            gr.append((sum([e[2] * abs(x) for e, x in zip(L, wt)]) >> P) + 3)
    ra, rb, rr = [], [], []
    for row in R:
        ra.append(sum(map(mul, row, ga)) >> QR); rb.append(sum(map(mul, row, gb)) >> QR)
        rr.append((sum(map(mul, map(abs, row), gr)) >> QR) + 3)
    w = [abs(a) + abs(b) + c for a, b, c in zip(ra, rb, rr, strict=True)]
    need(all(e < x for e, x in zip(o.Er, o.r, strict=True)), "slope: contraction")
    th = max((e << 64) // x + 1 for e, x in zip(o.Er, o.r, strict=True))     # G r <= th r
    need(th < 1 << 64, "slope: contraction factor")
    mu = max((a << 64) // x + 1 for a, x in zip(w, o.r, strict=True))        # w <= mu r, so x <= mu r / (1 - th)
    x = [(mu * b) // ((1 << 64) - th) + 1 for b in o.r]
    for _ in range(8):
        x = [min(c, a + (sum(map(mul, g, x)) >> QG) + 1) for a, g, c in zip(w, o.G, x, strict=True)]
    k = N - 1
    return (sum(Q.T1) - ra[k], -rb[k], rr[k] + (sum(map(mul, o.G[k], x)) >> QG) + 1)


from fractions import Fraction as F
from math import isqrt

period_bounds = {'h': [], 'J': []}

def check_period(o):
    """Prove T_t < 0 and 1000 |T_t| > (12/5) T^2 |J_t| without dividing by J_t."""
    Tt = ball(slope_T(o))
    jt = ball(slope(o)[2]) if o.hch else (o.Q.J1, 0)
    need(o.Tlo > 0 and o.Thi < 21*ONE, 'period bounds')
    need(hi_(Tt) < 0, 'nondecreasing period in patch coordinate')
    need(mag(jt) > 0, 'nontrivial patch parameter')
    a, b = 1000*(-hi_(Tt))*ONE**2, o.Thi**2 * mag(jt)
    need(5*a > 12*b, 'frequency derivative bound')
    period_bounds[o.Q.chart].append(F(a,b))

def summarize_periods(near, hrun, jrun):
    for c, count in [('h',len(near)+len(hrun)), ('J',len(jrun))]:
        bounds = period_bounds[c]
        need(count == len(bounds), 'missing period checks')
        n = min(bounds) * 10**6 // 1
        print(c, 'patches', count, 'lower bound for |df/dJ| off the fold:', n, '/ 1000000', file=sys.stderr)

def limiting_coefficients(A, res, e, Ts):
    """Refine the jets around the already validated root, then use exact fractions."""
    K = K128
    narrow = decode_fold(CERT['A'])
    narrow.rad = [1 << 38]*6
    narrow.p_box = 28
    need(max(e) <= 1 << (192-90), 'refined zero too far from centre')
    arcs, _, _ = fold_box(narrow)
    _, _, a, b = fold_spectrum(narrow, arcs)
    v = [(x,(1<<38)+1) for x in narrow.nodes8[-1][4:]]
    ts = K.idot(narrow.tau[:4],v)

    def ends(z, bits=128):
        c, r = z
        need(r >= 0, 'negative radius')
        return F(c-r,1<<bits), F(c+r,1<<bits)
    al,ah = ends(K.ineg(a))
    bl,bh = ends(b)
    tl,th = ends(K.ineg(ts))
    pl,ph = ends(Ts,192)
    need(min(al,bl,tl,pl)>0, 'unexpected sign at fold')

    # All square roots are of positive rationals. Round on a 10^-32 grid.
    scale = 10**32
    def root(x, up=0):
        return F(isqrt(x*scale**2//1)+up,scale)
    def atan(q):
        # Alternating series for arctan(1/q): 40 and 41 terms.
        lo = sum(F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(40))
        return lo,lo+F(1,81*q**81)
    x,y = atan(5)
    r,s = atan(239)
    pil,pih = 16*x-4*s,16*y-4*r
    def show_pair(name, lo, hi, digits=16):
        need(0 < lo <= hi and hi-lo < F(1,10**12),name)
        def fmt(k):
            t = str(k).zfill(digits+1)
            return t[:-digits]+'.'+t[-digits:]
        print(name,'['+fmt(lo*10**digits//1)+', '+fmt(-(-hi*10**digits//1))+']',file=sys.stderr,flush=True)
    hl,hh = root(bl/ah),root(bh/al,1)
    ml,mh = 2*root(al*bl),2*root(ah*bh,1)
    show_pair('-a',al,ah)
    show_pair('b',bl,bh)
    show_pair('-dT/dh at fold',tl,th)
    show_pair('fold frequency',1000/ph,1000/pl)
    show_pair('h splitting',hl,hh)
    show_pair('T splitting',hl*tl,hh*th)
    show_pair('frequency splitting',1000*hl*tl/ph**2,1000*hh*th/pl**2)
    show_pair('critical multiplier splitting',ml,mh)
    show_pair('relaxation time coefficient',pl/mh,ph/ml)
    for jump, factor in [('fold',F(1)),('symmetric',F(3,2))]:
        show_pair(jump+' cycle delay',factor*pil/mh,factor*pih/ml)
        show_pair(jump+' time delay',factor*pil*pl/mh,factor*pih*ph/ml)


def frequency_main():
    log = lambda s: print(s, file=sys.stderr, flush=True)
    try:
        need(CERT is not None, "no certificate embedded")
        r = verify(CERT, log)
        line = json.dumps({"interval": r.out})
    except Exception as e:                                 # fail closed: no result on stdout
        log("verification failed: %s: %s" % (type(e).__name__, e))
        return 1
    print(line, flush=True)
    return 0



# Supplement: certified pointwise periods in the full verifier's coordinates.
def point_period(o, left, right):
    Q = o.Q
    need(not o.hch and Q.J1 > 0 and left <= right, 'expected J patch')
    def parameter(current):
        a = (current*ONE-Q.J0)/Q.J1
        return KP.rat(a.numerator, a.denominator)
    t = KP.lohi(lo_(parameter(left)), hi_(parameter(right)))
    need(mag(t) < ONE, 'target outside patch')
    # Coordinates: three free gates, four states per interior node,
    # then the time of the last arc, all relative to the predictor.
    shift = [0]*o.N
    for iteration in range(5):
        need(all(abs(c)<r for c,r in zip(shift,o.r,strict=True)), 'iterate leaves contraction box')
        p = SimpleNamespace(**vars(Q))
        x = [0] + shift[:-1]
        p.y0 = [[a+x[4*j+k] for k,a in enumerate(y)] for j,y in enumerate(Q.y0)]
        p.T0 = Q.T0[:-1]+[Q.T0[-1]+shift[-1]]
        fc,fr = zip(*residual_at(p,t))
        c = [sum(map(mul,row,fc)) >> QR for row in o.R]
        r = [(sum(map(mul,map(abs,row),fr)) >> QR)+2 for row in o.R]
        # Each pass starts with the original a priori bounds.
        err = [b+abs(a) for a,b in zip(shift,o.r,strict=True)]
        for _ in range(40):
            err = [min(prev, abs(a)+b+(sum(map(mul,g,err))>>QG)+1)
                   for prev,a,b,g in zip(err,c,r,o.G,strict=True)]
        T = at((sum(p.T0), sum(p.T1), err[-1]),t)
        shift = [a-b for a,b in zip(shift,c,strict=True)]
    need(lo_(T) > 0, "positive period")
    freq = KP.scale(inv(T),1000,1)
    print('T in ms',show(T,15,64),'f in Hz',show(freq,15,64),flush=True)
    return F(lo_(freq), ONE), F(hi_(freq), ONE)

def frequency_points():
    patches = decode_run(CERT['C'],'J')
    def validated(k):
        o = patch(patches[k])
        contraction(o)
        return o
    z = F('7.358080536481')
    print('Current',z,flush=True)
    lo,hi = point_period(validated(41),z,z)
    need(60-F(3,10**12) < lo <= hi < 60+F(3,10**12), '60 Hz estimate')
    w = F('7.8575827403')
    print('Current',w,'(coexisting saddle cycles)',flush=True)
    lo,hi = point_period(validated(47),w,w)
    need(61 < lo <= hi < 63 and hi-lo<F(1,10**8),'coexistence frequency')
    o = validated(63)
    print('Current 9.81',flush=True)
    lo,hi = point_period(o,F('9.81'),F('9.81'))
    need(F('67.83762862054') < lo <= hi < F('67.83762862056'), '9.81 frequency')
    # J* > 6.26 from the full certificate.
    eq = equilibrium(626*(1<<192)//100)
    print('First equilibrium crossing',show(K128.lohi(*eq.JH),22,128),flush=True)
    point_period(o,*[F(k,1<<128) for k in eq.JH])
    print('All supplemental checks passed.')
    return 0


def verify_local_fold():
    # Local proof kernel and trial data from AkiRA-COM-FP, PR #176, commit 54ac40e7de20057b06de5b132125d40605571084.
    import base64
    import json
    import sys
    import time
    import zlib
    from math import comb, sumprod
    from operator import mul
    from types import SimpleNamespace


    class Fail(Exception):
        pass


    def need(cond, msg):
        """A check. 'assert' is not used because python -O removes it."""
        if not cond:
            raise Fail(msg)


    def is_int(x):
        """Exactly int: bool is a subclass of int and is refused."""
        return type(x) is int

    def kernel(P):
        """Ball arithmetic, rate functions and Taylor steps with jets at P binary digits (sections 1 to 4)."""
        ONE = 1 << P
        HALF = 1 << (P - 1)
        Q = P + 32                                             # internal digits of the elementary functions
        ONEQ = 1 << Q

        # ======================================================================
        # 1. Balls (c, r) = [c-r, c+r] * 2^-P
        # ======================================================================
        def rnd(C, R):
            """Centre C and radius R at scale 2^-2P -> scale 2^-P. The centre moves by at most 1/2 and R/2^P < (R>>P)+1, so +2
            is enough."""
            if C == 0 and R == 0:
                return (0, 0)
            return ((C + HALF) >> P, (R >> P) + 2)

        def scale(a, n, d):
            """a * (n/d) for d > 0. Flooring the centre loses < 1 unit and flooring the radius loses < 1 unit."""
            need(d > 0, "scale: denominator must be positive")
            c, r = a
            if c == 0 and r == 0:
                return (0, 0)
            return ((c * n) // d, (r * abs(n)) // d + 2)

        def imul(a, b):
            return rnd(a[0] * b[0], abs(a[0]) * b[1] + a[1] * (abs(b[0]) + b[1]))

        def iadd(a, b):
            return (a[0] + b[0], a[1] + b[1])

        def isub(a, b):
            return (a[0] - b[0], a[1] + b[1])

        def ineg(a):
            return (-a[0], a[1])

        def lohi(lo, hi):
            """[lo, hi] -> (c, r). The centre is floored, hence hi-c >= c-lo."""
            need(lo <= hi, "empty interval")
            c = (lo + hi) >> 1
            return (c, hi - c)

        def lo_(a):
            return a[0] - a[1]

        def hi_(a):
            return a[0] + a[1]

        def mag(a):
            return abs(a[0]) + a[1]

        def inv(a):
            """1/a, after checking that a does not contain 0."""
            lo, hi = lo_(a), hi_(a)
            if hi < 0:
                x = inv((-a[0], a[1]))
                return (-x[0], x[1])
            need(lo > 0, "division by an interval containing 0")
            num = 1 << (2 * P)
            return lohi(num // hi, -((-num) // lo))

        def rat(n, d=1):
            """Enclosure of the rational n/d, d > 0."""
            need(d > 0, "rat: denominator must be positive")
            t = n << P
            return (t // d, 0 if t % d == 0 else 1)

        def idot(xs, ys):
            """Dot product of two ball vectors of equal length: exact sums at double scale, one rounding at the end."""
            C = R = 0
            for (a, s), (b, t) in zip(xs, ys, strict=True):
                C += a * b
                R += abs(a) * t + s * (abs(b) + t)
            return rnd(C, R)

        # ======================================================================
        # 2. Elementary functions of rational arguments
        # ======================================================================
        def exp_q(n, d):
            """Enclosure (c, r) of exp(n/d), d > 0, at scale 2^-Q: reduce to |y| = |n/d|/2^s <= 1/8, sum the Taylor series, square
            s times."""
            need(d > 0, "exp_q: denominator must be positive")
            s = 0
            while abs(n) * 8 > (d << s):
                s += 1
            yc = (n << Q) // (d << s)
            ym = abs(yc) + 1                       # upper bound of |y|; yc is off by less than 1
            c, r, tc, tr, j = ONEQ, 0, ONEQ, 0, 0
            while True:
                j += 1
                den = j << Q
                tc, tr = (tc * yc) // den, (abs(tc) + tr * ym) // den + 2
                c += tc
                r += tr
                if abs(tc) + tr < 8:
                    break
            # tail: sum_{i>j} |y|^i/i! <= |t_j| (q + q^2 + ...) with q = |y|/(j+1) <= 1/8, hence at most |t_j|
            r += abs(tc) + tr
            for _ in range(s):
                c, r = (c * c) >> Q, (r * (2 * abs(c) + r) >> Q) + 2
            return c, r

        RECIP = [0] + [ONEQ // i for i in range(1, 400)]   # RECIP[i] <= 2^Q/i < RECIP[i]+1
        FACT = [1]
        for _i in range(1, 80):
            FACT.append(FACT[-1] * _i)

        def E_coeffs(n, d, K):
            """For z = n/d, d > 0, |z| <= 12: enclosures at scale 2^-Q of E^{(k)}(z)/k! = (1/k!) sum_{j>=0} t_j/(j+k+1), t_j = z^j/j!,
            for k = 0..K.

            The terms t_0, ..., t_{nt-1} are kept: nt = len(tc) is the NUMBER of retained terms, so the last retained index is
            nt-1 and the first omitted index is nt. The loop stops at the first omitted term t_nt, where nt >= 24, so that all
            later ratios are at most 12/(nt+1) < 1/2 and |sum_{j>=nt} t_j/(j+k+1)| <= 2 |t_nt|."""
            need(d > 0, "E_coeffs: denominator must be positive")
            need(abs(n) <= 12 * d, "E_coeffs: argument out of range")
            zc = (n << Q) // d
            zm = abs(zc) + 1
            tc, tr = [ONEQ], [0]
            j = 0
            while True:
                j += 1
                den = j << Q
                c, r = (tc[-1] * zc) // den, (abs(tc[-1]) + tr[-1] * zm) // den + 2
                if j >= 24 and abs(c) + r < 8:
                    tail = 2 * (abs(c) + r)         # here j = nt is the first omitted index
                    break
                tc.append(c)
                tr.append(r)
            sabs = sum(map(abs, tc)) + sum(tr)
            nt = len(tc)
            need(0 <= K < len(FACT) and K + 1 + nt <= len(RECIP), "E_coeffs: coefficient tables too short")
            out = []
            for k in range(K + 1):
                w = RECIP[k + 1:k + 1 + nt]         # exactly nt entries, by the check above
                C = sumprod(tc, w)
                R = sumprod(tr, w) + sabs     # |t_j| * 1 + r_j * (RECIP + 1)
                f = FACT[k]
                out.append(((C >> Q) // f, ((R >> Q) + tail + 2) // f + 2))
            return out

        def recip_series(D):
            """Formal power series 1/D; inv checks that the constant term does not contain 0."""
            q = [inv(D[0])]
            m = ineg(q[0])
            for k in range(1, len(D)):
                q.append(imul(m, idot(D[1:k + 1], q[k - 1::-1])))      # sum_{i=1..k} D_i q_{k-i}, k terms
            return q

        def q2lo(a):
            return (a[0] - a[1]) >> (Q - P)

        def q2hi(a):
            return -((-(a[0] + a[1])) >> (Q - P))

        PIECE = ONE >> 1             # functions involving a division are evaluated on voltage pieces of at most 1/2 mV

        def rate_coeffs(ulo, uhi, K):
            """Enclosures, valid for every u0 in [ulo, uhi], of the coefficients g_0..g_K in f(u0 + 16 d) = sum_k g_k d^k for
            f = alpha_n, alpha_n+beta_n, alpha_m, alpha_m+beta_m, alpha_h, alpha_h+beta_h. There is no case distinction near the
            removable singularities: psi is always evaluated as 1/E."""
            need(ulo <= uhi, "rate_coeffs: empty voltage interval")
            n = 1 + (uhi - ulo) // PIECE
            pts = [ulo + ((uhi - ulo) * i) // n for i in range(n + 1)]
            T10 = 10 * ONE
            En = [E_coeffs(T10 - U, T10, K) for U in pts]             # z = (10-u)/10
            Em = [E_coeffs(25 * ONE - U, T10, K) for U in pts]        # z = (25-u)/10
            Xh = [exp_q(30 * ONE - U, T10) for U in pts]              # e^{(30-u)/10}
            an = am = bh = None
            for i in range(n):
                # z decreases with u and E^{(k)} increases with z (positive integrand), so the end points give the bounds
                pn = recip_series([lohi(q2lo(En[i + 1][k]), q2hi(En[i][k])) for k in range(K + 1)])
                pm = recip_series([lohi(q2lo(Em[i + 1][k]), q2hi(Em[i][k])) for k in range(K + 1)])
                e = lohi(q2lo(Xh[i + 1]), q2hi(Xh[i]))
                D = [scale(e, (-8) ** k, 5 ** k * FACT[k]) for k in range(K + 1)]
                D[0] = (D[0][0] + ONE, D[0][1])
                ph = recip_series(D)
                if an is None:
                    an, am, bh = pn, pm, ph
                else:
                    an, am, bh = [[lohi(min(lo_(x), lo_(y)), max(hi_(x), hi_(y))) for x, y in zip(s, t, strict=True)]
                                  for s, t in ((an, pn), (am, pm), (bh, ph))]
            an = [scale(x, (-8) ** k, 10 * 5 ** k) for k, x in enumerate(an)]
            am = [scale(x, (-8) ** k, 5 ** k) for k, x in enumerate(am)]

            def ex(cn, cd, den):
                """(cn/cd) exp(-u/den): the coefficients are (cn/cd) e^{-u0/den} (-16/den)^k/k!."""
                e_ = lohi(q2lo(exp_q(-uhi, den * ONE)), q2hi(exp_q(-ulo, den * ONE)))
                return [scale(e_, cn * (-16) ** k, cd * den ** k * FACT[k]) for k in range(K + 1)]
            bn = ex(1, 8, 80)
            bm = ex(4, 1, 18)
            ah = ex(7, 100, 20)
            add = lambda s, t: [iadd(x, y) for x, y in zip(s, t, strict=True)]
            return an, add(an, bn), am, add(am, bm), ah, add(ah, bh)

        # ======================================================================
        # 3. Taylor coefficients with jets
        # ======================================================================
        # Nilpotent algebras. C: basis 1, e (state and tangent). B: basis 1, e, n_0..n_4, e n_0..e n_4 with e^2 = 0, n_i n_j = 0.
        # n_0..n_3 are the directions of the initial values u, m, n, h, n_4 is the direction of J, and e is the direction of the
        # tangent v. The coefficient of e n_j is the full mixed derivative D^2 S[v, e_j].
        PAIRS_C = [[(0, 0)], [(0, 1), (1, 0)]]
        PAIRS_B = [[(0, 0)], [(0, 1), (1, 0)]] + [[(0, j), (j, 0)] for j in range(2, 7)] \
            + [[(0, j + 5), (1, j), (j, 1), (j + 5, 0)] for j in range(2, 7)]
        ALG_C = (2, PAIRS_C, 1)      # (number of components, product table, nu), where any product of nu+1 nilpotents is 0
        ALG_B = (12, PAIRS_B, 2)
        Z = (0, 0)

        class Ser:
            """Power series in time. Lower-case lists ascend and upper-case lists descend in degree, so that a convolution is
            sum(map(mul, ..)). c, C: centres; m: |centres|; r, R: radii; M: |centres| + radii."""
            __slots__ = ("c", "m", "r", "C", "M", "R")

            def __init__(self, nc):
                self.c, self.m, self.r, self.C, self.M, self.R = [[[] for _ in range(nc)] for _ in range(6)]

            def push(self, v):
                need(len(v) == len(self.c), "Ser.push: wrong number of jet components")
                for i, (c, r) in enumerate(v):
                    a = c if c >= 0 else -c
                    self.c[i].append(c)
                    self.m[i].append(a)
                    self.r[i].append(r)
                    self.C[i].insert(0, c)
                    self.M[i].insert(0, a + r)
                    self.R[i].insert(0, r)

        def conv(a, b, pairs):
            """Newest coefficient of an ordinary series product (same lengths, degrees 0..k)."""
            out = []
            ac, am, ar, bC, bM, bR = a.c, a.m, a.r, b.C, b.M, b.R
            for pr in pairs:
                C = R = 0
                # For squares the pair list of each non-scalar output has reversed halves.
                # (i,j) and (j,i) yield identical sums by reversing the time indices, for both
                # center and radius (|x|s + r|y| + rs). Double the sums before rounding.
                square = a is b and len(pr) > 1
                for i, j in (pr[:len(pr)//2] if square else pr):
                    C += sumprod(ac[i], bC[j])
                    R += sumprod(am[i], bR[j]) + sumprod(ar[i], bM[j])
                out.append(rnd(C+C, R+R) if square else rnd(C, R))
            return out

        CONST = rat(31839, 1000)     # 10 * (3/10) * (10613/1000)

        def taylor(x, J, hn, hq, N, alg):
            """x: jets of [u, m, n, h]; J: jet of J; step h = hn/2^hq. Returns X[k][variable][component] = (k-th Taylor
            coefficient) * h^k for k = 0..N."""
            nc, pairs, nil = alg
            g = rate_coeffs(lo_(x[0][0]), hi_(x[0][0]), N - 1 + nil)
            # Split d = (u-u0)/16 into a scalar time series D with D(0)=0 and jet terms E.
            # For the two jet algebras above, E^2=0 (C) or E^3=0 (B), so exactly
            # f(D+E) = f(D) + f'(D)E + f''(D)E^2/2, with E^2/2 = sum_j E_e E_j e n_j.
            # Here f(D) denotes the rate at u0 + 16 D, so the derivatives use D as variable.
            # Since D has no constant term, time degree k uses scalar powers through k.
            # The derivative or second derivative thus uses rate coefficients through k+nil.
            need((nc, nil) in ((2, 1), (12, 2)), "supported jet dimensions")
            df = [[((i+1)*c, (i+1)*r) for i,(c,r) in enumerate(f[1:])] for f in g]
            ddf = [[((i+1)*c, (i+1)*r) for i,(c,r) in enumerate(f[1:])] for f in df] if nil == 2 else []
            gder = list(g) + df + ddf
            gc = [[c for c, r in f[1:]] for f in gder]
            gm = [[abs(c) for c, r in f[1:]] for f in gder]
            gr = [[r for c, r in f[1:]] for f in gder]
            d, f1, f2, fe = Ser(nc), Ser(6), Ser(6), Ser(6)
            fpairs = [[(f,q)] for f in range(6) for q in range(1,nc)]
            epairs = [[(f,j)] for f in range(6) for j in range(2,7)]
            m, n, h, us, ub, m2, m3, g1, n2, n4, sn, sm, sh = [Ser(nc) for _ in range(13)]
            pw = []
            out = [x]
            for k in range(N):
                uk, mk, nk, hk = out[k]
                m.push(mk); n.push(nk); h.push(hk)
                if k == 0:
                    us.push([(uk[0][0] - 115 * ONE, uk[0][1])] + list(uk[1:]))
                    ub.push([(uk[0][0] + 12 * ONE, uk[0][1])] + list(uk[1:]))
                else:
                    us.push(uk); ub.push(uk)
                dk = [Z if a == Z else (a[0] >> 4, (a[1] >> 4) + 2) for a in uk]
                if k == 0:
                    dk[0] = Z                      # u0 is the initial voltage of the trajectory itself, so this is exact
                d.push(dk)
                if k == 0:
                    terms = [f[0] for f in gder]
                else:
                    # pw[i-1] starts at time degree i. Omit D_0=0. The convolution
                    # uses D_{1..k+1-i} against (D^(i-1))_{k-1..i-1}.
                    pw.append(Ser(1))
                    row = [dk[0]]
                    for i in range(2, k+1):
                        u, v = pw[0], pw[i-2]
                        need(len(v.C[0]) == k + 1 - i, "scalar power length")
                        row.append(rnd(sum(map(mul, u.c[0], v.C[0])),
                                       sum(map(mul, u.m[0], v.R[0])) + sum(map(mul, u.r[0], v.M[0]))))
                    # Insert only after the entire row is computed, retaining degrees below k above.
                    for a, v in zip(pw, row, strict=True):
                        a.push([v])
                    rc = [c for c, r in row]
                    rr = [r for c, r in row]
                    rm = [abs(c) + r for c, r in row]
                    need(all(len(f) >= k for f in gc), "rate derivative prefix")
                    terms = [rnd(sum(map(mul, c, rc)), sum(map(mul, m0, rr)) + sum(map(mul, r, rm)))
                             for c, m0, r in zip(gc, gm, gr, strict=True)]
                f1.push(terms[6:12])
                # Pairs are rate-major, then component-major. Only project onto non-scalar terms.
                first = conv(f1, d, fpairs)
                R6 = [[terms[f]] + first[f*(nc-1):(f+1)*(nc-1)] for f in range(6)]
                if nil == 2:
                    f2.push(terms[12:])
                    # Reuse f''(D) E_e for all five mixed terms.
                    fe.push(conv(f2, d, [[(f,1)] for f in range(6)]))
                    extra = conv(fe, d, epairs)
                    for f in range(6):
                        for j in range(5):
                            R6[f][7+j] = iadd(R6[f][7+j], extra[5*f+j])
                an, snk, am, smk, ah, shk = R6
                sn.push(snk); sm.push(smk); sh.push(shk)
                m2.push(conv(m, m, pairs))
                m3.push(conv(m2, m, pairs))
                g1.push(conv(m3, h, pairs))
                n2.push(conv(n, n, pairs))
                n4.push(conv(n2, n2, pairs))
                a1 = conv(g1, us, pairs)
                a2 = conv(n4, ub, pairs)
                t1 = conv(sm, m, pairs)
                t2 = conv(sn, n, pairs)
                t3 = conv(sh, h, pairs)
                den = (k + 1) << hq
                du = []
                for q in range(nc):                # 10 u' = -1200 m^3 h (u-115) - 360 n^4 (u+12) - 3 u + 10 J + 31.839
                    c = -1200 * a1[q][0] - 360 * a2[q][0] - 3 * uk[q][0]
                    r = 1200 * a1[q][1] + 360 * a2[q][1] + 3 * uk[q][1]
                    if k == 0:
                        c += 10 * J[q][0]
                        r += 10 * J[q][1]
                        if q == 0:
                            c += CONST[0]
                            r += CONST[1]
                    du.append(scale((c, r), hn, 10 * den))
                out.append([du] + [[scale(isub(s, t), hn, den) for s, t in zip(al, tt, strict=True)]
                                   for al, tt in ((am, t1), (an, t2), (ah, t3))])
            return out

        class Step:
            """One microstep. S: coefficients on X0 (degrees 0..p), W: a priori enclosure, T1: h*x' on W, rem: c_{p+1} h^{p+1} on W."""

            def __init__(self, x, J, hn, hq, p, alg):
                nc = alg[0]
                self.S = S = taylor(x, J, hn, hq, p, alg)
                # W = (range of the polynomial over normalized time [0,1]) widened by e > 0 on both sides
                W, ee = [], []
                for v in range(4):
                    wv, ev = [], []
                    for q in range(nc):
                        lo, hi = lo_(S[0][v][q]), hi_(S[0][v][q])
                        for k in range(1, p + 1):
                            c, r = S[k][v][q]
                            if c - r < 0:
                                lo += c - r
                            if c + r > 0:
                                hi += c + r
                        e = ((hi - lo) >> 7) + (ONE >> 24)
                        wv.append(lohi(lo - e, hi + e))
                        ev.append(e)
                    W.append(wv)
                    ee.append(ev)
                T = taylor(W, J, hn, hq, p + 1, alg)
                self.rem = T[p + 1]
                for v in range(4):
                    for q in range(nc):
                        need(mag(self.rem[v][q]) < ee[v][q], "a priori enclosure failed (variable %d, component %d)" % (v, q))
                self.W, self.T1 = W, T[1]

            def end(self):
                """Enclosure at the end of the step."""
                nc = len(self.S[0][0])
                out = []
                for v in range(4):
                    o = []
                    for q in range(nc):
                        c, r = self.rem[v][q]
                        for Sk in self.S:
                            c += Sk[v][q][0]
                            r += Sk[v][q][1]
                        o.append((c, r))
                    out.append(o)
                return out

            def at(self, s):
                """Enclosure at the normalized time s, a ball inside [0,1]: sum S_k s^k + rem s^{p+1}."""
                need(0 <= lo_(s) <= hi_(s) <= ONE, "Step.at: time outside the certified step")
                nc = len(self.S[0][0])
                out = []
                for v in range(4):
                    o = []
                    for q in range(nc):
                        a = self.rem[v][q]
                        for Sk in reversed(self.S):
                            a = iadd(imul(a, s), Sk[v][q])
                        o.append(a)
                    out.append(o)
                return out

        # ======================================================================
        # 4. Arrival at the section and derivatives of the last arc map
        # ======================================================================
        USEC = 20 * ONE

        def hit_time(st):
            """Enclosure of the normalized time at which the last microstep reaches u = 20. On the whole box it checks
            u(0) < 20 < u(1), and u' > 0 on the tube, so the crossing exists and is unique."""
            du = st.T1[0][0]
            need(lo_(du) > 0, "arrival step: cannot show u' > 0")
            need(hi_(st.S[0][0][0]) < USEC, "arrival step: the start is not below u = 20")
            need(lo_(st.end()[0][0]) > USEC, "arrival step: the end is not above u = 20")
            s = HALF
            for _ in range(12):      # optional Newton iteration for a good candidate s; the proof does not rely on it
                a, b = 0, 0
                for Sk in reversed(st.S):
                    b = ((b * s) >> P) + a
                    a = ((a * s) >> P) + Sk[0][0][0]
                if b == 0:           # derivative of the rounded, truncated midpoint polynomial: keep the current interior s
                    break
                s = min(max(s - ((a - USEC) << P) // b, 1), ONE - 1)
            us = st.at((s, 0))[0][0]
            # mean value theorem, for any s in (0,1): s* = s - (u(s) - 20)/u'(xi) with xi in (0,1)
            S = isub((s, 0), imul((us[0] - USEC, us[1]), inv(du)))
            need(lo_(S) > 0 and hi_(S) < ONE, "arrival time not inside (0,1)")
            return S

        def project(st, J, alg):
            """Corrections for the arrival time. Returns the normalized arrival time, the jets of the three gates and
            the derivatives tau of the arrival time. tau is in ms per unit of input, because the field at the crossing is expanded with a unit step."""
            S = hit_time(st)
            x = st.at(S)
            x[0][0] = (USEC, 0)                                    # u = 20 at the crossing, by definition
            t = taylor(x, J, 1, 0, 2, alg)                         # unit step: t[1] = jet of d/dt, t[2] = (1/2) d^2/dt^2
            f = [t[1][v][0] for v in range(4)]
            ftt = [(2 * t[2][v][0][0], 2 * t[2][v][0][1]) for v in range(4)]
            iu = ineg(inv(f[0]))                                   # -1/u'
            nc = alg[0]
            out = [[x[v][0]] + [None] * (nc - 1) for v in range(4)]
            tau = [None] * nc
            first = range(1, 2) if nc == 2 else range(1, 7)
            for d in first:                                        # tau_d = -phi_d^u/f^u,  S_d = phi_d + f tau_d
                tau[d] = imul(x[0][d], iu)
                for v in range(1, 4):
                    out[v][d] = iadd(x[v][d], imul(f[v], tau[d]))
            if nc == 12:
                for j in range(2, 7):                              # w = phi_ej + phi_te tau_j + phi_tj tau_e + phi_tt tau_e tau_j
                    w = [iadd(x[v][j + 5], idot([t[1][v][1], t[1][v][j], imul(ftt[v], tau[1])], [tau[j], tau[1], tau[j]])) for v in range(4)]
                    tj = imul(w[0], iu)
                    for v in range(1, 4):
                        out[v][j + 5] = iadd(w[v], imul(f[v], tj))
            return S, out[1:], tau

        return SimpleNamespace(**locals())


    # ======================================================================

    Z = (0,0)
    K128 = kernel(128)
    K192 = kernel(192)
    ONE8 = K128.ONE


    def start(node, first):
        """(y, v) with four components each. On arc 0, u = 20 and v_u = 0."""
        return ([20 * ONE8] + node[:3], [0] + node[3:]) if first else (node[:4], node[4:])


    def fold_center(A):
        """Residual of the augmented shooting equations at the centre, with P = 192 and every microstep halved. Also the period of the centre."""
        K = K192
        up = K.P - 128
        res = []
        Jj = [(A.Jc, 0), K.Z]
        for i in range(A.M):
            n = A.nodes[i]
            y, v = ([20 * K.ONE] + n[:3], [0] + n[3:]) if i == 0 else (n[:4], n[4:])
            x = [[(y[a], 0), (v[a], 0)] for a in range(4)]
            st = [h for h in A.steps[i] for _ in (0, 1)]
            for s, hn in enumerate(st):
                S = K.Step(x, Jj, hn, A.hq + 1, A.p, K.ALG_C)
                if i == A.M - 1 and s == len(st) - 1:
                    t, g, _ = K.project(S, Jj, K.ALG_C)
                    n = A.nodes[0]
                    res.append([(g[a][c][0] - n[3 * c + a], g[a][c][1]) for c in (0, 1) for a in range(3)])
                    T = ((sum([2 * sum(a) for a in A.steps]) - hn) * K.ONE + t[0] * hn, t[1] * hn)      # scale 2^-(P+hq+1)
                else:
                    x = S.end()
            if i < A.M - 1:
                n = A.nodes[i + 1]
                res.append([(x[a][c][0] - n[4 * c + a], x[a][c][1]) for c in (0, 1) for a in range(4)])
        return res, (T[0] >> (A.hq + 1), (T[1] >> (A.hq + 1)) + 2)


    def fold_box(A):
        """First and mixed second derivatives of every arc map over the box X (P = 128), the crossing checks and the gate range.

        X is centred at the centre of fold_center rounded to 2^-128, and every radius is enlarged by one unit, so X contains the box with the
        certified radii around the 192-bit centre. The direction e of the jets is (v_i, J') with J' in [-r5, r5]: J' = 0 in the fold
        equations, and the nonzero values are needed for the window of fold_window."""
        K = K128
        ru, rg, rvu, rvg, rJ, rp = [r + 1 for r in A.rad]
        one, Z2 = (K.ONE, 0), K.Z
        Jj = [(A.J8, rJ), (0, rp)] + [Z2] * 4 + [one] + [Z2] * 5
        arcs, cnt, gate, usec = [], 0, [K.ONE, 0], 20 * K.ONE
        for i in range(A.M):
            y, v = start(A.nodes8[i], i == 0)
            x = []
            for a in range(4):
                ry = (0 if i == 0 else ru) if a == 0 else rg
                rv = (0 if i == 0 else rvu) if a == 0 else rvg
                x.append([(y[a], ry), (v[a], rv)] + [one if j == a else Z2 for j in range(5)] + [Z2] * 5)
            if i == A.M - 1:
                f = [c[0] for c in K.taylor(x, Jj, 1, 0, 1, K.ALG_B)[1]]         # vector field at node M-1 (unit step)
            for s, hn in enumerate(A.steps[i]):
                last = i == A.M - 1 and s == len(A.steps[i]) - 1
                st = K.Step(x, Jj, hn, A.hq, A.p_box, K.ALG_B)
                for a in (1, 2, 3):
                    gate[0], gate[1] = min(gate[0], K.lo_(st.W[a][0])), max(gate[1], K.hi_(st.W[a][0]))
                ulo, uhi = K.lo_(st.W[0][0]), K.hi_(st.W[0][0])
                dlo, dhi = K.lo_(st.T1[0][0]), K.hi_(st.T1[0][0])
                if cnt == 0:
                    need(dlo > 0, "u is not increasing on the first microstep")
                elif not last:
                    x1 = st.end()
                    need(ulo > usec or uhi < usec or dhi < 0 or (dlo > 0 and K.lo_(x[0][0]) > usec) or (dlo > 0 and K.hi_(x1[0][0]) < usec),
                         "cannot exclude an intermediate upward crossing (microstep %d)" % cnt)
                cnt += 1
                if last:
                    _, g, tau = K.project(st, Jj, K.ALG_B)     # includes the checks u(0) < 20 < u(1), u' > 0
                    A.tau = tau[2:7]                           # d(arrival time)/d(u, m, n, h, J) at node M-1, already in ms
                    # the flow is autonomous, so moving the start along the field by dt shortens the arrival time by dt: tau . f = -1
                    q = K.idot(A.tau[:4], f)
                    need(abs(q[0] + K.ONE) <= q[1] < K.ONE >> 10, "arrival time derivative: tau . f = -1 not reproduced")
                else:
                    x = st.end()
            g = g if i == A.M - 1 else x
            D1 = [[row[2 + j] for j in range(5)] for row in g]           # dS/d(u,m,n,h,J)
            D2 = [[row[7 + j] for j in range(5)] for row in g]           # D^2 S[(v,J'), .]
            if i == 0:
                D1, D2 = [r[1:] for r in D1], [r[1:] for r in D2]        # on arc 0 the initial voltage is fixed
            arcs.append((D1, D2))
        need(gate[0] > 0 and gate[1] < K.ONE, "gate variables not inside (0,1)")
        return arcs, cnt, gate


    def approx_inverse(T, M):
        """Approximate inverse R (P = 128) of the midpoint matrix of DF, by forward substitution and a 7 x 7 closure. T[i]: X_{i+1} = T_i X_i +
        (J column). The unknowns of arc 0 are (m, n, h, J, v_m, v_n, v_h)."""
        P_, O_ = K128.P, K128.ONE

        def fx(A, B):
            cols = list(zip(*B, strict=True))
            need(all(len(r) == len(B) for r in A), "approx_inverse: matrix dimensions")
            return [[sum(map(mul, r, c)) >> P_ for c in cols] for r in A]
        n = [7] + [8] * (M - 1)
        off = [0]
        for q in n:
            off.append(off[-1] + q)
        Tm = [[[e[0] for e in r] for r in t] for t, _ in T]
        qm = [None if q is None else [e[0] for e in q] for _, q in T]
        H = [None, Tm[0]]
        for i in range(1, M):
            G = fx(Tm[i], H[i])
            for a in range(len(G)):
                G[a][3] += qm[i][a]
            H.append(G)
        C = [list(r) for r in H[M]] + [[0] * 6 + [O_]]
        for a, b in enumerate((0, 1, 2, 4, 5, 6)):
            C[a][b] -= O_
        aug = [C[a] + [O_ if a == b else 0 for b in range(7)] for a in range(7)]
        for a in range(7):
            pv = max(range(a, 7), key=lambda t: abs(aug[t][a]))
            aug[a], aug[pv] = aug[pv], aug[a]
            d = aug[a][a]
            need(d != 0, "zero pivot while constructing approximate inverse")
            aug[a] = [(e << P_) // d for e in aug[a]]
            for t in range(7):
                if t != a and aug[t][a]:
                    f = aug[t][a]
                    aug[t] = [e - ((f * g) >> P_) for e, g in zip(aug[t], aug[a], strict=True)]
        Ci = [r[7:] for r in aug]
        N = off[-1]
        R = [[0] * N for _ in range(N)]
        for i in range(M):
            if i == M - 1:
                X0, K = [r[:] for r in Ci], None
            else:
                K = [[-O_ if a == b else 0 for b in range(8)] for a in range(8)]
                Ks = [K]
                for j in range(i + 1, M):
                    K = fx(Tm[j], K)
                    Ks.append(K)
                X0 = fx([r[:6] for r in Ci], [[-e for e in r] for r in Ks[-1]])
            w = len(X0[0])
            for j in range(M):
                Xj = X0 if j == 0 else fx(H[j], X0)
                if K is not None and j > i:
                    Xj = [[e + g for e, g in zip(r, s, strict=True)] for r, s in zip(Xj, Ks[j - i - 1], strict=True)]
                for a in range(n[j]):
                    R[off[j] + a][8 * i:8 * i + w] = Xj[a]
        need(all(len(r) == N for r in R), "approx_inverse: shape of R")
        return R


    def fold_newton(A, res, arcs):
        """Contraction test Y + E r < r for the 8M-1 augmented equations with the residual at 192 bits, and the refined componentwise bound
        (scale 2^-192) of the distance of the zero from the centre.

        E >= |I - R DF| is evaluated over the box X with the radii rad. The test is made for a box with radii r <= rad componentwise, so it
        is contained in X. Any positive r is admissible; its shape comes from a few steps of the power iteration r <- E r."""
        M, K = A.M, K128
        ru, rg, rvu, rvg, rJ, _ = A.rad
        Z2 = K.Z
        T = []
        for i, (D1, D2) in enumerate(arcs):
            nr, nk = 3 if i == M - 1 else 4, 4 if i == 0 else 5
            need(len(D1) == len(D2) == nr and all(len(r) == nk for r in D1 + D2), "fold_newton: arc block dimensions")
            if i == 0:
                T.append(([list(r) + [Z2] * 3 for r in D1] + [list(b) + list(a[:3]) for a, b in zip(D1, D2, strict=True)], None))
            else:
                T.append(([list(r[:4]) + [Z2] * 4 for r in D1] + [list(b[:4]) + list(a[:4]) for a, b in zip(D1, D2, strict=True)],
                          [r[4] for r in D1] + [r[4] for r in D2]))
        A.T = T
        R = approx_inverse(T, M)
        N = 8 * M - 1
        rv = [rg] * 3 + [rJ] + [rvg] * 3 + ([ru] + [rg] * 3 + [rvu] + [rvg] * 3) * (M - 1)
        F = [e for r in res for e in r] + [(A.nodes[0][5] - K192.ONE, 0)]
        need(len(F) == len(rv) == len(R) == N, "fold_newton: dimensions")
        fc, fr = [c for c, r in F], [r for c, r in F]
        colc = []                                              # sparse columns of DF: (first row, centres, radii)
        for j in range(M):
            t, _ = T[j]
            for b in range(len(t[0])):
                parts = [(8 * j, [t[a][b] for a in range(len(t))])]
                if j == 0 and b == 3:
                    parts += [(8 * i, T[i][1]) for i in range(1, M)]
                if j == 0:
                    if b != 3:
                        parts.append((8 * (M - 1) + (b if b < 3 else b - 1), [(-K.ONE, 0)]))
                    if b == 6:
                        parts.append((8 * (M - 1) + 6, [(K.ONE, 0)]))
                else:
                    parts.append((8 * (j - 1) + b, [(-K.ONE, 0)]))
                need(all(o + len(v) <= N for o, v in parts), "fold_newton: row range of DF")
                colc.append([(o, [e[0] for e in v], [e[1] for e in v]) for o, v in parts])
        need(len(colc) == N, "fold_newton: number of columns")
        Y, G = [], []
        sg = 2 * K.P - 64
        for a in range(N):
            row = R[a]
            ab = list(map(abs, row))
            Y.append((abs(sum(map(mul, row, fc))) + sum(map(mul, ab, fr)) >> K.P) + 1)            # scale 2^-192
            g = []
            for b in range(N):
                C = E = 0
                for o, cc, cr in colc[b]:
                    C += sum(map(mul, row[o:o + len(cc)], cc))
                    E += sum(map(mul, ab[o:o + len(cc)], cr))
                if a == b:
                    C -= 1 << (2 * K.P)
                g.append((abs(C) + E >> sg) + 1)               # |I - R DF|_ab at scale 2^-64
            G.append(g)
        up = K192.P - K.P
        top = [r << up for r in rv]
        ge = lambda x: [(sum(map(mul, g, x)) >> 64) + 1 for g in G]
        r = top
        for _ in range(12):
            x = ge(r)
            c = min((t << 64) // y for t, y in zip(top, x, strict=True))
            r = [max(1, y * c >> 64) for y in x]
        need(all(0 < x <= t for x, t in zip(r, top, strict=True)), "fold_newton: radii")
        Er = ge(r)
        worst, th = (0, 1), 0
        for a in range(N):
            need(Y[a] + Er[a] < r[a], "fold contraction test failed (component %d)" % a)
            if (Y[a] + Er[a]) * worst[1] > worst[0] * r[a]:
                worst = (Y[a] + Er[a], r[a])
            th = max(th, (Er[a] << 64) // r[a] + 1)
        # at the zero x = z* - z_c satisfies |x| <= Y + E |x|
        e = [y + x for y, x in zip(Y, Er, strict=True)]
        for _ in range(80):
            f = [min(x, y + z) for x, y, z in zip(e, Y, ge(e), strict=True)]
            done = all(2 * x > y for x, y in zip(f, e, strict=True))
            e = f
            if done:
                break
        A.r = r
        return Y, e, worst, th


    def mm(A, B, P2):
        """Product of two ball matrices at scale 2^-P2."""
        h = 1 << (P2 - 1)
        out = []
        cols = list(zip(*B, strict=True))
        for r in A:
            o = []
            for c in cols:
                C = R = 0
                for (a, s), (b, t) in zip(r, c, strict=True):
                    C += a * b
                    R += abs(a) * t + s * (abs(b) + t)
                o.append(((C + h) >> P2, (R >> P2) + 2) if (C or R) else Z)
            out.append(o)
        return out


    def propagate(As, bs, x0):
        """Enclosure (P = 128) of x_M for x_{i+1} = A_i x_i + b_i with ball matrices A_i, b_i and exact x0. The nominal recurrence is enclosed at
        384 bits; the deviations are summed as K g with signed products K, absolute values last."""
        P_, P2 = K128.P, 384
        magn = K128.mag
        M = len(As)
        need(bs is None or len(bs) == M, "propagate: number of arcs")
        up = P2 - P_
        Am = [[[(e[0] << up, 0) for e in r] for r in A] for A in As]
        Ar = [[[e[1] for e in r] for r in A] for A in As]
        nc = len(x0[0])
        xt = [[[(e << up, 0) for e in r] for r in x0]]
        for i in range(M):
            y = mm(Am[i], xt[i], P2)
            if bs is not None:
                y = [[(a[0] + (b[0] << up), a[1]) for a, b in zip(r, s, strict=True)] for r, s in zip(y, bs[i], strict=True)]
            xt.append(y)
        shr = lambda v: (v >> up) + 1
        e = [[[0] * nc for _ in x0]]
        G, Ks = [], []
        for i in range(M):
            g = []
            for a in range(len(Ar[i])):
                o = []
                for c in range(nc):
                    t = sum([Ar[i][a][b] * (shr(magn(xt[i][b][c])) + e[i][b][c]) for b in range(len(Ar[i][a]))])
                    o.append((t >> P_) + 1 + (bs[i][a][c][1] if bs is not None else 0))
                g.append(o)
            G.append(g)
            Ks = [mm(Am[i], K, P2) for K in Ks]
            nrow = len(Ar[i])
            Ks.append([[((1 << P2) if a == b else 0, 0) for b in range(nrow)] for a in range(nrow)])
            need(all(len(K) == nrow and len(K[0]) == len(g_) for K, g_ in zip(Ks, G, strict=True)), "propagate: dimensions")
            e.append([[(sum([shr(magn(K[a][b])) * g_[b][c] for K, g_ in zip(Ks, G, strict=True) for b in range(len(K[a]))]) >> P_) + 1
                       for c in range(nc)] for a in range(nrow)])
        return [[(x[0] >> up, shr(x[1]) + 1 + ee) for x, ee in zip(r, s, strict=True)] for r, s in zip(xt[M], e[M], strict=True)]


    def solve4(Mx, rhs):
        """Enclosure of the solutions l of Mx l = rhs for every matrix in the ball matrix Mx: |I - C Mx|_inf <= q < 1."""
        K, n = K128, len(Mx)
        O_ = K.ONE
        need(len(rhs) == n and all(len(r) == n for r in Mx), "solve4: dimensions")
        aug = [[e[0] for e in Mx[a]] + [O_ if a == b else 0 for b in range(n)] for a in range(n)]
        for a in range(n):
            pv = max(range(a, n), key=lambda t: abs(aug[t][a]))
            aug[a], aug[pv] = aug[pv], aug[a]
            d = aug[a][a]
            need(d != 0, "zero pivot in solve4")
            aug[a] = [(e << K.P) // d for e in aug[a]]
            for t in range(n):
                if t != a:
                    f = aug[t][a]
                    aug[t] = [e - ((f * g) >> K.P) for e, g in zip(aug[t], aug[a], strict=True)]
        C = [[(e, 0) for e in r[n:]] for r in aug]
        q = 0
        for a in range(n):
            s = 0
            for b in range(n):
                t = K.idot(C[a], [Mx[k][b] for k in range(n)])
                s += K.mag((t[0] - (O_ if a == b else 0), t[1]))
            q = max(q, s)
        need(q < O_, "bordered system: |I - C M| < 1 not verified")
        x = [K.idot(C[a], rhs) for a in range(n)]
        err = (q * max(K.mag(e) for e in x)) // (O_ - q) + 1
        return [(e[0], e[1] + err) for e in x]


    def fold_spectrum(A, arcs):
        """tr A - 1, the bordered left vector l, a = l.D^2 P[x', x']/2 and b = l.dP/dJ, all valid for every periodic orbit in the box X with tangent
        x' = (v_0, J'), (v_0)_h = 1. l solves (A - I)^T l + k e_h = 0, l.v0 = 1."""
        K = K128
        ru, rg, rvu, rvg, rJ, rp = [r + 1 for r in A.rad]
        As, qs, ws = [], [], []
        for i, (D1, D2) in enumerate(arcs):
            k = len(D1[0]) - 1                                 # the last column belongs to J
            As.append([r[:k] for r in D1])
            qs.append([[r[k]] for r in D1])
            y, v = start(A.nodes8[i], i == 0)
            vv = [(v[a], (rvu if a == 0 else rvg)) for a in range(4)]
            if i == 0:
                vv = vv[1:3] + [(K.ONE, 0)]
            ws.append([[K.idot(r, vv + [(0, rp)])] for r in D2])        # D^2 S_i[(v_i,J'), (v_i,J')]
        I3 = [[K.ONE if a == b else 0 for b in range(3)] for a in range(3)]
        Mx = propagate(As, None, I3)
        tr = (Mx[0][0][0] + Mx[1][1][0] + Mx[2][2][0] - K.ONE, Mx[0][0][1] + Mx[1][1][1] + Mx[2][2][1])
        need(K.mag(tr) < K.ONE, "cannot show |tr A - 1| < 1")
        zero = [[0]] * 3
        w = propagate(As, ws, zero)                            # second derivative of P along x'
        q = propagate(As, qs, zero)                            # dP/dJ
        v0 = [(A.nodes8[0][3 + a], rvg) for a in range(2)] + [(K.ONE, 0)]
        B = [[(Mx[b][a][0] - (K.ONE if a == b else 0), Mx[b][a][1]) for b in range(3)] + [(K.ONE if a == 2 else 0, 0)] for a in range(3)]
        B.append(v0 + [K.Z])
        l = solve4(B, [K.Z, K.Z, K.Z, (K.ONE, 0)])
        a2 = K.idot(l[:3], [r[0] for r in w])
        a = K.lohi(K.lo_(a2) >> 1, -((-K.hi_(a2)) >> 1))
        b = K.idot(l[:3], [r[0] for r in q])
        need(K.hi_(a) < 0, "cannot show a < 0")
        need(K.lo_(b) > 0, "cannot show b > 0")
        return tr, l, a, b

    def record(c, keys, what):
        need(type(c) is dict and set(c) == set(keys), "certificate: keys of %s" % what)


    def number(x, lo, hi, what):
        need(is_int(x) and lo <= x <= hi, "certificate: %s" % what)
        return x


    def ints(v, n, lo, hi, what):
        """v must be a list of n integers in [lo, hi] (any positive length if n is None)."""
        need(type(v) is list and len(v) == (max(1, len(v)) if n is None else n), "certificate: length of %s" % what)
        return [number(x, lo, hi, what) for x in v]


    def unblob(s):
        """base85 + zlib -> list of signed integers (zigzag, base-128 digits). Only the canonical encoding is accepted: canonical base85 text, exactly
        one complete zlib stream with nothing after it, and no redundant leading zero digit in an integer."""
        need(type(s) is str, "certificate: text expected")
        raw = base64.b85decode(s)
        need(base64.b85encode(raw).decode("ascii") == s, "certificate: base85 text is not canonical")
        z = zlib.decompressobj()
        b = z.decompress(raw, 1 << 20)
        need(z.eof and z.unused_data == b"" and z.unconsumed_tail == b"", "certificate: not exactly one complete zlib stream")
        out, x, k = [], 0, 0
        for c in b:
            need(c != 0 or k == 0, "certificate: redundant digit in an integer")
            x |= (c & 127) << k
            if c & 128:
                k += 7
            else:
                out.append((x >> 1) ^ -(x & 1))
                x = k = 0
        need(k == 0, "certificate: truncated integer")
        return out

    def decode_fold(c):
        record(c, ("bits", "hq", "M", "p", "p_box", "steps", "rad", "nodes"), "A")
        number(c["bits"], 176, 176, "fold precision")
        M = number(c["M"], 3, 100, "number of fold arcs")
        number(c["hq"], 0, 30, "fold step unit"), number(c["p"], 2, 40, "fold order"), number(c["p_box"], 2, 30, "fold box order")
        need(type(c["steps"]) is list and len(c["steps"]) == M, "certificate: fold steps")
        steps = [ints(a, None, 1, 1 << 30, "fold steps") for a in c["steps"]]
        need(type(c["rad"]) is list and len(c["rad"]) == 6, "certificate: fold radii")
        rd = [ints(q, 2, 0, 1 << 20, "fold radii") for q in c["rad"]]
        need(all(0 < m and s <= K128.P for m, s in rd), "certificate: fold radii")
        up = K192.P - 176
        v = [x << up for x in unblob(c["nodes"])]
        need(len(v) == 8 * M - 1, "certificate: fold dimensions")
        nodes = [v[1:7]] + [v[7 + 8 * i:15 + 8 * i] for i in range(M - 1)]
        need(nodes[0][5] == K192.ONE, "certificate: (v_0)_h = 1")
        dn = K192.P - K128.P
        rnd = lambda x: (x + (1 << (dn - 1))) >> dn
        rad = [(m << K128.P) >> s for m, s in rd]
        need(all(r > 0 for r in rad), "certificate: fold radii")
        return SimpleNamespace(M=M, hq=c["hq"], p=c["p"], p_box=c["p_box"], steps=steps, nodes=nodes, Jc=v[0], J8=rnd(v[0]),
                               nodes8=[[rnd(x) for x in n] for n in nodes], rad=rad)

    def dec(n, digits, up, s):
        """n 2^-s as a decimal string with the given number of fractional digits, rounded outward (up or down)."""
        t = n * 10 ** digits
        k = -((-t) >> s) if up else t >> s
        g, k = "-" if k < 0 else "", abs(k)
        return "%s%d.%0*d" % (g, k // 10 ** digits, digits, k % 10 ** digits)

    def show(a, digits, s):
        """Decimal interval that contains the ball a (outward rounding)."""
        return "[%s, %s]" % (dec(a[0] - a[1], digits, False, s), dec(a[0] + a[1], digits, True, s))

    TRIAL = {'bits': 176, 'hq': 14, 'M': 48, 'p': 34, 'p_box': 12, 'steps': [[467, 454, 427, 401, 388, 384, 344], [325, 309, 295, 283, 271, 275, 262], [251, 239, 233, 223, 215, 208, 202, 197], [192, 188, 184, 182, 179, 178, 179], [178, 178, 179, 181, 180, 182, 183], [185, 187, 188, 193, 197, 202, 208], [211, 215, 218, 221, 225, 229, 232], [237, 241, 246, 244, 243, 243, 243, 243], [242, 244, 244, 244, 244, 244, 245], [245, 245, 246, 246, 246, 247, 247], [247, 248, 248, 249, 249, 249, 250], [250, 251, 252, 252, 253, 253, 253], [254, 254, 254, 255, 255, 256, 256], [256, 256, 256, 256, 256, 257, 257, 257], [257, 258, 258, 258, 259, 259, 260], [260, 261, 261, 262, 262, 263, 263], [264, 265, 265, 266, 267, 267, 268], [269, 270, 270, 271, 272, 273, 273], [274, 275, 275, 276, 277, 277, 277, 277], [277, 277, 277, 277, 276, 276, 274], [273, 272, 270, 269, 267, 265, 263], [262, 260, 259, 258, 256, 255, 253], [251, 250, 249, 249, 250, 251, 251], [252, 254, 257, 260, 265, 271, 278], [288, 298, 312, 327, 345, 365, 390, 419], [449, 481, 516, 551, 598, 647, 703], [764, 832, 907, 986, 1073, 1139, 1199], [1256, 1311, 1362, 1410, 1453, 1487, 1520], [1552, 1584, 1615, 1646, 1677, 1708, 1738], [1768, 1798, 1828, 1854, 1874, 1894, 1913, 1932], [1942, 1951, 1960, 1969, 1979, 1988, 1998], [2008, 2018, 2028, 2038, 2049, 2059, 2070], [2081, 2092, 2103, 2115, 2126, 2138, 2148], [2159, 2169, 2179, 2189, 2200, 2209, 2219], [2229, 2238, 2247, 2256, 2264, 2273, 2280, 2287], [2294, 2300, 2306, 2311, 2316, 2320, 2324], [2327, 2330, 2331, 2333, 2334, 2333, 2331], [2328, 2323, 2315, 2308, 2300, 2292, 2283], [2274, 2264, 2255, 2244, 2233, 2222, 2211], [2199, 2187, 2175, 2162, 2149, 2136, 2122, 2108], [2094, 2079, 2063, 2046, 2028, 2002, 1978], [1946, 1915, 1885, 1855, 1826, 1797, 1769], [1741, 1714, 1687, 1659, 1633, 1606, 1579], [1552, 1525, 1498, 1470, 1443, 1414, 1386], [1358, 1328, 1299, 1269, 1238, 1207, 1176], [1143, 1111, 1077, 1043, 1009, 974, 939, 904], [867, 829, 792, 754, 681, 644, 657], [601, 568, 538, 508, 479, 450, 191]], 'rad': [[504, 26], [323, 32], [263, 17], [336, 24], [330, 38], [309, 26]], 'nodes': 'c-nQEXOBFLTGliBKhJ3#ks}@wFgfBungobO#S)@of|4i%jSx#Bk*F~e2^vg%W2W~$v(ww|^xo^v?CkX3XQ%hxclyju_4xwcU*LXo*XwtIc`dJxu}}#XFumic@KNfm^8}(<1p8?}3!yEbRS^CVCrz_fl2(3o)Mnf^2q5i!KST~K-dRg|GQncaW80!Oa^Zs>z)6?2MiY6GJ>x91<J(BiZu9W`Mal@k^xvk$&Q^c0-a-S&nFflW+^u4X=?2J!;29w(g_d9LQ6^H|m_XyfCyk_rc>w<Z;v1vn$GU~Wx`xwp@1DvXCq_FDXTXx5|67`Ff}<xgmt%(Mu%A5Pb)xf0UmP3)fJJ_&maYS2zp7G1Q}#o@%V$7ean&(k;Wv>O+Ww8K+;`1{-fRTCyhVMJr2;@z>eiIb9oO!tE-RfYs~D?Lp|rl80Ruwr`(;sI#a_}geWT$T97Sw}koTzim+!)B#s*<eHg<oByME3N?{5%;JhT4<)Z$Sw%$1Z%e8!7ku`FRa(D3y_F&4iZSE#F7)i)EOBw#|8w6jEn{M4Gt@-P5mTic*5j0CpGo0~Wnf?+=oG4(flKVaS8q2tBjMEv<Ed@qw?2-VwC(-06p0J7rK>Lo0_hfz8X5q44Nu%VOVa^pS$MCZf3uhO^pnDZRcKFBXeubd{Sb@bf_coam5hkc&1f^wmn+}a8=n*gsomH(m6lN#0~Sc&Q>;*Z&Am!Ge}mNc=j323Ngc&uSU<ECr1S#`lYW&_Aq+#<;Na%AYlaN@gpscd~(JKJHVPb`rSp-%M`z`3W$=K{2m8^2F>*WfPACHsZ00_YQPsh%ODoJ515J&|UGBAf<~oBD#NZx3KJFM<RDs@Uc>$Wt+>1~b{3xNFOK1PIK!a!olBgX;m9)+Q_%Y`YkBB@<@nU$G#-!gMSzD|zC&7~EdlZtm4BVOPn%K<tw%vxBwXCs`CVQnW9JON#4|DCqzvqnw^7zN9(IV@c3jq|NA9WWlmIau2tO0(X#_7&7oD1Eqt6nBY)?lKu>4wt#d-zf%XbJ+}}-lpjUFF&iQRiVzL;g9Nb$v4Az^hD0?d-#7O+SdK)r*R3}Iwr(}G+I4LMrxBTLmJ2;79x#$dBnA)#zs&ALqSbaB;w$QzvF&&ho2a1WbMxEbXC85?b&fL&vHluZBh<)(OzZP@gJ0b(vG?#h8MSLs`m?K{WSc!3L5BwG|DZvRB85pFbkWVdfd?#YNi-3LNMuMKE@<9JfAT_R1ylK*9N{!>Fra)~Hgq%(wCub8tS3RQOAunXy$j$(0%**<X+{r|qz^ywUvCP*VAkZsK7)tye$!TTkq^%!F`?+_Or84tQZ9tWY-rP5T5iKZ0EH~gstx2;9UF5MRACU}%8YrseaZrd@7x051qU|92;!T!i3ClXLo_VgGT9t|(`d;v;qhR6IS~hO*xd_k5{un{2Grk8M}gi!H+MdRpCj%>UG~fi0ljPp75xx~FuiQTDo`kGI)3I-SB!Sd<dY-Mu00U5f=F63rSnmWHyZv9TM20$n}ZP(eBrn~7Po(`s*+(2b=Hdun>_-sokgZSz~c_7A78R!Sz+dh?ZS0l@7NP}zxdzJ$=7gPEN#*>Pj@Chl3_psD7e*1*QLG{o=dZV$P~SLGtRtf5uq-RzZOfJ1MZs(ByZl=<Z7zYEFf&H5_=nU$803z-|pQ(>j0I0vFrHNN_!Bur*N{~9y?tFT3D@DrP>;wHH4$-tQ<e}!n0{~#VpSs1kc<jcUm3WLNSOp-SOECCB-^#=6LMOvEizO5e0l_2nAPqlUg*m<)~Oog5+VJo(CITaxiD#?_EGhhC2aP5ugbDPg-Y+*U3%3%lFL1L5(`ar}z<nn*=Kf-{=Td2j^7IP?{8Yc_#mwu)s-dgw2Nd#;ouD9P=#b+>1D{)HA59O|jL1*GIpe6=SleHo6?7>S$08yWoLjws`-BQ3K3q3&)YeGo}tX-P2=J^+x|xJmz;D{@?*FM(%GlsjMhOn#NJ=NFi`%sTcZv@CD8(!}l7-!9x}INM|_Iz!Nq((qzu|&{=ow^OVWlECDk&u>G?}FqQ-9J@t>s6)zF74e`(~8(|OOtJ%z#E(ENmPVo=DTmvpz#0icBj6EO6c}C<A9d4Gl*oRBi>qA%gpOVnK(*KN~Vi&Hym<#Ox7O*wq0yPu<^GoTVKH~<^9#%iOO8Gv3t!k3$l{+rs(LoS!!2}T6lE*Ri<jng+jm<{P<nk9pIP09HuoAKSgY0O+hpR7e1=5psDmV%Ak>rE!^pwDJtVHk*f)9fPa2Lo-<B*)hOFMtK&%(=Rk8Y^`!DW7&$z8H&dnYWb9HQN15VI5Tb(F#j2>Mjx+;TR+^wqj4O<anM)xnHG_elff(d^uw(Zxq?s|DMYE3Avd9C5<J{m!IgmNmw*-8y>amv_A_CI_P`c-o2<0Hrl%EztnPn8f5hwY%vE6)wd`+>Y#d7=g7x!it4ww%n}zrfC+dp{7%IU)X<1w*<H;LzQdYiBrVf7no$na%0|m$v$YL_;gr)|EPgfCW&=a-pVOgzQslP-F+h_l)_%&DfNT|;gcWr43K_h6wweOKt~aah*u|w_^4g<B!k=xCTXl{5beK}36Y-eJL=r$N9CKenf=j@WV>_M<G)ZbrO=91+KWx%@;SsfP-B8v|CW2=0^U;BH&Gd$+r_EuH9bTUS_G)spy8Y;9)Ozg#xh9^`a{yhYwn4-V}Bh5Et!vBj*xNU6;X0<BCm=OjRu|6kd}FXBdR}SQ5ch>)ILfo&a1*nV%T4Tx{V%Z`fZ83zx03hfWW0`qC1mz{WJvH>c7Oi41fu;gKrq^cpY8IMP8(L0h%jC$)}J1AerfCN80#1+W*<2&25nNU{V`2Lh#>R`(y*o5sX2mUc!!sG*=pa2vgvE2M4H~V_>ZQ70!-Wdxn!lQ4NQlKc8^B0p$VtvRjq%xs`pY5b?VZc0C`}HGv7v@e8r+nqTsg0_zksRi2#oce#T<hm1G<2bF{rRq6S9Ev2q&c8G~`&OzZ_d!~Q1-)SyUT#}HY`SvI{K_JUn6~aQ6B6tM&Pme&5N9pxVD}r|cwh@vF)op*j^eab}L`@pi%BpA<`6^Ex`AyVQlBP@kUg?;E_E9Ab!bsT!LKg>=#X-?trHB8E6+0_3d>e+AhG6;I<0(5|2#+h9qICh30=@=1Y;QCJi7H|}t&Cm^v%t>c+J7PD)M8d?C~DUGG_)a{y}lN56espFdpPl9Sk`_V9hIJD7w!{wD<ZtP?Ih~oXH*>Mf;x|(BsXlo(spN*^i?BMveQ2TI4?}aEiiQ=L&=D?v#dHt*RjpD_Woir6`ink^CIz#(6y;_iQK|js)|YW?-PT;)LT3bwr`A;6{;;)vgGa~#VGx=%2a|O8~2Y&Bm{1J^Hp~47bIDpLqfX%iFDa{YUuP$dpf#R1eYz^l?C-w0_!iL@GK>US*3F@b3Vt-1-DY`dNbf8n}^E*+J#C|IA)4By%_Tb|AZ@Zh-Ul0B@_FFELjhOj1KJ{|Mhw@>tyWW*;Szdo?Bt9Kew5^K`;S%CnV+5?LtANdHNNk;CdxDSn8Gz;??8|EgD-lkeMUT|GKh%<JX_{LiXus`G|PmbSkc>Z5*QiSdiX=5L<>aFCZuGF7~r0A*~y*@f0%wNY=H2OD)>lJwfUY{@Y!EHLWVZ40!$}%88Sxg5x$7tE%6fG^#Pzt>YE%uZM@QU`UYogi1-Z{H8*M4<UH5%mve)eyv~}mhhg@;|R3}ZQ!`0ULC{uaB^Ie4wxkIPp6iFQR_oju$dfqyJ*c<XXWuXwuAKUb54BiviO(l*=a@Q&Wl8yEB!a=<Qsi0AG$%BRjriKr4}EfkEnSb`@^))AY<=6HL?XJi@!w)lYpwu)xY>QRzNa`1!;PqvH<Q*!+WPhp4lqB({h{Mm!sBuQ!~b30|@<Q=PaH+<S3w<3XPl|;`R=0K5ZfO{EfwGiM4n}Cb2z3OaDfas7+I{^E;x1o@v&p>EnP^3l2&h3j;8?S{pa+)CEISRz$zait&wEV}^0@J0cU&2A$#zvUruE<Bf_G2)BUk@FIUW!_5?`l9ezTyIT7Sb9=Sv3rt?E_b=cq3~2KxWJ=i=1DHH}bTOvSt&stHeg<rLRYl$4>w(+!BUbCYm;`VeDKrt5znH`gR^3m`H8l*>N+64_YC<4wN61_r9Q<@ZhBI)*U1KZUErA*e+QQ2&qJJ^XmIXEhh`wB%mgo!;L;)#<RA&T~$OPo$T^k#t68kcKp+n6X3$AY5%;taj&opKtqH*zAt-vg0hKK1N30)6p)gk|#;GK_4SoQ2A1x=JA1WXgt=;NSI!QWa8Hqd>MT2ZI%o%4$=A!OAssL#hR0uP`jQFYdK3Cw5CA4HVK!8xm1Jm1qQ`~}WRMscM*<r9;du}9B%SLL<+*>g3n5B_%KjcLQ4JRi<#iGOufNSOj<!A$>k4ZJ(V`}84n7I{PwpZE2)8=-3kc`Fv6W;aFiQayxN>ma5_tvNuT(`^bX77Oq)hXg(a+dW8Ql)JG`P5V8B?E7W#AF`=R7xeCKOWzSiS0lv}%X^v<t~398v>3+J>nHcRYecy@`bn0(?{S^N_!EDAtM+X?2d5JRC1)8l4y9FURI2<3UGrt2B{MtD)Cw-P8TH~IJAKPj8Mw{-`Y`ec1m;?G*?3}f+jvh^K6X1&()H*^cr9^{7qYAFa*;!O-a~2ZIkb(S6cYjfvWx<6q79_LSh=1*%A;4(n-JeXnIZtoR4@h;KVW>OMhK1+1TfI^K=ySV{n38NZB|-!`;*nxos9HPPpoKd57M}P&C&(8Joi_xh4^?dF;Hsz^~RtbSxw}BJkETV9NR0pBBa`@Z|5b6DQ6&sJ;HslJ(=lY940-odW7Xjz{ARgFNXN%_42@h6}(js7T0lw&cp%|ZK`&JJK^r}M{w8~VWXKrHqD_y^_g3sYY#qIEIB+SfSBA6^qJiD5IW4Me0vdk@R1zdPdDjd3Dl;qIirH_JLTa>c}u2o6+DDe_mBOzrx|-?;fa?5=cckReeP=wW-p8Sh1bY30;P@^=kYGX*mE$iuPJsX*W%xP+hnN}U|YO{fk<(~`YZ5*bb89&b;0g~VGMgutXmAbNJlgcS(_ClAc)b<g7d>Vy;3elGHOx~H~T_#55I$^u3s>wAI-Fn)ee5?fa$6m0#)QRbvxevqAJ=r0HUQfXQo9(F-~!b$98*ZL<_Ti4XLINSTx(jb?FddQO2*}RE!5VIl?HIGym1#2NM&waa-2$zk5BadC&IJrrh29A9A{#N!H`^po_&Z=bcf|9~()H7qo}|D*jrAWHqX#Ho$1>Q8h<PX33>cEVAaolr&Tw+{gP~&KS2Ow(&i&<IY6l_VEEZ>{YOuZEc-Y1YL|K!r*k+12?$m=WY#cUYP4<x;kat9vAIbeH(aK<RH9ZK$^40h!snu<55MGn&fdFPa@x?E2HF>+w=@6%O#(utL2T?ow!&$Xs6z()&6@NFP7`_MSjDghdfFrtwE5o#t72UpUP@Iaye>D-?r(oZR_-!@8(YQmww~$eG`wze2q`V=`LUA&=>IL`-*jlSVeOHQsMTp?X}|}fd6!wxNU?q?}nA0{ksRSFa=G?uoYa~Pm7i0cF@Z*EK2u$KhL3^S+aLRYcONxY4B)-9ApX!E-X~;1xR2}xe2nci^wMduT4Osd2wZG`e9~&!(#3YhehG^LVjDysKcx`?8kjT=+Qq#v!F@0n&cE!A)nK$-_fcI)YpX5`{T@EAUMy_9rb2gdO3TOPX!&SqJ7FrzpctzDI4n?-?=C-y)YIV&=iY>`~2{=EEAb5o@{8|Q;wUUr(5ra?fqTs#p+fMN!_dv#g`P+309^t!`WOUyR)Vb$G`M^bEl)j@=IB=I+{nw-G|OVtm3c;E*XF?6uYF=c#JVm=|Y!sqqOaI=l28={S6cUWvid-icMRBqgKdUAfIG_Z{c44r(lY|gL}oGt6DNjoAH9*ED3&$;e)RZW-O^WoYky}^&oy4k1Sh>;pWwK;XexvBp!2?o&&ogvRa?C^Vc`${<tpa{~4_yYm-p;t)5-R137-xwSh+48EWR_p>^ph9RfFuS*bE;ln*Syz+t}cj`LslI%+|v1)7d^B@%JX#B0LU6O#y0WBfY0?yxqf0-#RcN(n8c=WL`ssZYpC;X_T<fRz%N%dCk&t^H}ZiSsNF9~Geg1=0j0+pcZ{CCqx7&ZkuzPLzhqE$B-<5J!e&$UC}t_0_R~*HXjO>Sfk=|1VLeBJ0OGq_#-}eCF40`+`wp6I6T2Uw)IdCq!re33q{pZita(O2wL-hk~N{;GIoMf^IYwXWXBU<0HsNe99~9x9dOr@Pjw3(9V!pks5~{LiKu+*}16tXAFS67=3A2nkM92kZ-{hdbSWH7e;IGH)Zxd_+8z7UVrAAuj<le9W!Mj`3?0??OHYBWiZW@?J0qTzJ9bg_s=eqRPdF#%z!sj9CJ8PJQ-iEF;z-qICf%+;x83old8Ix1~yWhJ{4MgP8!rVpDO$OZIk#7gYL0hAqU~@G}jsrwKj<mz9171Nx63OzKAc_d-`csujSIcEv=sh(taPMZuZccEQf5%ahb%efpU56ob1Fq{@XXTsfL;%6OZhW>})V7v?Ru(p_L>66ru`bmSmM`<v{BsOs`)!-QLxyZTuI~q5w1`*tH<$NC#Tf&Z(yhk;-MvFU5-A*Jpyrn2F>03YQLcth`RT@JB<xFzU!@%e&+=Y8ieo%%43xC6FIA41{mDTq+HlNnZJ=MgG}xHDh*E9Kt7Xn;+tM5#8U5Q#Od*(tAir1VZOV<O=ow1cF*NDC!+2LZ*$iM^EXQT;RPCK1bW{h$SoO6KiYA4Foc%-V=u*W2lk!Vtg?1$<*z-e6d&HZUvY-Z?T-%$5PMu@4az{@i^iwD%IlAnV{RU$1Qc!Y5w}z2~wh5a(CT;ERLG)>B`;ohav8e`R6PcO^{bmWT_^Urm?9(`|_LLmp|>kJz-}SS|`*u@@OZt)g`yqq-QLplEQsZ!E#unxws)zt^M0L(YuTl(=h1e4FyOEc6>{cTqFpk#Aj#M;b1XTl+v(@{9f!W)F4eVLCHBijLE`>H#XTAk@lazm<B>@b1$cw>{qwGlf8qMR@NjfApKr6s?#<av|Q*>@Zv_av<oyjoXCXQ-xz)>ymLj<`Z$8^+gfJg#($dGG4HR=ABIh+eZwN@%7?Ouu@}-L?Qa?l5~BUCLa-(4;jb9&Q&VX(WwoDjO_Nct6u=MR%@o75D?@Ls=(*k@tU_@jP{`))WB_4%86>btsjQYn&VL-oNvRBqhnY$FA3x+4jK;h2xdMArSGlo46nKQ}3%cYt{7$8!#HN}chir{VX_d~M+>poaH~uj;<SJ<v^B@o6p#xnoS+hyEie2Nxccpdqru=jeu4(L+Cd}DfvbVWF+<nFWG-ozCxg?T%BDfO<!Q8P!jbpA@ROa`dK^dL;Yy#pi2K!l7M%=9o-u}6nSpbl+$JwJ@<<I%-IJxwK%H9cxGDtXn13+3jp?$`*Q`@Tk^W%Aves^v$#OcWW6K#EV{iut)>!cj|qRn!z>D{OW%Eo>ZEg`cR!N;<`f^_l9EEX0^h$edB?B6cwBRlC(zZ=u&n1M3}bCUeiQEdkK3F%nv&=r|?cViVo^X}d!X7-@J-d50`WW0^u=CkuWMK7uA#CwV~oSGYrYwpKI_4nNL<IbMKpUW@oo@0B>%2os`yaAX@h82YABYScWHGXQetwki8&puBr54d~Bon67LX;FH>2>PH~5_T<NC4LBe-&`^Yu~JyFJai$RHMexy!(k&{Se<XRG%E?04@4`ltER;xZ%DWMGkCX^{PLhphDd<&oeobsqCD}&HNbyCZ?={nyq}X}Ynhh`0Mpzwoc_3ybfl+f%;5Q+WD|qv>D}GFaXa0el7!Rgd^{_P)9?3c+a`}|nM{%BlgIcvgNp7I*!XRc28dGqifGx!CO2IlhgfC5av}I2&XDT?<jz2H@9!O?$6;Isja}FA5-h*}dY^p%g;HH10uIijr)Lz^1s^<?UY71{9Nz)M@md|kxFan{=&it-8=ZD5Pf0fT;a1S!7<8U>s&7`VP7b05kABjSQt_W@Do%LRoA7InhI>1-I#HOYN5(oT{*SLJ(sy;pD#M2sS4-ngZ_|7?@v7tN{9u-QjPzy{Z~lZ<Ywiu4!4G^+^Ieb-z@nNmO&ng}+KKk#;*XmGn%Ea4z|;~THZ!_D)`9%VWACVX&jw6;H`SuVm)=j<1Ll`^Yc1qI9HwaHk|e}Z{7@tK_+8x{x37D4x2%~HSe%)llc%D7t!(8#kQt+W<=OnH?e&YiBZCkl$!R;INcvYrPPNMQ!R)>|A?r*}J$6+<hH5;5asW6YG~$u9H^W3t9%W9Cg(WV3(Pl&b6+vD^Tq`1h_ll@w=un31j@>yF^onjkzS@EguyZn9><NoRTk1`v$VZ-*flt5_1!b*cIxj*a^CR8~*ok2zCDG3m5Pz{fYA7pT3(&v<8H+^>K_9h|us&R2zc&hZ!Fc0G%k?3s>5;1<Got|GNNd>lqL<E^a*oywE1qF<z;UU>p*AeuPJYgjhz~qS<^?wk1fMU*Y;)V0@3FOo@mom~=n*ru<#N)~L0{Z;i+1!3m;myAR@0Hk;jMt;v_~Ybyi+Ped(7*(OqCPR$v-8hIPfK?gj=iZ51>z2Mivq<>lHA~VU=OO%NqF_Jrb8Ea5Y<LrC!?-!CxTIsp{b-f=nzdrksKS-Vt!;4D2cVJ)N`PCEtXQ;NX)NL0!f#@g{v~JKMhE9d#h-=hp)qU6OphD@7V)-!adrXTKnUwk+q1hNf;oNx;6$o&Px1@l6nJ{=I#JVNYB2AFnM*`89wOi`3$D$?vcKd;w9;u#}iwX2(YMplJdtKnG(ye)|hRl~@H)S>xNA7*lX$;5fxIPUvmD0B?X;Btgl}mhF(ct|ZDG8oW#rCs~bJ-H%zT;PHTOY%`v!<E_sBX4lAFLv`KrJr0E*)9QL4k$dV8BRn@8Qj^CAL%$Gwe54r@^~`doCuCxNlAihw_t`|VU&>l-lkziFD#;x^Z@9Opx8L~;9bZ(v?;mw~Q>47;dq%JDM0~05zAJsfGTZPg0?-&8c#amG?geb?;X?Xg)1cZfy*U96p)w@fWUfb=`EX8S@94@^7NI#>XMivAmL_5G@1M8F=yJonV<HGToU6~6zcchT`!jCkl{_tI=dbxXfoQ=lBfZs+rL^P4*4|5v_!C{~LP>@2zLsA2X#O%|O|8~z>?K-}V~r4^W#*AoRg7x$mmLGxv{S)jrUu;x^Bg^KriNYX$$}L8RD-OpK#uj$%ZB}R{@}TJ!yuEfCH`;Hu;8Q`G|J7-!dPEc+ay|#WIFJEdj$k#v8ZlEy)k6zAlS7E-3i4zr;!vM0K&N;9F1jKJVDxJ`M~DZdlx~G^h(g*!l@ZJ-(yU`@t}m_Sb{aeytDD~f$qCTVzH!&1?g3$DM+J4Y-<FoDQ9ImUm=(Jtbm5_m5aWo!2Xt<gh$}3TWkAeNiy?<GlUHv)|@6SJ>8yBG-7Lu0d0Q<y_qwTOs?R_pdj7?ECWk%OtGf>%5OM3mz@(@qP*JVWn+5Jy=If=rfdZE0V@2LtI){duGa<AlW_1d;TI$bot(M^#552pOn1*ok^ZW_8gdC)l+WNI6xlzNvGaT$kx7~51gY_f>FR<ta@@_S`R19X<ZNh8$CX{xjY(%3`1qC}N~HB~`jshl+Kl?}EL}5k7Aw#8#3v~4gZ7Izh^$Ua=&O3=r1H3J2dQ?+5e<^?3qM3-1-J$Q>hDe6LHSEXyACInD8118n~Wzy=))q+q@`xaXAF$l$%G#lBaIOP%!D+-rW2XNlp#7D+I+?JmX2wA-5de36(=ojcJ$|`YQH)l)plD9xoQzYc;DEbu!gnI5cIx+o5}!c_1<pIlOI&@!w_yJu@^9r+!P^YyHBx(<T=9I7Xx3ZTqNq|?jHBtAH0gUrO$Jh*sHSU{84XT19@!Sa||@_U^S6c@oFS&yr(AlM+^<fP9<JD-V*GN4h1|$qR<T)GuZz$K9!aTf)@?}%7;<yS@-Z0@2qDPz8FAYcxgnyJ^kk=ZCcneP;9lw$bU7TT7YeDW}Xn*Y)U-!DVx0(DLt{h?=b}8KN;jc&Y|-B=FsX*LZ!;u3UW3c+jRL4KGz8G$w_5+$Z}KD<0wcjYIUo8X9MsdUgZ7k@j}ppG<)N$g|@PiEks2BG%Jt|&c0TL&gQ2YzMU|?BXMxtDj;(I{2CV~*@%Oyd%kiQ()^N)#^FM0%I!ag`V_`3grQvEXtd@&nJR#J#Dj4^P64+5Q@vCZAmuC=b2!Y6S+iP)iAYh)0AN{^e+jMD1+2r(#ZTCa2IMn}CzFZ4F{|S%k6^Hb!y+nOK}?9CqS=yY!|Auy@ogWx%2A0c&|PJ2HLCO%N7g_ie#f7*oys>|l9tP49psk=J@{cNer*`}=83qyqwIdmXi`h*S<48Ts0ayT=mF-J(`@C;09I*e5-ra+T=ivvufa+R4EjAH?`tS7fWclI(c}(BoiYk-{sozb<^ck)k_tXTax0XDJP4D$9k>+8f*9X2fSXG4G{v&twO;<vAn|Y#yCdJ4{RH!H0B9R8*HMB>>P^X1TT~l}($1lYF>yWMs7REMOfr)m6*=IMp=LhyAarLc`)9@P-8fD<J4hlMSwKc*)f8JPHCnR$HCtiUHf2W3&mfgEJi~!scX4(IT)w>jYT=z;mGg8bs{<8+WKG^s_Srus>6Cxq7hH`qp*r94sh%*-Qe`1u^#>QqV+kPHx4Yu{#?60rBllW=?D7IBAxV8u6wvS^Tce}a6SC=}YnH58*kO-MZ~wGuKk)3pnQ;_C>C3x#JY)OXM*s^*j69?J%X9fttxn#<Xt)VDIm^o!=j3LM4+8%RGNYxNRND(KL>yAbN7Pg)2Tet=)}ON`@LS{TV_q`>OAfOKBNEBT0qkMS|4su_*9Vi^YcqlNXFzsK1y1r?UnHFW1kBA*e7D<{Lbt#w@Eq6Vqx@m4Y*PdD-nkIYGoKk?t2Pb4d@V?B6|fu4?*VjR(x(1s9BA3qqEPqjQ-A0~f~IWs)cuz8q@6N8`YVIWJ)ll%ARwAfY|E{%{CCo^^@7v`_urx6v<|(3bNL^Ns2KN_1$aETCx{n$W%d@{?INMBRk@vueIt!O<i*KAVpe=k+(_;vW<!SiXeVQ_BDVjNN%}?Rvk`TdF}e}uk}11JHvku%{eKqS)4K^XBfPNI=+{SH^D6KVrj;tX4QN?9cV0U*nX^o!tAI}P3p&YEr%7=DG@pwC>Rg6sPH>wb4Cm(Q0}ifD+%)ljNp)3^1Z@0UM%F*&7KDYi20o~T0#4%xH6xW_x;9H)MJqT_^1vKIQtBw!z3MNYSv@c7S4d5V#{247lu^Yi5!7_T41D$f0HH&=h5'}

    # Additional local bounds on the fold dynamics. All operations are rational.
    from fractions import Fraction as Q
    from math import isqrt

    def pos(ball,bits=128):
        c,r=ball
        need(c>r>=0,'expected positive interval')
        return Q(c-r,1<<bits),Q(c+r,1<<bits)

    def report_interval(label,l,h,dec1,dec2):
        need(Q(dec1)<l<=h<Q(dec2),label)
        print(label, 'in', '('+dec1+', '+dec2+')')

    def pi_bounds():
        # Machin identity with alternating bounds for each arctangent.
        def angle(n):
            lo=sum(Q((-1)**j,(2*j+1)*n**(2*j+1)) for j in range(30))
            return lo,lo+Q(1,61*n**61)
        a,b=angle(5)
        c,d=angle(239)
        return 16*a-4*d,16*b-4*c

    def main():
        A=decode_fold(TRIAL)
        # Shrink the trial box for the local zero. Use orders 24 and 35 to tighten both enclosures.
        A.rad=[1<<36]*5+[1]
        A.p_box=24
        A.p=35
        arcs,n,gate=fold_box(A)
        res,T0=fold_center(A)
        _,e,_,_=fold_newton(A,res,arcs)
        tr,_,a,b=fold_spectrum(A,arcs)
        print('Arcs',A.M,'equations',len(e),'full steps',n)
        print('Trace minus one',show(tr,22,128))
        print('Quadratic coefficient',show(a,22,128))
        print('Current transversality',show(b,22,128))
        K=K128
        last=e[8*A.M-9:8*A.M-5]+[e[3]]
        shift=sum(K.mag(t)*s for t,s in zip(A.tau,last,strict=True))
        T=(T0[0],T0[1]+(shift>>128)+1)
        print('Period in ms',show(T,38,192))
        # Earlier arcs have fixed times. At the fold J_h vanishes, so only the
        # change in arrival time due to the propagated tangent contributes.
        v=[(c,(1<<36)+1) for c in A.nodes8[-1][4:]]
        th=K.idot(A.tau[:4],v)
        print('Period derivative along h',show(th,20,128))
        al,ah=pos(K.ineg(a))
        bl,bh=pos(b)
        ql,qh=pos(K.ineg(th))
        tl,tu=pos(T,192)
        pl,pu=pi_bounds()
        scale=10**30
        l=Q(isqrt(al*bl*scale**2//1),scale)
        h=Q(isqrt(ah*bh*scale**2//1)+1,scale)
        need(0<l*l<=al*bl<=ah*bh<h*h,'square roots')
        report_interval('Recovery time',tl/(2*h),tu/(2*l),'2.43761022578','2.43761022580')
        report_interval('Fold count',pl/(2*h),pu/(2*l),'0.38491509041','0.38491509042')
        report_interval('Fold time',tl*pl/(2*h),tu*pu/(2*l),'7.65797837765','7.65797837766')
        report_interval('Symmetric count',3*pl/(4*h),3*pu/(4*l),'0.57737263562','0.57737263563')
        report_interval('Symmetric time',3*tl*pl/(4*h),3*tu*pu/(4*l),'11.48696756648','11.48696756649')
        report_interval('Log excess time',ql/(2*ah),qh/(2*al),'0.56120113665833','0.56120113665834')
        lo,hi=pos((A.Jc,e[3]),192)
        need(6<lo<=hi<Q(13,2),'fold location')
        print(json.dumps({'interval':[str(lo),str(hi)]}))

    main()


def verify_saddles():
    """Enclose four saddles and test the two proposed return regions at J=7.8575827403."""
    from operator import mul
    from types import SimpleNamespace
    from fractions import Fraction as Q
    from itertools import combinations, permutations
    import json

    # Local copy of the kernel from AkiRA-COM-FP's #176, commit
    # 54ac40e7de20057b06de5b132125d40605571084, changing the voltage section to 4.5.
    class Fail(Exception):
        pass


    def need(cond, msg):
        """A check. 'assert' is not used because python -O removes it."""
        if not cond:
            raise Fail(msg)


    def kernel(P):
        """Ball arithmetic, rate functions and Taylor steps with jets at P binary digits (sections 1 to 4)."""
        ONE = 1 << P
        HALF = 1 << (P - 1)
        Q = P + 32                                             # internal digits of the elementary functions
        ONEQ = 1 << Q

        # ======================================================================
        # 1. Balls (c, r) = [c-r, c+r] * 2^-P
        # ======================================================================
        def rnd(C, R):
            """Centre C and radius R at scale 2^-2P -> scale 2^-P. The centre moves by at most 1/2 and R/2^P < (R>>P)+1, so +2
            is enough."""
            if C == 0 and R == 0:
                return (0, 0)
            return ((C + HALF) >> P, (R >> P) + 2)

        def scale(a, n, d):
            """a * (n/d) for d > 0. Flooring the centre loses < 1 unit and flooring the radius loses < 1 unit."""
            need(d > 0, "scale: denominator must be positive")
            c, r = a
            if c == 0 and r == 0:
                return (0, 0)
            return ((c * n) // d, (r * abs(n)) // d + 2)

        def imul(a, b):
            return rnd(a[0] * b[0], abs(a[0]) * b[1] + a[1] * (abs(b[0]) + b[1]))

        def iadd(a, b):
            return (a[0] + b[0], a[1] + b[1])

        def isub(a, b):
            return (a[0] - b[0], a[1] + b[1])

        def ineg(a):
            return (-a[0], a[1])

        def lohi(lo, hi):
            """[lo, hi] -> (c, r). The centre is floored, hence hi-c >= c-lo."""
            need(lo <= hi, "empty interval")
            c = (lo + hi) >> 1
            return (c, hi - c)

        def lo_(a):
            return a[0] - a[1]

        def hi_(a):
            return a[0] + a[1]

        def mag(a):
            return abs(a[0]) + a[1]

        def inv(a):
            """1/a, after checking that a does not contain 0."""
            lo, hi = lo_(a), hi_(a)
            if hi < 0:
                x = inv((-a[0], a[1]))
                return (-x[0], x[1])
            need(lo > 0, "division by an interval containing 0")
            num = 1 << (2 * P)
            return lohi(num // hi, -((-num) // lo))

        def rat(n, d=1):
            """Enclosure of the rational n/d, d > 0."""
            need(d > 0, "rat: denominator must be positive")
            t = n << P
            return (t // d, 0 if t % d == 0 else 1)

        def idot(xs, ys):
            """Dot product of two ball vectors of equal length: exact sums at double scale, one rounding at the end."""
            C = R = 0
            for (a, s), (b, t) in zip(xs, ys, strict=True):
                C += a * b
                R += abs(a) * t + s * (abs(b) + t)
            return rnd(C, R)

        # ======================================================================
        # 2. Elementary functions of rational arguments
        # ======================================================================
        def exp_q(n, d):
            """Enclosure (c, r) of exp(n/d), d > 0, at scale 2^-Q: reduce to |y| = |n/d|/2^s <= 1/8, sum the Taylor series, square
            s times."""
            need(d > 0, "exp_q: denominator must be positive")
            s = 0
            while abs(n) * 8 > (d << s):
                s += 1
            yc = (n << Q) // (d << s)
            ym = abs(yc) + 1                       # upper bound of |y|; yc is off by less than 1
            c, r, tc, tr, j = ONEQ, 0, ONEQ, 0, 0
            while True:
                j += 1
                den = j << Q
                tc, tr = (tc * yc) // den, (abs(tc) + tr * ym) // den + 2
                c += tc
                r += tr
                if abs(tc) + tr < 8:
                    break
            # tail: sum_{i>j} |y|^i/i! <= |t_j| (q + q^2 + ...) with q = |y|/(j+1) <= 1/8, hence at most |t_j|
            r += abs(tc) + tr
            for _ in range(s):
                c, r = (c * c) >> Q, (r * (2 * abs(c) + r) >> Q) + 2
            return c, r

        RECIP = [0] + [ONEQ // i for i in range(1, 400)]   # RECIP[i] <= 2^Q/i < RECIP[i]+1
        FACT = [1]
        for _i in range(1, 80):
            FACT.append(FACT[-1] * _i)

        def E_coeffs(n, d, K):
            """For z = n/d, d > 0, |z| <= 12: enclosures at scale 2^-Q of E^{(k)}(z)/k! = (1/k!) sum_{j>=0} t_j/(j+k+1), t_j = z^j/j!,
            for k = 0..K.

            The terms t_0, ..., t_{nt-1} are kept: nt = len(tc) is the NUMBER of retained terms, so the last retained index is
            nt-1 and the first omitted index is nt. The loop stops at the first omitted term t_nt, where nt >= 24, so that all
            later ratios are at most 12/(nt+1) < 1/2 and |sum_{j>=nt} t_j/(j+k+1)| <= 2 |t_nt|."""
            need(d > 0, "E_coeffs: denominator must be positive")
            need(abs(n) <= 12 * d, "E_coeffs: argument out of range")
            zc = (n << Q) // d
            zm = abs(zc) + 1
            tc, tr = [ONEQ], [0]
            j = 0
            while True:
                j += 1
                den = j << Q
                c, r = (tc[-1] * zc) // den, (abs(tc[-1]) + tr[-1] * zm) // den + 2
                if j >= 24 and abs(c) + r < 8:
                    tail = 2 * (abs(c) + r)         # here j = nt is the first omitted index
                    break
                tc.append(c)
                tr.append(r)
            sabs = sum(map(abs, tc)) + sum(tr)
            nt = len(tc)
            need(0 <= K < len(FACT) and K + 1 + nt <= len(RECIP), "E_coeffs: coefficient tables too short")
            out = []
            for k in range(K + 1):
                w = RECIP[k + 1:k + 1 + nt]         # exactly nt entries, by the check above
                C = sum(map(mul, tc, w))
                R = sum(map(mul, tr, w)) + sabs     # |t_j| * 1 + r_j * (RECIP + 1)
                f = FACT[k]
                out.append(((C >> Q) // f, ((R >> Q) + tail + 2) // f + 2))
            return out

        def recip_series(D):
            """Formal power series 1/D; inv checks that the constant term does not contain 0."""
            q = [inv(D[0])]
            m = ineg(q[0])
            for k in range(1, len(D)):
                q.append(imul(m, idot(D[1:k + 1], q[k - 1::-1])))      # sum_{i=1..k} D_i q_{k-i}, k terms
            return q

        def q2lo(a):
            return (a[0] - a[1]) >> (Q - P)

        def q2hi(a):
            return -((-(a[0] + a[1])) >> (Q - P))

        PIECE = ONE >> 1             # functions involving a division are evaluated on voltage pieces of at most 1/2 mV

        def rate_coeffs(ulo, uhi, K):
            """Enclosures, valid for every u0 in [ulo, uhi], of the coefficients g_0..g_K in f(u0 + 16 d) = sum_k g_k d^k for
            f = alpha_n, alpha_n+beta_n, alpha_m, alpha_m+beta_m, alpha_h, alpha_h+beta_h. There is no case distinction near the
            removable singularities: psi is always evaluated as 1/E."""
            need(ulo <= uhi, "rate_coeffs: empty voltage interval")
            n = 1 + (uhi - ulo) // PIECE
            pts = [ulo + ((uhi - ulo) * i) // n for i in range(n + 1)]
            T10 = 10 * ONE
            En = [E_coeffs(T10 - U, T10, K) for U in pts]             # z = (10-u)/10
            Em = [E_coeffs(25 * ONE - U, T10, K) for U in pts]        # z = (25-u)/10
            Xh = [exp_q(30 * ONE - U, T10) for U in pts]              # e^{(30-u)/10}
            an = am = bh = None
            for i in range(n):
                # z decreases with u and E^{(k)} increases with z (positive integrand), so the end points give the bounds
                pn = recip_series([lohi(q2lo(En[i + 1][k]), q2hi(En[i][k])) for k in range(K + 1)])
                pm = recip_series([lohi(q2lo(Em[i + 1][k]), q2hi(Em[i][k])) for k in range(K + 1)])
                e = lohi(q2lo(Xh[i + 1]), q2hi(Xh[i]))
                D = [scale(e, (-8) ** k, 5 ** k * FACT[k]) for k in range(K + 1)]
                D[0] = (D[0][0] + ONE, D[0][1])
                ph = recip_series(D)
                if an is None:
                    an, am, bh = pn, pm, ph
                else:
                    an, am, bh = [[lohi(min(lo_(x), lo_(y)), max(hi_(x), hi_(y))) for x, y in zip(s, t, strict=True)]
                                  for s, t in ((an, pn), (am, pm), (bh, ph))]
            an = [scale(x, (-8) ** k, 10 * 5 ** k) for k, x in enumerate(an)]
            am = [scale(x, (-8) ** k, 5 ** k) for k, x in enumerate(am)]

            def ex(cn, cd, den):
                """(cn/cd) exp(-u/den): the coefficients are (cn/cd) e^{-u0/den} (-16/den)^k/k!."""
                e_ = lohi(q2lo(exp_q(-uhi, den * ONE)), q2hi(exp_q(-ulo, den * ONE)))
                return [scale(e_, cn * (-16) ** k, cd * den ** k * FACT[k]) for k in range(K + 1)]
            bn = ex(1, 8, 80)
            bm = ex(4, 1, 18)
            ah = ex(7, 100, 20)
            add = lambda s, t: [iadd(x, y) for x, y in zip(s, t, strict=True)]
            return an, add(an, bn), am, add(am, bm), ah, add(ah, bh)

        # ======================================================================
        # 3. Taylor coefficients with jets
        # ======================================================================
        # Nilpotent algebras. C: basis 1, e (state and tangent). B: basis 1, e, n_0..n_4, e n_0..e n_4 with e^2 = 0, n_i n_j = 0.
        # n_0..n_3 are the directions of the initial values u, m, n, h, n_4 is the direction of J, and e is the direction of the
        # tangent v. The coefficient of e n_j is the full mixed derivative D^2 S[v, e_j].
        PAIRS_C = [[(0, 0)], [(0, 1), (1, 0)]]
        PAIRS_B = [[(0, 0)], [(0, 1), (1, 0)]] + [[(0, j), (j, 0)] for j in range(2, 7)] \
            + [[(0, j + 5), (1, j), (j, 1), (j + 5, 0)] for j in range(2, 7)]
        ALG_C = (2, PAIRS_C, 1)      # (number of components, product table, nu), where any product of nu+1 nilpotents is 0
        ALG_B = (12, PAIRS_B, 2)
        Z = (0, 0)

        class Ser:
            """Power series in time. Lower-case lists ascend and upper-case lists descend in degree, so that a convolution is
            sum(map(mul, ..)). c, C: centres; m: |centres|; r, R: radii; M: |centres| + radii."""
            __slots__ = ("c", "m", "r", "C", "M", "R")

            def __init__(self, nc):
                self.c, self.m, self.r, self.C, self.M, self.R = [[[] for _ in range(nc)] for _ in range(6)]

            def push(self, v):
                need(len(v) == len(self.c), "Ser.push: wrong number of jet components")
                for i, (c, r) in enumerate(v):
                    a = c if c >= 0 else -c
                    self.c[i].append(c)
                    self.m[i].append(a)
                    self.r[i].append(r)
                    self.C[i].insert(0, c)
                    self.M[i].insert(0, a + r)
                    self.R[i].insert(0, r)

        def conv(a, b, pairs):
            """Coefficient of the newest degree k of the product a*b.

            Both series contain degrees 0..k. A square has equal contributions
            from (i, j) and (j, i) by reversing time indices: the unrounded
            ball product radius |a|*r_b + r_a*(|b|+r_b) is symmetric too."""
            if a is b:
                out = []
                for j in range(len(pairs)):
                    c = sum(map(mul, a.c[0], a.C[j]))
                    r = sum(map(mul, a.m[0], a.R[j])) + sum(map(mul, a.r[0], a.M[j]))
                    out.append(rnd(2*c, 2*r) if j else rnd(c, r))
                return out
            out = []
            for pr in pairs:
                C = R = 0
                for i, j in pr:
                    C += sum(map(mul, a.c[i], b.C[j]))
                    R += sum(map(mul, a.m[i], b.R[j])) + sum(map(mul, a.r[i], b.M[j]))
                out.append(rnd(C, R))
            return out

        CONST = rat(31839, 1000)     # 10 * (3/10) * (10613/1000)

        def taylor(x, J, hn, hq, N, alg):
            """x: jets of [u, m, n, h]; J: jet of J; step h = hn/2^hq. Returns X[k][variable][component] = (k-th Taylor
            coefficient) * h^k for k = 0..N."""
            nc, pairs, nil = alg
            g = rate_coeffs(lo_(x[0][0]), hi_(x[0][0]), N - 1 + nil)
            # Write d=(u-u0)/16 = D+H with scalar D(0)=0 and H the jet's
            # first-order part. Since H^2=0, f(d) = f(D) + f'(D)H. Here f
            # denotes the series in d, so f'[i] = (i+1) f[i+1]. The same six
            # derivative series serve for every direction.
            need(nil == 1 and nc in (1, 5), "first-order saddle jet")
            series = [f[1:] for f in g]
            if nc > 1:
                series += [[(j*c, j*r) for j, (c, r) in enumerate(f[2:], 2)] for f in g]
            # These lists omit the constants and hold at least degrees 1..N-1.
            need(all(len(f) >= N - 1 for f in series), "rate coefficients")
            coeffs = [([c for c, r in f], [abs(c) for c, r in f], [r for c, r in f]) for f in series]
            m, n, h, us, ub, m2, m3, g1, n2, n4, sn, sm, sh = [Ser(nc) for _ in range(13)]
            # Store D in increasing time degree from degree 1, and each D^i
            # in decreasing degree down to i (all lower coefficients vanish).
            dc, dm, dr = [], [], []
            powers = []
            H = Ser(nc-1)
            derivatives = [Ser(1) for _ in g]
            out = [x]
            for k in range(N):
                uk, mk, nk, hk = out[k]
                m.push(mk); n.push(nk); h.push(hk)
                if k == 0:
                    us.push([(uk[0][0] - 115 * ONE, uk[0][1])] + list(uk[1:]))
                    ub.push([(uk[0][0] + 12 * ONE, uk[0][1])] + list(uk[1:]))
                else:
                    us.push(uk); ub.push(uk)
                dk = [Z if a == Z else (a[0] >> 4, (a[1] >> 4) + 2) for a in uk]
                if k == 0:
                    # D(0)=0 exactly: the expansion is about the trajectory's own u0.
                    vals = [f[0] for f in g] + [f[1] for f in g]
                else:
                    # The row contains [t^k]D^i for i=1..k. For i>=2 pair
                    # D_1..D_{k-i+1} with degrees k-1..i-1 of D^{i-1}.
                    # map stops at the shorter list. Update powers only after
                    # the whole row has been calculated.
                    c, r = dk[0]
                    rc, rr, rm = [c], [r], [abs(c)+r]
                    for i, (C, R, M) in enumerate(powers, 2):
                        need(len(C) == k-i+1, "scalar power indices")
                        c, r = rnd(sum(map(mul, dc, C)), sum(map(mul, dm, R)) + sum(map(mul, dr, M)))
                        rc.append(c)
                        rr.append(r)
                        rm.append(abs(c)+r)
                    need(len(rc) == k, "scalar power count")
                    dc.append(rc[0])
                    dm.append(abs(rc[0]))
                    dr.append(rr[0])
                    powers.append(([], [], []))
                    for (C, R, M), c, r, mag0 in zip(powers, rc, rr, rm, strict=True):
                        C.insert(0, c)
                        R.insert(0, r)
                        M.insert(0, mag0)
                    # Multiply the row by the first k nonconstant coefficients
                    # of each f and f'. Each sum gets one outward rounding.
                    vals = [rnd(sum(map(mul, a, rc)), sum(map(mul, b, rr)) + sum(map(mul, e, rm)))
                            for a, b, e in coeffs]
                R6 = [[v] for v in vals[:6]]
                if nc > 1:
                    H.push(dk[1:])
                    for row, A, v in zip(R6, derivatives, vals[6:], strict=True):
                        A.push([v])
                        for j in range(nc-1):
                            row.append(rnd(sum(map(mul, A.c[0], H.C[j])),
                                           sum(map(mul, A.m[0], H.R[j])) + sum(map(mul, A.r[0], H.M[j]))))
                an, snk, am, smk, ah, shk = R6
                sn.push(snk); sm.push(smk); sh.push(shk)
                m2.push(conv(m, m, pairs))
                m3.push(conv(m2, m, pairs))
                g1.push(conv(m3, h, pairs))
                n2.push(conv(n, n, pairs))
                n4.push(conv(n2, n2, pairs))
                a1 = conv(g1, us, pairs)
                a2 = conv(n4, ub, pairs)
                t1 = conv(sm, m, pairs)
                t2 = conv(sn, n, pairs)
                t3 = conv(sh, h, pairs)
                den = (k + 1) << hq
                du = []
                for q in range(nc):                # 10 u' = -1200 m^3 h (u-115) - 360 n^4 (u+12) - 3 u + 10 J + 31.839
                    c = -1200 * a1[q][0] - 360 * a2[q][0] - 3 * uk[q][0]
                    r = 1200 * a1[q][1] + 360 * a2[q][1] + 3 * uk[q][1]
                    if k == 0:
                        c += 10 * J[q][0]
                        r += 10 * J[q][1]
                        if q == 0:
                            c += CONST[0]
                            r += CONST[1]
                    du.append(scale((c, r), hn, 10 * den))
                out.append([du] + [[scale(isub(s, t), hn, den) for s, t in zip(al, tt, strict=True)]
                                   for al, tt in ((am, t1), (an, t2), (ah, t3))])
            return out

        class Step:
            """One microstep. S: coefficients on X0 (degrees 0..p), W: a priori enclosure, T1: h*x' on W, rem: c_{p+1} h^{p+1} on W."""

            def __init__(self, x, J, hn, hq, p, alg):
                nc = alg[0]
                self.S = S = taylor(x, J, hn, hq, p, alg)
                # W = (range of the polynomial over normalized time [0,1]) widened by e > 0 on both sides
                W, ee = [], []
                for v in range(4):
                    wv, ev = [], []
                    for q in range(nc):
                        lo, hi = lo_(S[0][v][q]), hi_(S[0][v][q])
                        for k in range(1, p + 1):
                            c, r = S[k][v][q]
                            if c - r < 0:
                                lo += c - r
                            if c + r > 0:
                                hi += c + r
                        e = ((hi - lo) >> 7) + (ONE >> 24)
                        wv.append(lohi(lo - e, hi + e))
                        ev.append(e)
                    W.append(wv)
                    ee.append(ev)
                T = taylor(W, J, hn, hq, p + 1, alg)
                self.rem = T[p + 1]
                for v in range(4):
                    for q in range(nc):
                        need(mag(self.rem[v][q]) < ee[v][q], "a priori enclosure failed (variable %d, component %d)" % (v, q))
                self.W, self.T1 = W, T[1]

            def end(self):
                """Enclosure at the end of the step."""
                nc = len(self.S[0][0])
                out = []
                for v in range(4):
                    o = []
                    for q in range(nc):
                        c, r = self.rem[v][q]
                        for Sk in self.S:
                            c += Sk[v][q][0]
                            r += Sk[v][q][1]
                        o.append((c, r))
                    out.append(o)
                return out

            def at(self, s):
                """Enclosure at the normalized time s, a ball inside [0,1]: sum S_k s^k + rem s^{p+1}."""
                need(0 <= lo_(s) <= hi_(s) <= ONE, "Step.at: time outside the certified step")
                nc = len(self.S[0][0])
                out = []
                for v in range(4):
                    o = []
                    for q in range(nc):
                        a = self.rem[v][q]
                        for Sk in reversed(self.S):
                            a = iadd(imul(a, s), Sk[v][q])
                        o.append(a)
                    out.append(o)
                return out

        # ======================================================================
        # 4. Arrival at the section and derivatives of the last arc map
        # ======================================================================
        USEC = 9 * ONE // 2

        def hit_time(st):
            """Enclosure of the normalized time at which the last microstep reaches u = 4.5. On the whole box it checks
            u(0) < 4.5 < u(1), and u' > 0 on the tube, so the crossing exists and is unique."""
            du = st.T1[0][0]
            need(lo_(du) > 0, "arrival step: cannot show u' > 0")
            need(hi_(st.S[0][0][0]) < USEC, "arrival step: the start is not below u = 4.5")
            need(lo_(st.end()[0][0]) > USEC, "arrival step: the end is not above u = 4.5")
            s = HALF
            for _ in range(12):      # optional Newton iteration for a good candidate s; the proof does not rely on it
                a, b = 0, 0
                for Sk in reversed(st.S):
                    b = ((b * s) >> P) + a
                    a = ((a * s) >> P) + Sk[0][0][0]
                if b == 0:           # derivative of the rounded, truncated midpoint polynomial: keep the current interior s
                    break
                s = min(max(s - ((a - USEC) << P) // b, 1), ONE - 1)
            us = st.at((s, 0))[0][0]
            # mean value theorem, for any s in (0,1): s* = s - (u(s) - 4.5)/u'(xi) with xi in (0,1)
            S = isub((s, 0), imul((us[0] - USEC, us[1]), inv(du)))
            need(lo_(S) > 0 and hi_(S) < ONE, "arrival time not inside (0,1)")
            return S

        return SimpleNamespace(**locals())

    P = 164
    K = kernel(P)
    S = K.ONE
    Z = K.Z
    U = (S, 0)
    r = range(4)
    J = K.rat(78575827403, 10**10)
    ALG = (5, [[(0, 0)]] + [[(0, d), (d, 0)] for d in range(1, 5)], 1)
    SCAL = (1, [[(0, 0)]], 1)
    I = [[U if i == j else Z for j in r] for i in r]
    rat = lambda x: K.rat(Q(x).numerator, Q(x).denominator)
    center = lambda x: (x[0], 0)
    add, sub, bmul, neg, dot = K.iadd, K.isub, K.imul, K.ineg, K.idot


    def mv(A, b):
        return [dot(row, b) for row in A]


    def mm(A, B):
        return [[dot(row, col) for col in zip(*B)] for row in A]


    def vs(v, w):
        return [add(x, y) for x, y in zip(v, w, strict=True)]


    def solve(A, b):
        a = [row + [y] for row, y in zip(A, b, strict=True)]
        for k in r:
            c = K.inv(a[k][k])
            a[k] = [bmul(x, c) for x in a[k]]
            for j in r:
                if j != k:
                    a[j] = [sub(y, bmul(a[j][k], x)) for x, y in zip(a[k], a[j])]
        return [row[4] for row in a]


    def compose(arr):
        if len(arr) == 1:
            return arr[0]
        a, b = compose(arr[: len(arr) // 2])
        c, d = compose(arr[len(arr) // 2 :])
        return mm(c, a), vs(mv(c, b), d)


    def project(st):
        s = K.hit_time(st)
        w = st.at(s)
        w[0][0] = (K.USEC, 0)
        f = [v[0] for v in K.taylor([[row[0]] for row in w], [J], 1, 0, 1, SCAL)[1]]
        need(K.lo_(f[0]) > 0, "rising")
        tau = [bmul(neg(K.inv(f[0])), d) for d in w[0][1:]]
        return [
            [row[0]]
            + ([Z] * len(tau) if i == 0 else [add(d, bmul(f[i], t)) for d, t in zip(row[1:], tau)])
            for i, row in enumerate(w)
        ], s


    def elementary(ds):
        # second exterior powers propagate over individual arcs, before multiplying
        W = list(combinations(r, 2))
        wedges = [
            (
                [
                    [sub(bmul(A[i][k], A[j][l]), bmul(A[i][l], A[j][k])) for k, l in W]
                    for i, j in W
                ],
                [Z] * 6,
            )
            for A, _ in ds
        ]
        A, _ = compose(ds)
        W2, _ = compose(wedges)
        t = dot([U] * 4, [A[i][i] for i in r])
        c = dot([U] * 6, [W2[i][i] for i in range(6)])

        return t, c


    def bind(ds, R):
        for row in ds[0][0]:
            row[0] = Z
        # Solve the center system e_{j+1} - D_j e_j = f_j.
        # The block G_i in the last column of its inverse is prefix_i * (I-M)^-1.
        n = len(ds)
        A0 = [[[x[0] for x in row] for row in A] for A, b in ds]
        M = [[x[0] for x in row] for row in I]

        def pointmat(A, B):
            return [[sum(x * y for x, y in zip(row, col)) >> P for col in zip(*B)] for row in A]

        Id = M
        for Aj in A0:
            M = pointmat(Aj, M)
        d = [[(Id[i][j] - M[i][j], 0) for j in r] for i in r]
        g = [list(x) for x in zip(*[[a[0] for a in solve(d, z)] for z in I])]
        eta = [[K.mag(b[i]) * S + R * sum(x[1] for x in A[i]) for i in r] for A, b in ds]
        # The same 4-component backward substitution for every row. Unroll
        # the dot products to avoid constructing generators in the O(n^2) loop.
        rows = [(j, *A0[j], eta[j]) for j in range(n - 1, -1, -1)]
        unit, slack = S*S, R*4*S
        norms = []
        for i in range(n):
            for k in r:
                a, b, c, d = g[k]
                worst = 0
                for j, u, v, w, y, e in rows:
                    worst += abs(a)*e[0] + abs(b)*e[1] + abs(c)*e[2] + abs(d)*e[3]
                    z0 = a*u[0] + b*v[0] + c*w[0] + d*y[0]
                    z1 = a*u[1] + b*v[1] + c*w[1] + d*y[1]
                    z2 = a*u[2] + b*v[2] + c*w[2] + d*y[2]
                    z3 = a*u[3] + b*v[3] + c*w[3] + d*y[3]
                    if i == j:
                        z = [z0, z1, z2, z3]
                        z[k] += unit
                        z0, z1, z2, z3 = z
                    if j:
                        a, b, c, d = z0 >> P, z1 >> P, z2 >> P, z3 >> P
                        worst += slack
                    else:
                        worst += R * sum(abs(x - t*S) for x, t in zip((z0, z1, z2, z3), g[k], strict=True))
                norms.append(worst)
            g = pointmat(A0[i], g)
        print(
            "Upper bound on contraction and normalized displacement (rounded up to ppm):",
            -((-max(norms) * 10**6) // (S * S * R)),
        )
        need(max(norms) < S * S * R, "implicit solve")


    # Seeds are numerical guesses for the three gate coordinates. They have no proof authority.
    # They were refined from Chase Hendrick's hp_points.json using point Newton iterations.
    SEEDS = {
        "A": [
            1989591912045000286315611072705086717085887627547,
            8815397821038254604159293247403714667878231892591,
            10225198645950837119271170776611043586544547619213,
        ],
        "B": [
            1988210000021717119919942025599701635974557113015,
            8805430349592147257237086990208123541363464405405,
            10146546017020792562752288460012635853883633200573,
        ],
        "C": [
            1987546458363880898536970145900245720419609558153,
            8800643055555313632047842682889563381455734909323,
            10108786188314727883742659941076832408295757746824,
        ],
        "AB": [
            1988081692543505433199781647062493462500089986782,
            8804490026209146990431606072875579323222937338544,
            10138994827659387836344943003106130382870107570216,
        ],
    }
    # Number of steps, power-of-two time denominator,
    # negative log10 box size, period bounds (1e-9 ms), weak and strong multiplier brackets
    SPECS = {
        "A": (254, 4, 12, 15850307654, "0.2838", "0.2839", 33, 34),
        "B": (285, 4, 13, 17802115355, "-0.1902", "-0.1901", -511, -509),
        "C": (725, 5, 18, 22655239853, "0.00046", "0.00048", 28141000, 28142000),
        "AB": (553, 4, 15, 34523101724, "-0.0449", "-0.0448", -57340, -57339),
    }


    def orders(name, i):
        # Each pair is a trial order for derivatives and for the scalar center.
        # Use higher orders around the fast downstrokes. Both Step calls
        # still enclose the remainder on the full tube and require strict
        # inclusion on every step.
        if name == "A":
            return (16, 23) if 125 <= i < 172 else (11, 19)
        if name == "B":
            return (20, 30) if 150 <= i < 200 else (13, 23)
        if name == "C":
            if 430 <= i < 504:
                return 17, 30
            return (13, 25) if 258 <= i < 430 else (10, 21)
        need(name == "AB", "unknown saddle")
        return (19, 32) if 134 <= i < 177 or 418 <= i < 472 else (13, 26)

    def certify(name):
        steps, hq, rad, period, wl, wh, ul, uh = SPECS[name]
        x = ori = [(K.USEC, 0)] + [(a, 0) for a in SEEDS[name]]
        print("Checking", name, "with", steps, "steps", flush=True)
        ds = []
        R = S // 10**rad
        intermediate = None
        ups = 0
        downs = 0
        for i in range(steps):
            n, m = orders(name, i)
            st0 = K.Step([[v] for v in x], [J], 1, hq, m, SCAL)
            st = K.Step(
                [[(v[0], R if (i != 0 or j) else 0)] + I[j] for j, v in enumerate(x)],
                [J] + [Z] * 4,
                1,
                hq,
                n,
                ALG,
            )
            need(K.hi_(st.W[0][0]) < 36 * S, "voltage upper")
            for j in range(1, 4):
                need(K.lo_(st.W[j][0]) > 0 and K.hi_(st.W[j][0]) < S, "gates")
            if i + 1 < steps:
                a = st.W[0][0]
                if K.lo_(a) <= K.USEC <= K.hi_(a):
                    sign = 1 if K.lo_(st.T1[0][0]) > 0 else -1 if K.hi_(st.T1[0][0]) < 0 else 0
                    need(sign != 0, "indefinite derivative")
                    y = st.end()[0][0]
                    z = st.S[0][0][0]
                    if i == 0:
                        need(sign == 1 and K.lo_(y) > K.USEC, "start")
                    else:
                        need(
                            (K.lo_(z) > K.USEC or K.hi_(z) < K.USEC)
                            and (K.lo_(y) > K.USEC or K.hi_(y) < K.USEC),
                            "ambiguous",
                        )
                        if K.lo_(z) > K.USEC and K.hi_(y) < K.USEC:
                            downs += 1
                        if K.hi_(z) < K.USEC and K.lo_(y) > K.USEC:
                            ups += 1
                            # Save the same center that generated this step. The chart
                            # check below still integrates its full scalar box.
                            need(name == "AB" and i == 261, "intermediate crossing step")
                            intermediate = x
                            print("intermediate", i, steps)
                            need(2 * (i + 1) < steps - 1 or 2 * i > steps, "half period")
                w = st.end()
                v = st0.end()
                x = [center(a[0]) for a in v]
            else:
                v, s0 = project(st0)
                w, s = project(st)
                x = ori
                need(ups == int(name == "AB") and downs == ups + 1, "cross count")
                need(period * S * 2**hq < ((steps - 1) * S + K.lo_(s)) * 10**9, "period lower")
                need(
                    (period + 1) * S * 2**hq > ((steps - 1) * S + K.hi_(s)) * 10**9, "period upper"
                )
            ds.append(([row[1:] for row in w], [sub(v[j][0], x[j]) for j in r]))

        # Clamp the input voltage to the section in the first step, exactly as in bind.
        bind(ds, R)
        t, c = elementary(ds)
        # det P = exp(int div f) in (0,1/10000). See README.md.
        det = K.lohi(0, -(-S // 10000))

        def sign(z):
            z = rat(z)
            y = sub(bmul(z, add(bmul(z, sub(z, t)), c)), det)
            return 1 if K.lo_(y) > 0 else -1 if K.hi_(y) < 0 else 0

        need(sign("0.0001") == 1, "small root")
        need(sign(wl) * sign(wh) == -1, "weak root")
        need(sign(ul) * sign(uh) == -1, "unstable root")
        print(
            "PASS",
            name,
            "period in (",
            period,
            ",",
            period + 1,
            ") units of 1e-9 ms, multipliers in (0,0.0001), (",
            wl,
            ",",
            wh,
            "), (",
            ul,
            ",",
            uh,
            ")",
            flush=True,
        )


        return intermediate

    intermediate = {name: certify(name) for name in ("A", "B", "C", "AB")}

    # Chart from Chase Hendrick, hh-dynamics at 7c19e93d2c24bfd289e62b82dcbe0047a17dfe5e,
    # work/chaos/data/horseshoe_Jgo.json. Original full file SHA-256:
    # c7404054f7f83f96ceba2dfe281196ae2d3ed8c03859b1a245f48c998c4ffbda
    # Only the chart data A, E and hsets are used. Parse source decimals exactly.
    d = json.loads("""{
      "A": [
        0.08508337679997968,
        0.37698374722391487,
        0.43727280151327774
      ],
      "E": [
        [
          -0.03471111563696471,
          0.017288667914616557,
          0.9972341638577219
        ],
        [
          -0.19172658145319724,
          0.12514163129176065,
          0.06653703415285836
        ],
        [
          -0.9808343674726676,
          0.9919882429138841,
          -0.03311865820246419
        ]
      ],
      "hsets": [
        {
          "name": "N_A",
          "c2_range": [
            -0.0048,
            0.0008
          ],
          "r3": 1e-06,
          "z_coeffs_in_s": [
            5.835445253503095e-06,
            -1.645657236275609e-05,
            1.1784435295728329e-05,
            -3.0212264358436116e-07,
            8.133111471922402e-08,
            -4.327616250486811e-10,
            -1.4293962429941098e-08,
            -5.377319542431261e-08,
            4.269050323074407e-08
          ],
          "w_coeffs_in_s": [
            2.5e-06
          ],
          "s": "(c2 - -0.002)/0.0028"
        },
        {
          "name": "N_B",
          "c2_range": [
            -0.0048,
            0.0008
          ],
          "r3": 1e-06,
          "z_coeffs_in_s": [
            2.341853944412306e-05,
            -4.337233511389157e-06,
            1.2736080237999294e-05,
            -5.070230774168565e-08,
            -7.473377941296209e-08,
            3.1221604187533014e-10,
            1.4296017451670677e-08,
            5.3773201025085406e-08,
            -4.269048964468951e-08
          ],
          "w_coeffs_in_s": [
            1.0325612255568681e-07,
            -9.139630431196906e-08,
            5.601463354360232e-08,
            -3.580016461401824e-08,
            2.324104496720695e-08,
            -1.084526549273834e-10,
            -4.2884362077108405e-09,
            -1.6131986306516422e-08,
            1.280710817589424e-08
          ],
          "s": "(c2 - -0.002)/0.0028"
        }
      ]
    }""", parse_float=Q)
    need([h["name"] for h in d["hsets"]] == ["N_A", "N_B"], "missing chart")
    need(all(h["c2_range"] == [Q("-0.0048"), Q("0.0008")] and
             h["s"] == "(c2 - -0.002)/0.0028" and h["r3"] == Q("1e-6")
             for h in d["hsets"]), "chart coordinates")


    def det(A):
        return sum(
            (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])
            * A[0][p[0]]
            * A[1][p[1]]
            * A[2][p[2]]
            for p in permutations(range(3))
        )


    def chart(X, expect):
        E = d["E"]
        v = [K.isub(x, rat(y)) for x, y in zip(X, d["A"], strict=True)]
        c = []
        for j in range(3):
            row = []
            for k in range(3):
                matrix = [r[:] for r in E]
                for i in range(3):
                    matrix[i][j] = int(i == k)
                row.append(rat(det(matrix) / det(E)))
            c.append(K.idot(row, v))
        s = K.scale(K.iadd(c[1], rat("0.002")), 10000, 28)

        def poly(p):
            y = K.Z
            for coef in reversed(p):
                y = K.iadd(K.imul(y, s), rat(coef))
            return y

        for h in d["hsets"]:
            z = poly(h["z_coeffs_in_s"])
            w = poly(h["w_coeffs_in_s"])
            need(K.lo_(w) > 0, "width")
            t = [K.imul(K.isub(c[0], z), K.inv(w)), s, K.imul(c[2], K.inv(rat(h["r3"])))]
            if h["name"] == expect:
                need(all(K.mag(q) < S for q in t), "entry")
                print(
                    "inside",
                    h["name"],
                    "coordinates in units of 1e-5:",
                    [(K.lo_(q) * 100000 // S, -(-K.hi_(q) * 100000 // S)) for q in t],
                    flush=True,
                )
            else:
                need(any(K.lo_(q) > S or K.hi_(q) < -S for q in t), "exclude")


    for name, expect in [("A", "N_A"), ("B", "N_B"), ("C", None), ("AB", "N_A")]:
        print("Orbit", name, flush=True)
        _, hq, rad, *_ = SPECS[name]
        R = S // 10**rad
        chart([(v, R) for v in SEEDS[name]], expect)
        if name == "AB":
            x = intermediate[name]
            need(x is not None, "missing intermediate crossing")
            s = K.Step([[(v[0], R)] for v in x], [J], 1, hq, 32, SCAL)
            y, q = project(s)
            chart([v[0] for v in y[1:]], "N_B")
    print("PASS: A in N_A only, B in N_B only, C outside both, and AB visits N_A then N_B.")


if __name__ == '__main__':
    if len(sys.argv) == 1:
        # Keep the interval for the problem's primary question as the last line.
        verify_saddles()
        verify_local_fold()
    elif sys.argv[1:] == ['--frequency']:
        sys.exit(frequency_main())
    elif sys.argv[1:] == ['--points']:
        sys.exit(frequency_points())
    else:
        raise SystemExit('Usage: python3 -I run.py [--frequency | --points]')
