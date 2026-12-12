"""Validated symbolic dynamics in the 1952 space-clamped Hodgkin–Huxley model.

See README.md for the mixed-boundary argument, interpretation and credits.
The arithmetic and Taylor kernel below adapts AkiRA-COM-FP #176 to u = 4.5.
All witness coordinates and all rounding checks are local to this file.
The last line reports the original fold quantity. The separate local
fold check is taken from bigdog69-lab #269, based on #176.
"""

import json
from fractions import Fraction as Q
from math import comb
from operator import mul
from types import SimpleNamespace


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
    Q = P + 32  # internal digits of the elementary functions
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
        ym = abs(yc) + 1  # upper bound of |y|; yc is off by less than 1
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

    RECIP = [0] + [ONEQ // i for i in range(1, 400)]  # RECIP[i] <= 2^Q/i < RECIP[i]+1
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
                tail = 2 * (abs(c) + r)  # here j = nt is the first omitted index
                break
            tc.append(c)
            tr.append(r)
        sabs = sum(map(abs, tc)) + sum(tr)
        nt = len(tc)
        need(0 <= K < len(FACT) and K + 1 + nt <= len(RECIP), "E_coeffs: coefficient tables too short")
        out = []
        for k in range(K + 1):
            w = RECIP[k + 1 : k + 1 + nt]  # exactly nt entries, by the check above
            C = sum(map(mul, tc, w))
            R = sum(map(mul, tr, w)) + sabs  # |t_j| * 1 + r_j * (RECIP + 1)
            f = FACT[k]
            out.append(((C >> Q) // f, ((R >> Q) + tail + 2) // f + 2))
        return out

    def recip_series(D):
        """Formal power series 1/D; inv checks that the constant term does not contain 0."""
        q = [inv(D[0])]
        m = ineg(q[0])
        for k in range(1, len(D)):
            q.append(imul(m, idot(D[1 : k + 1], q[k - 1 :: -1])))  # sum_{i=1..k} D_i q_{k-i}, k terms
        return q

    def q2lo(a):
        return (a[0] - a[1]) >> (Q - P)

    def q2hi(a):
        return -((-(a[0] + a[1])) >> (Q - P))

    PIECE = ONE >> 1  # functions involving a division are evaluated on voltage pieces of at most 1/2 mV

    def rate_coeffs(ulo, uhi, K):
        """Enclosures, valid for every u0 in [ulo, uhi], of the coefficients g_0..g_K in f(u0 + 16 d) = sum_k g_k d^k for
        f = alpha_n, alpha_n+beta_n, alpha_m, alpha_m+beta_m, alpha_h, alpha_h+beta_h. There is no case distinction near the
        removable singularities: psi is always evaluated as 1/E."""
        need(ulo <= uhi, "rate_coeffs: empty voltage interval")
        n = 1 + (uhi - ulo) // PIECE
        pts = [ulo + ((uhi - ulo) * i) // n for i in range(n + 1)]
        T10 = 10 * ONE
        En = [E_coeffs(T10 - U, T10, K) for U in pts]  # z = (10-u)/10
        Em = [E_coeffs(25 * ONE - U, T10, K) for U in pts]  # z = (25-u)/10
        Xh = [exp_q(30 * ONE - U, T10) for U in pts]  # e^{(30-u)/10}
        an = am = bh = None
        for i in range(n):
            # z decreases with u and E^{(k)} increases with z (positive integrand), so the end points give the bounds
            pn = recip_series([lohi(q2lo(En[i + 1][k]), q2hi(En[i][k])) for k in range(K + 1)])
            pm = recip_series([lohi(q2lo(Em[i + 1][k]), q2hi(Em[i][k])) for k in range(K + 1)])
            e = lohi(q2lo(Xh[i + 1]), q2hi(Xh[i]))
            D = [scale(e, (-8) ** k, 5**k * FACT[k]) for k in range(K + 1)]
            D[0] = (D[0][0] + ONE, D[0][1])
            ph = recip_series(D)
            if an is None:
                an, am, bh = pn, pm, ph
            else:
                an, am, bh = [
                    [lohi(min(lo_(x), lo_(y)), max(hi_(x), hi_(y))) for x, y in zip(s, t, strict=True)]
                    for s, t in ((an, pn), (am, pm), (bh, ph))
                ]
        an = [scale(x, (-8) ** k, 10 * 5**k) for k, x in enumerate(an)]
        am = [scale(x, (-8) ** k, 5**k) for k, x in enumerate(am)]

        def ex(cn, cd, den):
            """(cn/cd) exp(-u/den): the coefficients are (cn/cd) e^{-u0/den} (-16/den)^k/k!."""
            e_ = lohi(q2lo(exp_q(-uhi, den * ONE)), q2hi(exp_q(-ulo, den * ONE)))
            return [scale(e_, cn * (-16) ** k, cd * den**k * FACT[k]) for k in range(K + 1)]

        bn = ex(1, 8, 80)
        bm = ex(4, 1, 18)
        ah = ex(7, 100, 20)
        add = lambda s, t: [iadd(x, y) for x, y in zip(s, t, strict=True)]
        return an, add(an, bn), am, add(am, bm), ah, add(ah, bh)

    # ======================================================================
    # 3. Taylor coefficients with jets
    # ======================================================================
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

    CONST = rat(31839, 1000)  # 10 * (3/10) * (10613/1000)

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
            u.push(uk)
            m.push(mk)
            n.push(nk)
            h.push(hk)
            if k == 0:
                us.push([(uk[0][0] - 115 * ONE, uk[0][1])] + list(uk[1:]))
                ub.push([(uk[0][0] + 12 * ONE, uk[0][1])] + list(uk[1:]))
            else:
                us.push(uk)
                ub.push(uk)
            dk = [Z if a == Z else (a[0] >> 4, (a[1] >> 4) + 2) for a in uk]
            if k == 0:
                dk[0] = Z  # u0 is the initial voltage of the trajectory itself, so this is exact
            row = [dk]
            if k == 0:
                pw.append(Ser(nc))
            pw[0].push(dk)
            for i in range(2, k + nil + 1):
                if len(pw) < i:
                    pw.append(Ser(nc))
                v = conv(pw[0], pw[i - 2], pairs)
                pw[i - 1].push(v)
                need(
                    len(pw[i - 1].c[0]) == k + 1 - max(0, i - nil),
                    "delayed-power invariant L_i = max(0, i - nu)",
                )
                row.append(v)
            # R6: degree k of the rates = sum_{i=1}^{k+nu} g_i (d^i)_k. The lists gc, gm, gr hold g_1..g_{N-1+nu}; map stops at
            # the shorter list, i.e. it uses exactly the prefix g_1..g_{k+nu}, because (d^i)_k = 0 for i > k + nu.
            need(
                len(row) == k + nil and all(len(f) >= len(row) for f in gc),
                "prefix of the rate coefficients",
            )
            R6 = [[] for _ in range(6)]
            for q in range(nc):
                rc = [v[q][0] for v in row]
                rr = [v[q][1] for v in row]
                rm = [abs(v[q][0]) + v[q][1] for v in row]
                for f in range(6):
                    R6[f].append(
                        rnd(sum(map(mul, gc[f], rc)), sum(map(mul, gm[f], rr)) + sum(map(mul, gr[f], rm)))
                    )
            if k == 0:
                for f in range(6):
                    R6[f][0] = iadd(R6[f][0], g[f][0])
            an, snk, am, smk, ah, shk = R6
            sn.push(snk)
            sm.push(smk)
            sh.push(shk)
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
            for q in range(nc):  # 10 u' = -1200 m^3 h (u-115) - 360 n^4 (u+12) - 3 u + 10 J + 31.839
                c = -1200 * a1[q][0] - 360 * a2[q][0] - 3 * uk[q][0]
                r = 1200 * a1[q][1] + 360 * a2[q][1] + 3 * uk[q][1]
                if k == 0:
                    c += 10 * J[q][0]
                    r += 10 * J[q][1]
                    if q == 0:
                        c += CONST[0]
                        r += CONST[1]
                du.append(scale((c, r), hn, 10 * den))
            out.append(
                [du]
                + [
                    [scale(isub(s, t), hn, den) for s, t in zip(al, tt, strict=True)]
                    for al, tt in ((am, t1), (an, t2), (ah, t3))
                ]
            )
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
                    need(
                        mag(self.rem[v][q]) < ee[v][q],
                        "a priori enclosure failed (variable %d, component %d)" % (v, q),
                    )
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
        for _ in range(
            12
        ):  # optional Newton iteration for a good candidate s; the proof does not rely on it
            a, b = 0, 0
            for Sk in reversed(st.S):
                b = ((b * s) >> P) + a
                a = ((a * s) >> P) + Sk[0][0][0]
            if (
                b == 0
            ):  # derivative of the rounded, truncated midpoint polynomial: keep the current interior s
                break
            s = min(max(s - ((a - USEC) << P) // b, 1), ONE - 1)
        us = st.at((s, 0))[0][0]
        # mean value theorem, for any s in (0,1): s* = s - (u(s) - 4.5)/u'(xi) with xi in (0,1)
        S = isub((s, 0), imul((us[0] - USEC, us[1]), inv(du)))
        need(lo_(S) > 0 and hi_(S) < ONE, "arrival time not inside (0,1)")
        return S

    return SimpleNamespace(**locals())


# Global settings. 2**92 is the fixed-point integer scale throughout.
P = 92
K = kernel(P)
S = K.ONE
Z = K.Z
U = (S, 0)
r = range(4)
# Enclose the exact printed decimal plus or minus 10**-13.
J0 = K.rat(78575827403, 10**10)
J = (J0[0], J0[1] + 1 + S // 10**13)
# Scalar plus four first derivatives, with products of two nilpotents zero.

ALG = (5, [[(0, 0)]] + [[(0, d), (d, 0)] for d in range(1, 5)], 1)
SCAL = (1, [[(0, 0)]], 1)
I = [[U if i == j else Z for j in r] for i in r]
center = lambda x: (x[0], 0)
add, sub, bmul, neg, dot = K.iadd, K.isub, K.imul, K.ineg, K.idot


def mv(A, b):
    return [dot(row, b) for row in A]


def mm(A, B):
    return [[dot(row, col) for col in zip(*B)] for row in A]


def solve(A, b):
    a = [row + [y] for row, y in zip(A, b, strict=True)]
    for k in r:
        c = K.inv(a[k][k])
        a[k] = [bmul(x, c) for x in a[k]]
        for j in r:
            if j != k:
                a[j] = [sub(y, bmul(a[j][k], x)) for x, y in zip(a[k], a[j])]
    return [row[4] for row in a]


def project(st):
    """Enclose the section hit and project all tangent columns onto u = 4.5."""
    s = K.hit_time(st)
    w = st.at(s)
    w[0][0] = (K.USEC, 0)
    f = [v[0] for v in K.taylor([[row[0]] for row in w], [J], 1, 0, 1, SCAL)[1]]
    need(K.lo_(f[0]) > 0, "rising")
    tau = [bmul(neg(K.inv(f[0])), d) for d in w[0][1:]]
    return [
        [row[0]] + ([Z] * len(tau) if i == 0 else [add(d, bmul(f[i], t)) for d, t in zip(row[1:], tau)])
        for i, row in enumerate(w)
    ], s


# Trial chart from Chase Hendrick, rounded. Trial gate centers for a long excursion.
# These define exact dyadics after flooring below. They are not assumed to be periodic.
E3 = [
    [-347111156369647, 172886679146166, 9972341638577220],
    [-1917265814531972, 1251416312917606, 665370341528584],
    [-9808343674726676, 9919882429138840, -331186582024642],
]
X3 = [
    [850833767999684, 3769837472238322, 4372728015126227],
    [850833767999757, 3769837472238874, 4372728015130714],
    [850833767999550, 3769837472237797, 4372728015125679],
    [850833767992064, 3769837472196424, 4372728014914164],
    [850833767744090, 3769837470826748, 4372728007907206],
    [850833759542221, 3769837425523714, 4372727776145274],
    [850833488187585, 3769835926623958, 4372720107198604],
    [850824426232423, 3769785789337816, 4372462628545152],
    [850166690326062, 3765019426780608, 4334652142326364],
    [850616375027385, 3768265012721353, 4360275538535208],
    [850770106149739, 3769376759835722, 4369077035875942],
    [850815547408218, 3769705592796090, 4371682703013390],
    [850828584506826, 3769799952872639, 4372430608933013],
    [850832295845968, 3769826816308118, 4372643546936729],
    [850833350094313, 3769834447292244, 4372704036652915],
    [850833649383430, 3769836613651311, 4372721209175618],
    [850833734333551, 3769837228550750, 4372726083433572],
    [850833758444594, 3769837403075132, 4372727466874874],
    [850833765287836, 3769837452608976, 4372727859525878],
    [850833767230090, 3769837466667708, 4372727970968384],
    [850833767781333, 3769837470657863, 4372728002598040],
    [850833767937796, 3769837471790342, 4372728011575140],
    [850833767982201, 3769837472111770, 4372728014123048],
    [850833767994798, 3769837472203002, 4372728014846240],
    [850833767998382, 3769837472228892, 4372728015051465],
    [850833767999396, 3769837472236241, 4372728015109724],
]


SCALE = 10**16
E = [[center(K.rat(y, SCALE)) for y in row] for row in E3]
E = [[Z] * 4] + [[Z] + row for row in E]
E[0][0] = U
Ei = [list(row) for row in zip(*[solve(E, row) for row in I])]
X = [[center(K.rat(y, SCALE)) for y in row] for row in X3]


# Integer radii of the mixed boundary block and internal shooting blocks.
# Edge labels determine the trial data. The section radii here happen to be constant.
def radii(id):
    R = S // 10**11
    return [R, R // 12, R, R // 12]


def middles(id):
    R = S // 10**11
    return [int(c * R) for c in ([8500, 88, 18, 30] if id in (7, 8) else [8000, 80, 9, 20])]


def bind(ds, id, end, Rm):
    """Return a normalized upper bound in parts per million for the worst row.
    ds[j] contains derivative hulls over the box and value enclosures at its center.
    """
    n = len(ds)
    need(n > 1, "separate first and final steps")
    R0, RN = radii(id), radii(end)
    R = [R0] + [Rm] * (n - 1)
    ds[0] = (mm(ds[0][0], E), ds[0][1])
    ds[-1] = (mm(Ei, ds[-1][0]), mv(Ei, ds[-1][1]))
    for row in ds[0][0]:
        row[0] = Z

    A0 = [[[x[0] for x in row] for row in A] for A, b in ds]
    # The first derivative columns 2,3 are external. Their interval radii still
    # enter eta with the same weights as the internal terminal coordinates.
    p0 = list(zip(*A0[0]))[2:]
    A0[0] = [[0, row[1], 0, 0] for row in A0[0]]

    def pointmat(A, B):
        return [[sum(x * y for x, y in zip(row, col)) >> P for col in zip(*B)] for row in A]

    # Guess the last block of the first four preconditioner rows using
    # H - A_last ... A_0. All row defects are verified from scratch below.
    Id = [[x[0] for x in row] for row in I]
    Id[1][1] = 0
    M = A0[0]
    for Aj in A0[1:]:
        M = pointmat(Aj, M)
    d = [[(Id[i][j] - M[i][j], 0) for j in r] for i in r]
    g = [list(x) for x in zip(*[[a[0] for a in solve(d, z)] for z in I])]
    eta = [
        [b[i][1] * S + sum(x[1] * y for x, y in zip(A[i], R[j])) for i in r] for j, (A, b) in enumerate(ds)
    ]
    # Use the signed center displacement. Enclose derivative and residual radii separately.
    norms = []

    rests = [[x[0] for x in b] for D, b in ds]
    A0t = [list(zip(*A)) for A in A0]
    for i in range(n):
        for k in r:
            v = g[k]
            # v represents one block of a row of G at scale S. Accumulate
            # bounds for displacement plus Jacobian in units of 1 / S**3.
            out = abs(v[1]) * RN[1] * S
            worst = 0
            res = 0
            for j in range(n - 1, -1, -1):
                res += sum(map(mul, v, rests[j]))
                worst += sum(abs(u) * w for u, w in zip(v, eta[j]))
                z = [sum(map(mul, v, col)) for col in A0t[j]]
                if i == j:
                    z[k] += S * S
                if j == 0:
                    inp = sum(abs(sum(map(mul, v, col))) * rs for col, rs in zip(p0, R0[2:]))
                    wrap = sum(abs(z[l] - (g[k][l] * S if l != 1 else 0)) * R0[l] for l in r)
                else:
                    # Define the previous block by flooring z / S, which
                    # leaves less than S integer units of defect per column.
                    v = [x >> P for x in z]
                    worst += sum(R[j]) * S
            worst += S * abs(res)
            den = S * S * R[i][k]
            norms.append((worst + inp + out + wrap, den))
        g = pointmat(A0[i], g)
    return max(-((-a * 10**6) // b) for a, b in norms)


def run(id, end, hn, hq, n, m):
    """Certify the edge, including the first-upward-return convention."""
    x = [(K.USEC, 0)] + X[id]
    downs = 0
    target = [(K.USEC, 0)] + X[end]
    ds = []
    R0 = radii(id)
    Rm = middles(id)
    for i in range(2048):
        if i == 0:
            shape = [
                (c, sum(abs(v[0]) * b for v, b in zip(row[1:], R0[1:])) // S + 1 if j else 0)
                for j, ((c, _), row) in enumerate(zip(x, E))
            ]
        else:
            shape = [(v[0], Rm[j]) for j, v in enumerate(x)]
        # A higher-order value at the center for the small residual, and
        # lower-order first derivatives throughout the shooting box.
        st0 = K.Step([[v] for v in x], [J], hn, hq, m, SCAL)
        st = K.Step([[v] + I[j] for j, v in enumerate(shape)], [J] + [Z] * 4, hn, hq, n, ALG)
        for z in st.W[1:]:
            need(K.lo_(z[0]) > 0 and K.hi_(z[0]) < S, "gate range")
        a = st.W[0][0]
        endstep = False
        if K.lo_(a) <= K.USEC <= K.hi_(a):
            sign = 1 if K.lo_(st.T1[0][0]) > 0 else -1 if K.hi_(st.T1[0][0]) < 0 else 0
            need(sign != 0, "indefinite")
            y = st.end()[0][0]
            z = st.S[0][0][0]
            if i == 0:
                need(sign == 1 and K.lo_(y) > K.USEC, "start")
            else:
                need(
                    (K.lo_(z) > K.USEC or K.hi_(z) < K.USEC) and (K.lo_(y) > K.USEC or K.hi_(y) < K.USEC),
                    "ambiguous",
                )
                if K.lo_(z) > K.USEC and K.hi_(y) < K.USEC:
                    need(sign == -1, "falling")
                    downs += 1
                if K.hi_(z) < K.USEC and K.lo_(y) > K.USEC:
                    need(sign == 1 and downs == 1, "return")
                    endstep = True
        if endstep:
            v, _ = project(st0)
            w, _ = project(st)
            x = target
        else:
            w = st.end()
            v = st0.end()
            x = [center(a[0]) for a in v]
        ds.append(([row[1:] for row in w], [sub(v[j][0], x[j]) for j in r]))
        if endstep:
            break
    else:
        raise ValueError("no hit")
    need((i * hn) >= 15 << hq and ((i + 1) * hn) <= 19 << hq and i > 0, "time bounds")
    mu = bind(ds, id, end, Rm)
    print("edge", id, "to", end, "steps", len(ds), "row bound (ppm)", mu, flush=True)
    need(mu < 1000000, "contraction")
    return mu


def check_marker():
    # Bound differences using the third gate (h) alone.
    def bounds(i):
        rad = sum(abs(v[0]) * w for v, w in zip(E[3][1:], radii(i)[1:])) // S + 1
        return X[i][2][0] - rad, X[i][2][0] + rad

    L, H = bounds(7)
    for i in range(26):
        if i == 7:
            continue
        l, h = bounds(i)
        need((h < L and (L - h) * 1000000 > S) or (l > H and (l - H) * 1000000 > S), "marker separation")


def verify():
    need(len(X) == 26, "box count")
    check_marker()
    worst = 0
    for i, j in [(0, 0)] + [(i, (i + 1) % 26) for i in range(26)]:
        n, m = (11, 24) if i == 7 else (10, 18)
        worst = max(worst, run(i, j, 1, 4, n, m))
    print("Verified 27 edges. Maximum row bound in ppm", worst)

    print("Conjugate subsystem entropy (nats per return)", *entropy(), flush=True)


def entropy():
    """Bracket the logarithm of the unique real root greater than 1."""
    a = Q("1.0975614942323274923134240175840")
    b = a + Q(1, 10**31)
    need(1 < a < b and a**25 * (a - 1) < 1 < b**25 * (b - 1), "Perron root")

    def bounds(x):
        z = (x - 1) / (x + 1)
        L = 2 * sum(z ** (2 * k + 1) / (2 * k + 1) for k in range(12))
        return L, L + 2 * z**25 / (25 * (1 - z * z))

    l, h = "0.09309089558868758544", "0.09309089558868758545"
    need(Q(l) < bounds(a)[0] < bounds(b)[1] < Q(h), "log bracket")
    return [l, h]


def verify_local_fold():
    # Local proof kernel and trial data from AkiRA-COM-FP, PR #176, commit 54ac40e7de20057b06de5b132125d40605571084.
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

    def pos(ball,bits=128):
        c,r=ball
        need(c>r>=0,'expected positive interval')
        return Q(c-r,1<<bits),Q(c+r,1<<bits)

    def main():
        A=decode_fold(TRIAL)
        # Only the local zero is needed here, so shrink every trial box and use order 23.
        A.rad=[1<<36]*5+[1]
        A.p_box=23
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
        lo,hi=pos((A.Jc,e[3]),192)
        need(6<lo<=hi<Q(13,2),'fold location')
        print(json.dumps({'interval':[str(lo),str(hi)]}))

    main()


if __name__ == "__main__":
    verify()
    verify_local_fold()
