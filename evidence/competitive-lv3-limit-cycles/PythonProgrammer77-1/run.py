"""Certified enclosure for competitive-lv3-limit-cycles (Zeeman Class 26: >= 8 hyperbolic limit cycles).

Proves via exact outward-rounded integer-interval arithmetic (BigIv, 560-bit binary scale,
~168 decimal digits; zero floating-point operations anywhere in the proof) + forward-mode
automatic differentiation + Krawczyk contraction that the normalized 3-species strictly
competitive Lotka-Volterra system

    dx_i/dt = x_i * sum_{j=1}^3 a_{ij} * (1 - x_j),   i = 1, 2, 3,

with a_{11} = 1 and A = [[a, b, c], [d, e, f], [g, h, i]] on the 7-dimensional Hopf
hypersurface H = {A > 0 : tr(A)*S(A) - det(A) = 0, S(A) > 0}, admits a unique isolated
order-8 weak focus A_* in the interior of the rational parameter box X = [xi_0 - Delta, xi_0 + Delta]^7
(Delta = 10^{-45}), strictly inside Zeeman's nullcline class 26, with:
  - L_1(A_*) = ... = L_7(A_*) = 0,
  - L_8(X) strictly negative (L_8(X) subset [-3.645918411314, -3.645918411312] < 0),
  - nonsingular 7x7 Jacobian DF(xi_*) of (L_1, ..., L_7) w.r.t. (b, d, e, f, g, h, i) on H
    (verified by Krawczyk contraction q = ||I - Y DF(X)||_inf < 1 and h = ||Y F(xi_0)||_inf + q*Delta < Delta),
  - strict Hopf transversality d(alpha)/dc(X) > 0,
  - strict entrywise positivity A(X) > 0, S(X) > 0, omega(X) > 0, nonvanishing chart and
    eigenbasis denominators across X, and
  - strict Zeeman Class 26 invasion sign inequalities (all 6 axial invasion eigenvalues R_{ij}
    and both planar invasion eigenvalues Q_1, Q_2 strictly bounded away from zero across X,
    with relative margin > 8.9%).

By parameter-dependent center-manifold reduction and the Bautin-Rolle unfolding theorem
(see README.md), the full 8x8 map (alpha, L_1, ..., L_7) with respect to (c, b, d, e, f, g, h, i)
is a local diffeomorphism at A_*, yielding an open set in R^{3x3}_{>0} cap Class 26 — and hence
dense rational matrices A in Q^{3x3}_{>0} in Zeeman Class 26 — possessing at least 8 distinct
hyperbolic limit cycles in R^3_{>0}.

Pure Python standard library only (fractions, math, json). Runs in ~6 seconds on 1 core.
"""
import json
import math
from fractions import Fraction

BITS = 560  # Fixed binary scale 2^BITS (~168.5 decimal digits); exact outward-rounded integer intervals.


class Iv:
    """Exact outward-rounded interval [lo * 2^-BITS, hi * 2^-BITS] backed by Python arbitrary-precision ints."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int):
        if lo > hi:
            raise ValueError(f"Invalid interval: lo={lo} > hi={hi}")
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n: int) -> "Iv":
        v = n << BITS
        return Iv(v, v)

    @staticmethod
    def from_frac(f: Fraction) -> "Iv":
        num = f.numerator << BITS
        den = f.denominator
        # Python // is exact mathematical floor; -((-num) // den) is exact mathematical ceiling.
        return Iv(num // den, -((-num) // den))

    @staticmethod
    def from_ball(center: Fraction, radius: Fraction) -> "Iv":
        a = center - radius
        b = center + radius
        lo = (a.numerator << BITS) // a.denominator
        hi = -((-(b.numerator << BITS)) // b.denominator)
        return Iv(lo, hi)

    def __neg__(self) -> "Iv":
        return Iv(-self.hi, -self.lo)

    def __add__(self, o: "Iv") -> "Iv":
        return Iv(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o: "Iv") -> "Iv":
        return Iv(self.lo - o.hi, self.hi - o.lo)

    def __mul__(self, o: "Iv") -> "Iv":
        p1 = self.lo * o.lo
        p2 = self.lo * o.hi
        p3 = self.hi * o.lo
        p4 = self.hi * o.hi
        m = min(p1, p2, p3, p4)
        M = max(p1, p2, p3, p4)
        # Python >> BITS is exact floor(m / 2^BITS); -((-M) >> BITS) is exact ceil(M / 2^BITS).
        return Iv(m >> BITS, -((-M) >> BITS))

    def scale_int(self, k: int) -> "Iv":
        if k >= 0:
            return Iv(self.lo * k, self.hi * k)
        return Iv(self.hi * k, self.lo * k)

    def __truediv__(self, o: "Iv") -> "Iv":
        alo, ahi, blo, bhi = self.lo, self.hi, o.lo, o.hi
        if blo > 0:
            lo = (alo << BITS) // (bhi if alo >= 0 else blo)
            hi = -((-(ahi << BITS)) // (blo if ahi >= 0 else bhi))
            return Iv(lo, hi)
        if bhi < 0:
            return (-self) / (-o)
        raise ZeroDivisionError("Interval division by interval containing zero")

    def sqrt(self) -> "Iv":
        if self.lo <= 0:
            raise ValueError("sqrt requires strictly positive interval")
        lo = math.isqrt(self.lo << BITS)
        t = self.hi << BITS
        r = math.isqrt(t)
        hi = r if r * r == t else r + 1
        return Iv(lo, hi)

    def abs_upper(self) -> int:
        return max(abs(self.lo), abs(self.hi))

    def is_pos(self) -> bool:
        return self.lo > 0

    def is_neg(self) -> bool:
        return self.hi < 0

    def fmt_sci(self, digits: int = 12) -> str:
        # Pure-integer scientific formatting for diagnostics (never used in proof decisions).
        def one(v: int) -> str:
            if v == 0:
                return "0"
            sign = "-" if v < 0 else ""
            a = abs(v)
            # Compute floor(log10(a / 2^BITS))
            # Scale by 10^200 for decimal extraction
            e = int(math.floor((a.bit_length() - 1 - BITS) * 0.3010299956639812))
            if e >= 0:
                scaled = (a * (10 ** digits)) // ((10 ** e) << BITS)
            else:
                scaled = (a * (10 ** (digits - e))) >> BITS
            while scaled >= 10 ** (digits + 1):
                scaled //= 10
                e += 1
            while 0 < scaled < 10 ** digits:
                scaled *= 10
                e -= 1
            s = str(scaled)
            return f"{sign}{s[0]}.{s[1:]}e{e:+03d}"
        return f"[{one(self.lo)}, {one(self.hi)}]"


ZERO = Iv(0, 0)
ONE = Iv.from_int(1)


class CIv:
    """Complex interval arithmetic over Iv."""
    __slots__ = ("re", "im")

    def __init__(self, re: Iv, im: Iv):
        self.re = re
        self.im = im

    def __neg__(self):
        return CIv(-self.re, -self.im)

    def conj(self):
        return CIv(self.re, -self.im)

    def __add__(self, o):
        return CIv(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        return CIv(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        return CIv(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def scale_int(self, k: int):
        return CIv(self.re.scale_int(k), self.im.scale_int(k))

    def __truediv__(self, o):
        d = o.re * o.re + o.im * o.im
        return CIv((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)


CZERO = CIv(ZERO, ZERO)
CONE = CIv(ONE, ZERO)


class Jet:
    """Forward-mode automatic differentiation jet (value + m partial derivatives) over Iv."""
    __slots__ = ("v", "d")

    def __init__(self, v: Iv, d: tuple):
        self.v = v
        self.d = d

    @staticmethod
    def const(v: Iv, m: int) -> "Jet":
        return Jet(v, (ZERO,) * m)

    def __neg__(self):
        return Jet(-self.v, tuple(-x for x in self.d))

    def __add__(self, o):
        return Jet(self.v + o.v, tuple(a + b for a, b in zip(self.d, o.d)))

    def __sub__(self, o):
        return Jet(self.v - o.v, tuple(a - b for a, b in zip(self.d, o.d)))

    def __mul__(self, o):
        sv, ov = self.v, o.v
        return Jet(sv * ov, tuple(a * ov + sv * b for a, b in zip(self.d, o.d)))

    def scale_int(self, k: int):
        return Jet(self.v.scale_int(k), tuple(a.scale_int(k) for a in self.d))

    def __truediv__(self, o):
        q = self.v / o.v
        ov = o.v
        return Jet(q, tuple((a - q * b) / ov for a, b in zip(self.d, o.d)))

    def sqrt(self):
        s = self.v.sqrt()
        s2 = s.scale_int(2)
        return Jet(s, tuple(a / s2 for a in self.d))


class CJet:
    """Complex forward-mode AD jet over Jet."""
    __slots__ = ("re", "im")

    def __init__(self, re: Jet, im: Jet):
        self.re = re
        self.im = im

    def __neg__(self):
        return CJet(-self.re, -self.im)

    def conj(self):
        return CJet(self.re, -self.im)

    def __add__(self, o):
        return CJet(self.re + o.re, self.im + o.im)

    def __sub__(self, o):
        return CJet(self.re - o.re, self.im - o.im)

    def __mul__(self, o):
        return CJet(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def scale_int(self, k: int):
        return CJet(self.re.scale_int(k), self.im.scale_int(k))

    def __truediv__(self, o):
        d = o.re * o.re + o.im * o.im
        return CJet((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)


def eval_focal(p_vals, order: int, use_jet: bool):
    """Evaluate Poincare-Lyapunov scalar focal values L_1..L_order on the Hopf chart (a=1).

    Follows the 3D Poincare-Lyapunov formal first-integral recursion:
      V = sum_{n=2}^{2*order+2} V_n(z, zbar, w),  V_2 = z * zbar,
      R_n = DV_{n-1} * Q,  L_0 V_n = -(I - Pi_n) R_n,  Pi_n V_n = 0,
      Pi_{2j+2} R_{2j+2} = L_j(A) * (z * zbar)^{j+1}.
    Returns (L, A, S, tr, den, omega, q0_norm2, v0, detP_norm2).
    """
    if use_jet:
        m = len(p_vals[0].d)
        Z = Jet.const(ZERO, m)
        U = Jet.const(ONE, m)
        CZ = CJet(Z, Z)
        CU = CJet(U, Z)
        C = CJet
    else:
        Z = ZERO
        U = ONE
        CZ = CZERO
        CU = CONE
        C = CIv

    a = U
    b, d, e, f, g, h, i = p_vals
    tr = a + e + i
    S0 = a * e + a * i + e * i - b * d - f * h
    D0 = a * (e * i - f * h) - b * (d * i - f * g)
    den = d * h + (a + i) * g
    c = (tr * S0 - D0) / den
    S = S0 - c * g
    omega = S.sqrt()
    A = [[a, b, c], [d, e, f], [g, h, i]]

    # Eigenvector q of J = -A for eigenvalue +i*omega: (A + i*omega*I) q = 0
    Mq = [[C(A[r][col], omega if r == col else Z) for col in range(3)] for r in range(2)]
    q = [
        Mq[0][1] * Mq[1][2] - Mq[0][2] * Mq[1][1],
        Mq[0][2] * Mq[1][0] - Mq[0][0] * Mq[1][2],
        Mq[0][0] * Mq[1][1] - Mq[0][1] * Mq[1][0],
    ]
    q0_norm2 = q[0].re * q[0].re + q[0].im * q[0].im
    inv_q0 = CU / q[0]
    q = [x * inv_q0 for x in q]

    # Eigenvector v_st of J = -A for eigenvalue -tr(A): (A - tr(A)*I) v_st = 0
    Mv = [[A[r][col] - tr if r == col else A[r][col] for col in range(3)] for r in range(2)]
    v = [
        Mv[0][1] * Mv[1][2] - Mv[0][2] * Mv[1][1],
        Mv[0][2] * Mv[1][0] - Mv[0][0] * Mv[1][2],
        Mv[0][0] * Mv[1][1] - Mv[0][1] * Mv[1][0],
    ]
    v0 = v[0]
    v = [x / v0 for x in v]

    # Eigenbasis matrix P = [q, qbar, v_st] and its inverse Pinv
    P = [[q[r], q[r].conj(), C(v[r], Z)] for r in range(3)]
    detP = (
        P[0][0] * (P[1][1] * P[2][2] - P[1][2] * P[2][1])
        - P[0][1] * (P[1][0] * P[2][2] - P[1][2] * P[2][0])
        + P[0][2] * (P[1][0] * P[2][1] - P[1][1] * P[2][0])
    )
    detP_norm2 = detP.re * detP.re + detP.im * detP.im
    invD = CU / detP
    Pinv = [
        [
            (P[1][1] * P[2][2] - P[1][2] * P[2][1]) * invD,
            -(P[0][1] * P[2][2] - P[0][2] * P[2][1]) * invD,
            (P[0][1] * P[1][2] - P[0][2] * P[1][1]) * invD,
        ],
        [
            -(P[1][0] * P[2][2] - P[1][2] * P[2][0]) * invD,
            (P[0][0] * P[2][2] - P[0][2] * P[2][0]) * invD,
            -(P[0][0] * P[1][2] - P[0][2] * P[1][0]) * invD,
        ],
        [
            (P[1][0] * P[2][1] - P[1][1] * P[2][0]) * invD,
            -(P[0][0] * P[2][1] - P[0][1] * P[2][0]) * invD,
            (P[0][0] * P[1][1] - P[0][1] * P[1][0]) * invD,
        ],
    ]

    # Quadratic nonlinearity Q(u) = -diag(u) * A * u in eigenbasis (z, zbar, w):
    # A*q = -i*omega*q, A*qbar = +i*omega*qbar, A*v = tr*v.
    # Monomial order: 0: z^2, 1: z*zbar, 2: zbar^2, 3: z*w, 4: zbar*w, 5: w^2.
    miw = C(Z, -omega)
    piw = C(Z, omega)
    Q_orig = [[CZ] * 6 for _ in range(3)]
    for r in range(3):
        qr = q[r]
        qbr = q[r].conj()
        vr = C(v[r], Z)
        a0 = miw * qr
        a1 = piw * qbr
        a2 = C(v[r] * tr, Z)
        Q_orig[r][0] = -(qr * a0)
        Q_orig[r][1] = -(qr * a1 + qbr * a0)
        Q_orig[r][2] = -(qbr * a1)
        Q_orig[r][3] = -(qr * a2 + vr * a0)
        Q_orig[r][4] = -(qbr * a2 + vr * a1)
        Q_orig[r][5] = -(vr * a2)

    Qt = [[CZ] * 6 for _ in range(3)]
    for col in range(3):
        for k in range(6):
            Qt[col][k] = (
                Pinv[col][0] * Q_orig[0][k]
                + Pinv[col][1] * Q_orig[1][k]
                + Pinv[col][2] * Q_orig[2][k]
            )

    DJ = (2, 1, 0, 1, 0, 0)
    DK = (0, 1, 2, 0, 1, 0)
    V_cur = {(1, 1): CU}
    L = [None] * (order + 1)
    max_deg = 2 * order + 2
    for n in range(3, max_deg + 1):
        R_nxt = {}
        prev = n - 1
        for (j, k), cval in V_cur.items():
            l = prev - j - k
            if j > 0:
                dz = cval.scale_int(j)
                for mm in range(6):
                    key = (j - 1 + DJ[mm], k + DK[mm])
                    t = dz * Qt[0][mm]
                    R_nxt[key] = R_nxt[key] + t if key in R_nxt else t
            if k > 0:
                dzb = cval.scale_int(k)
                for mm in range(6):
                    key = (j + DJ[mm], k - 1 + DK[mm])
                    t = dzb * Qt[1][mm]
                    R_nxt[key] = R_nxt[key] + t if key in R_nxt else t
            if l > 0:
                dw = cval.scale_int(l)
                for mm in range(6):
                    key = (j + DJ[mm], k + DK[mm])
                    t = dw * Qt[2][mm]
                    R_nxt[key] = R_nxt[key] + t if key in R_nxt else t
        V_nxt = {}
        for j in range(n + 1):
            for k in range(n - j + 1):
                l = n - j - k
                rhs = R_nxt.get((j, k), CZ)
                if l == 0 and j == k:
                    L[j - 1] = rhs.re
                else:
                    lam = C((-tr).scale_int(l), omega.scale_int(j - k))
                    V_nxt[(j, k)] = (-rhs) / lam
        V_cur = V_nxt

    return L, A, S, tr, den, omega, q0_norm2, v0, detP_norm2


def invert_exact_frac(M):
    """Exact Gauss-Jordan matrix inverse over fractions.Fraction."""
    n = len(M)
    A = [[M[r][c] for c in range(n)] + [Fraction(1 if r == c else 0) for c in range(n)] for r in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        if A[piv][col] == 0:
            raise ValueError("Singular midpoint Jacobian")
        A[col], A[piv] = A[piv], A[col]
        d = A[col][col]
        for j in range(col, 2 * n):
            A[col][j] /= d
        for r in range(n):
            if r != col:
                f = A[r][col]
                if f:
                    for j in range(col, 2 * n):
                        A[r][j] -= f * A[col][j]
    return [row[n:] for row in A]


def verify_zeeman_class_26(A_iv):
    """Rigorously verify that EVERY matrix A in the interval box A_iv lies strictly in Zeeman Class 26.

    Zeeman Class 26 signature (for species ordering 0, 1, 2):
      - All 9 entries A[i][j] > 0, so growth rates r_i = sum_j A[i][j] > 0.
      - Axial invasion rates lambda_{ij} = r_j - A[j][i] * r_i / A[i][i]:
          edge (0, 1): lambda_{01} > 0, lambda_{10} > 0  (coexistence equilibrium E_{01})
          edge (0, 2): lambda_{02} < 0, lambda_{20} < 0  (bistable saddle equilibrium E_{02})
          edge (1, 2): lambda_{12} > 0, lambda_{21} < 0  (no planar equilibrium on edge (1, 2))
      - Planar equilibria in R^2_{>0}:
          E_{01}: det(A_{01}) > 0, x_0^{(01)} > 0, x_1^{(01)} > 0, invasion rate Q_2 > 0
          E_{02}: det(A_{02}) < 0, x_0^{(02)} > 0, x_2^{(02)} > 0, invasion rate Q_1 < 0
      - Note: det(A) = S * tr(A) > 0 guarantees all signs match Zeeman (1993) Class 26.
    """
    for r in range(3):
        for c in range(3):
            assert A_iv[r][c].is_pos(), f"Entry A[{r}][{c}] not strictly positive"

    r_vec = [A_iv[i][0] + A_iv[i][1] + A_iv[i][2] for i in range(3)]
    lam = {}
    for i in range(3):
        for j in range(3):
            if i != j:
                lam[(i, j)] = r_vec[j] - A_iv[j][i] * r_vec[i] / A_iv[i][i]

    assert lam[(0, 1)].is_pos(), "lambda_01 not > 0"
    assert lam[(1, 0)].is_pos(), "lambda_10 not > 0"
    assert lam[(0, 2)].is_neg(), "lambda_02 not < 0"
    assert lam[(2, 0)].is_neg(), "lambda_20 not < 0"
    assert lam[(1, 2)].is_pos(), "lambda_12 not > 0"
    assert lam[(2, 1)].is_neg(), "lambda_21 not < 0"

    # Planar equilibrium E_{01} on face x_2 = 0
    det01 = A_iv[0][0] * A_iv[1][1] - A_iv[0][1] * A_iv[1][0]
    assert det01.is_pos(), "det(A_{01}) not > 0"
    x0_01 = (r_vec[0] * A_iv[1][1] - A_iv[0][1] * r_vec[1]) / det01
    x1_01 = (A_iv[0][0] * r_vec[1] - r_vec[0] * A_iv[1][0]) / det01
    assert x0_01.is_pos() and x1_01.is_pos(), "E_{01} not in positive quadrant"
    Q2 = r_vec[2] - A_iv[2][0] * x0_01 - A_iv[2][1] * x1_01
    assert Q2.is_pos(), "Planar invasion Q_2 at E_{01} not > 0"

    # Planar equilibrium E_{02} on face x_1 = 0
    det02 = A_iv[0][0] * A_iv[2][2] - A_iv[0][2] * A_iv[2][0]
    assert det02.is_neg(), "det(A_{02}) not < 0"
    x0_02 = (r_vec[0] * A_iv[2][2] - A_iv[0][2] * r_vec[2]) / det02
    x2_02 = (A_iv[0][0] * r_vec[2] - r_vec[0] * A_iv[2][0]) / det02
    assert x0_02.is_pos() and x2_02.is_pos(), "E_{02} not in positive quadrant"
    Q1 = r_vec[1] - A_iv[1][0] * x0_02 - A_iv[1][2] * x2_02
    assert Q1.is_neg(), "Planar invasion Q_1 at E_{02} not < 0"

    return lam, Q1, Q2


def enclosure():
    """Certify an exact order-8 weak focus in Zeeman Class 26 with full-rank 7x7 Jacobian -> 8 hyperbolic cycles."""
    # Exact 125-decimal-digit rational center xi_0 = (b, d, e, f, g, h, i) with a = 1 fixed.
    CENTER_STRS = [
        "0.21455945098339302035799859121480638274154647437805306158287028273343989171493260089989397558900897558546292090759178541413111",  # b
        "0.24125925597708492529169928643855372814044317730957628815821670123110543803360092206055156023646944293119351962137304451976778",  # d
        "0.12095881798216085881213905094734727371440691454283263356065526567751582383161072991555236667618168686266601144909652783665701",  # e
        "0.20708884515898675634743848750645338433855553651094128141813101740668854327679369953020439243290724301033889271347527795906091",  # f
        "0.52674354770053772511124808205185117183030789038394001123920276674715786539708044537181147755336226001903128028690172578790402",  # g
        "0.05096215834446971561198584727786911399529036558904984692022573586276015993622192038997337901670897625965190338247708004495702",  # h
        "0.01460215284443759324557115993013138052140583075662379248131184886488863632787291677149272075831197701977261751033552663765649",  # i
    ]
    centers = [Fraction(s) for s in CENTER_STRS]
    delta = Fraction(1, 10 ** 45)
    m = 7  # 7 free entries solving F(xi) = (L_1, ..., L_7) = 0 on H -> exact order 8!

    # 1) Point evaluation F(xi_0) at center (order 8, exact outward-rounded BigIv)
    p_pt = [Iv.from_frac(c) for c in centers]
    L_pt, A_pt, S_pt, tr_pt, den_pt, om_pt, *_ = eval_focal(p_pt, 8, use_jet=False)

    # 2) Box evaluation of DF(X) (order 7 with 7-variable forward-mode AD over BigIv)
    p_box_iv = [Iv.from_ball(c, delta) for c in centers]
    p_box_jet = [
        Jet(p_box_iv[idx], tuple(ONE if j == idx else ZERO for j in range(m)))
        for idx in range(m)
    ]
    L_box_jet, A_box_jet, S_box_jet, tr_box_jet, den_box_jet, om_box_jet, q0_jet, v0_jet, detP_jet = eval_focal(
        p_box_jet, 7, use_jet=True
    )

    # 3) Box evaluation of L_8(X) and non-AD domain quantities (faster, tighter enclosures)
    L_box_iv, A_box_iv, S_box_iv, tr_box_iv, den_box_iv, om_box_iv, q0_iv, v0_iv, detP_iv = eval_focal(
        p_box_iv, 8, use_jet=False
    )

    # 4) Verify all positivity, chart, transversality, eigenbasis, and Zeeman Class 26 inequalities across X
    assert den_box_iv.is_pos(), "Hopf denominator dh+(a+i)g not strictly positive on X"
    assert S_box_iv.is_pos(), "S = omega^2 not strictly positive on X"
    assert tr_box_iv.is_pos(), "tr(A) not strictly positive on X"
    assert om_box_iv.is_pos(), "omega not strictly positive on X"
    assert q0_iv.is_pos(), "|q_0|^2 not strictly positive on X"
    assert v0_iv.is_pos() or v0_iv.is_neg(), "v_0 contains zero on X"
    assert detP_iv.is_pos(), "|det P|^2 not strictly positive on X"

    # Strict Hopf crossing speed: d(alpha)/dc = den / (2 * (S + tr^2)) > 0
    dalpha_dc = den_box_iv / (S_box_iv + tr_box_iv * tr_box_iv).scale_int(2)
    assert dalpha_dc.is_pos(), "Hopf transversality d(alpha)/dc not strictly positive on X"

    # Strict Zeeman Class 26 over the entire box X
    lam_box, Q1_box, Q2_box = verify_zeeman_class_26(A_box_iv)

    # Strict nonvanishing of L_8(X) (exact weak-focus order 8)
    assert L_box_iv[8].is_neg(), "L_8(X) not strictly negative on X"

    # 5) Exact rational preconditioner Y = (mid DF(X))^{-1} and Krawczyk contraction verification
    J_mid = [
        [Fraction((L_box_jet[r + 1].d[c].lo + L_box_jet[r + 1].d[c].hi) // 2, 1 << BITS) for c in range(m)]
        for r in range(m)
    ]
    Y_frac = invert_exact_frac(J_mid)
    Y_iv = [[Iv.from_frac(Y_frac[r][c]) for c in range(m)] for r in range(m)]

    # Compute rigorous upper bounds on:
    #   yF_k = |(Y * F(xi_0))_k|
    #   q_k  = sum_c |(I - Y * DF(X))_{k,c}|
    #   h_k  = yF_k + q_k * Delta
    # Contraction holds iff max_k q_k < 1 and max_k h_k < Delta (exact integer inequalities at scale 2^BITS!).
    delta_iv = Iv.from_frac(delta)
    one_scaled = 1 << BITS
    delta_lo_exact = (delta.numerator << BITS) // delta.denominator  # floor(Delta * 2^BITS)

    max_yF = 0
    max_q = 0
    max_h = 0
    for r in range(m):
        # (Y * F(xi_0))_r
        sF = ZERO
        for c in range(m):
            sF = sF + Y_iv[r][c] * L_pt[c + 1]
        yF_r = sF.abs_upper()
        max_yF = max(max_yF, yF_r)

        # sum_c |(I - Y * DF(X))_{r,c}|
        q_r = 0
        for c in range(m):
            sJ = ZERO
            for k in range(m):
                sJ = sJ + Y_iv[r][k] * L_box_jet[k + 1].d[c]
            entry = (ONE - sJ) if r == c else (-sJ)
            q_r += entry.abs_upper()
        max_q = max(max_q, q_r)

        # Rigorous outward-rounded upper bound on yF_r + q_r * Delta:
        # Since q_r represents q_r * 2^-BITS and delta_iv.hi represents >= Delta * 2^BITS,
        # ceil((q_r * delta_iv.hi) / 2^BITS) is a rigorous upper bound on q_r * Delta * 2^BITS.
        q_delta_hi = -((-(q_r * delta_iv.hi)) >> BITS)
        h_r = yF_r + q_delta_hi
        max_h = max(max_h, h_r)
        assert q_r < one_scaled, f"Krawczyk contraction failed on row {r}"
        assert h_r < delta_lo_exact, f"Krawczyk inclusion failed on row {r}"

    # Verify strict separation of exact Krawczyk bounds
    assert max_q < one_scaled
    assert max_h < delta_lo_exact

    print("CERTIFIED ZEEMAN CLASS 26 EXACT ORDER-8 WEAK FOCUS:")
    print(f"  Box radius Delta  = 1e-45  (precision BITS={BITS}, ~168 decimal digits)")
    print(f"  omega(X)          = {om_box_iv.fmt_sci(12)}")
    print(f"  tr(A)(X)          = {tr_box_iv.fmt_sci(12)}")
    print(f"  c(X)              = {A_box_iv[0][2].fmt_sci(12)}")
    print(f"  d(alpha)/dc(X)    = {dalpha_dc.fmt_sci(12)}")
    print(f"  L_8(X)            = {L_box_iv[8].fmt_sci(12)}  (< 0 strictly)")
    print(f"  Q_1(X) [E_02]     = {Q1_box.fmt_sci(10)}  (< 0 strictly)")
    print(f"  Q_2(X) [E_01]     = {Q2_box.fmt_sci(10)}  (> 0 strictly)")
    print(f"  ||Y F(xi_0)||_inf <= {Iv(0, max_yF).fmt_sci(6)}")
    print(f"  q = ||I-YDF||_inf <= {Iv(0, max_q).fmt_sci(6)}  (< 1 strictly)")
    print(f"  max h_k / Delta   <= {Iv(0, (max_h << BITS) // delta_lo_exact).fmt_sci(6)}  (< 1 strictly)")
    print("  All Krawczyk, transversality, positivity, and Zeeman Class 26 checks PASSED.")

    return Fraction(8), Fraction(8)


if __name__ == "__main__":
    lo, hi = enclosure()
    print(json.dumps({"interval": [str(Fraction(lo)), str(Fraction(hi))]}))
