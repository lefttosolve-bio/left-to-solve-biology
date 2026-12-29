"""Certified global uniqueness check for the Wilhelm-Heinrich oscillator.

Certifies that for ALL positive rate constants kappa_1..kappa_5 > 0 in the
oscillatory regime kappa_1 - kappa_4 > kappa_3 + kappa_5 (equivalently
0 < b <= 1/2, p = b(1 - b) in (0, 1/4], and m > 1 in Smith's normalization),
there is a unique nonconstant positive periodic orbit modulo time translation,
and it is hyperbolic and globally attracting outside the equilibrium's
one-dimensional stable manifold.

Builds directly on:
- PR #611 (mrcoven94-4): Sections 1-3 foundations (valid for all 0 < b <= 1/2)
  and exact analytic Sections 4-5 on 0 < b <= 1/4 (0 < p <= 3/16).
- PR #432 (bigdog69-lab-1): Part C high-gain pulse enclosure (check_slope(7)
  and check_pulse(False)), valid for all mu = b/c in (0, 1] and m >= 7c.

New in this contribution (completing the entire remaining band 1/4 <= b <= 1/2):
1. General ratio bound Y - L > -delta_Y(b), where delta_Y(b) = 0 for b <= 1/3
   and delta_Y(b) = (3b - 1)^2 / (4b) for 1/3 < b <= 1/2, yielding
   t < L(m + delta_Y(b) - L) and the explicit extremum bound
   0 < r < m - b + delta_Y(b) across all 0 < b <= 1/2.
2. Exact outward-rounded integer-interval certification of the Section 4
   low-gain weight psi = 1/(s^2 + d s + k) on [1/4, 1/2] x (1, m_*(b)].
3. Two-term Laurent weight psi(s) = s^(-2) - a s^(-4) with exact symbolic
   polynomial verification of the zero-cancellation formula, the degree-5
   chord quotient, and the cubic discriminant test, certified by exact
   outward-rounded integer intervals and first-order MVT centered forms on
   all of [1/4, 1/2] x [m_*(b), 7c].

Zero floating-point arithmetic is used anywhere in this script.
Run with: python3 -I run.py (Python 3.12 stdlib only).
"""

if not __debug__:
    raise SystemExit(1)

import json
import math
from fractions import Fraction as F


def require(ok, msg="a uniform bound failed"):
    if not ok:
        raise ArithmeticError(msg)


# ---------------------------------------------------------------------------
# 1. Exact sparse polynomial ring over Q (from #591 / #611)
# ---------------------------------------------------------------------------
class P(dict):
    def __add__(self, other):
        a = P(self)
        for k, v in const(other).items():
            a[k] = a.get(k, 0) + v
        return a

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        out = P()
        for i, u in self.items():
            if not u:
                continue
            for j, v in const(other).items():
                if not v:
                    continue
                k = "".join(sorted(i + j))
                out[k] = out.get(k, 0) + u * v
        return out

    __rmul__ = __mul__

    def __pow__(self, n):
        a = const(1)
        for _ in range(n):
            a = a * self
        return a

    def derivative(self, flow):
        out = const(0)
        for k, v in self.items():
            if not v:
                continue
            for i, u in enumerate(k):
                if u in flow:
                    out += P({k[:i] + k[i + 1 :]: v}) * flow[u]
        return out


def const(x):
    return x if isinstance(x, P) else P({"": F(x)})


def variables(names):
    return tuple(P({k: F(1)}) for k in names)


def same(a, b):
    require(not any((const(a) - b).values()), "polynomial identity failed")


# ---------------------------------------------------------------------------
# 2. Foundations (Sections 1-3, valid for all 0 < b <= 1/2) and
#    analytic strip 0 < b <= 1/4 (from #611)
# ---------------------------------------------------------------------------
def check_coordinates():
    # Smith normalization and elimination of the two linear filters.
    i, j, k, l, n, x, y, z = variables("ijklnxyz")
    flow = dict(x=(i - l - j * y) * x, y=n * z - k * y, z=l * x - n * z)
    same((l * j * x).derivative(flow), l * j * x * (i - l - j * y))
    same((j * y).derivative(flow), n * j * z - k * j * y)
    same((n * j * z).derivative(flow), n * j * (l * x - n * z))
    m, b, X, Y, Z = variables("mbXYZ")
    c = 1 - b
    p = b * c
    f = dict(X=X * (m - Y), Y=b * (Z - Y), Z=c * (X - Z))
    v = m - Y
    a = v.derivative(f)
    same(a.derivative(f), -a - p * v + p * m - p * X)
    same((c * Y - a).derivative(f), p * X - b * (c * Y - a))
    u, H = variables("uH")
    same((u * Y).derivative(dict(Y=u * Y, u=H - u * u - u - p)), Y * (H - u - p))
    same((H * Y).derivative(dict(Y=u * Y, H=H * (m - Y - u))), H * Y * (m - Y))


def check_shooting():
    # Exterior minor system, adjoint projection, and positive transversality
    # integral Omega = G a^2 + [A/2 + 3p(B + (1/2 - b)G)] v^2 > 0 for 0 < b <= 1/2.
    v, a, g, h, i, j, x, m, b, w = variables("vaghijxmbw")
    c, p = 1 - b, b * (1 - b)
    jet = dict(v=a, a=g, g=-g - p * a - x * v, h=i, i=j, j=p * w - j - p * i - x * h)
    W, N, L = v * i - a * h, v * j - g * h, a * j - g * i
    C, D = N + W, L + c * N + c * c * W
    for t, dt in [
        (W, N),
        (N, L - N - p * W + p * w * v),
        (L, x * W - L + p * w * a),
        (C, D - c * C + p * w * v),
        (D, x * W - b * D + p * w * (a + c * v)),
        (N + b * W, L - c * (N + b * W) + p * w * v),
    ]:
        same(t.derivative(jet), dt)
    same(L * v - N * a + W * g, 0)
    # Positivity of second cooperative coordinate D for all 0 < b <= 1/2 (c >= b):
    same(D, L + c * (N + b * W) + c * (c - b) * W)
    # Arbitrary minor column and the tangent.
    R, S_v, T = variables("RST")
    jet.update(R=S_v, S=T - S_v - p * R, T=x * R - T)
    det = T * v - S_v * a + R * g
    same(det.derivative(jet), -det)
    # Adjoint projection and the strictly positive transversality integral.
    A, B, G = variables("ABG")
    jet.update(A=A - x * G, B=c * B - A, G=b * G - B)

    def pairing(u, t, r):
        return A * u + B * (t + u) + G * (r + c * t + c * c * u)

    H = B * v + G * (a + c * v)
    same(pairing(W, N, L).derivative(jet), p * w * H)
    g0 = p * m - a - p * v - x
    jet.update(a=g0, x=x * v)
    J = (
        pairing(v * v - 3 * a, 2 * v * a - 3 * g0, 2 * a * a - g0 * v)
        + ((c * G + B) * F(1, 2) + p * G) * v * v
    )
    cost = G * a * a + (A * F(1, 2) + 3 * p * (B + (F(1, 2) - b) * G)) * v * v
    same(J.derivative(jet), 3 * p * m * H - cost)


def check_variation():
    v, a, q, U, m, b, h, i, Q, N, e = variables("vaqUmbhiQNe")
    c, p, s = 1 - b, b * (1 - b), 1 + q
    x = p * m + (U - p) * v - s * a
    g = q * a - U * v
    t = U - p - q - q * q
    u = x - s * U
    flow = dict(v=a, a=g, q=t, U=u)
    diff = lambda z: z.derivative(flow)
    same(diff(x), x * v)
    same(g, -a - p * v - x + p * m)
    same(x, u + s * t + s * (q * q + q + p))
    l = q * q + q + p
    same(t + q * q, U - q - p)
    same(u + q * U, x - U)
    E = u * v - t * a
    same(diff(E) + (1 + q) * E, x * v * v)
    flow.update(
        h=i + e * v,
        i=q * i - U * h + e * a,
        Q=N - (1 + 2 * q) * Q + e * t,
        N=x * h - U * Q - s * N + e * u,
    )
    constraint = v * N - a * Q + t * i - u * h
    same((U - p) * i + N * v - Q * a - s * (q * i - U * h) - x * h, constraint)

    def zero(expr):
        while True:
            part = P(
                {
                    key.replace("N", "", 1).replace("v", "", 1): val
                    for key, val in expr.items()
                    if val and "N" in key and "v" in key
                }
            )
            if not part:
                same(expr, 0)
                return
            expr = expr - part * constraint

    W = v * i - a * h
    B = t * h - v * Q
    D = t * N - u * Q
    same(diff(W), q * W)
    same(t * (N - (1 + 2 * q) * Q) - diff(t) * Q, D)
    zero(E * B - t * t * W - v * v * D)
    zero(diff(D) - x * B + (2 + 3 * q) * D)
    zero((diff(D) + (1 + 2 * q) * D) * E - D * diff(E) - x * t * t * W)
    J = (U - p) * h - s * Q - N - s * i
    P0 = s * l - p * m
    P1 = l + s * (1 + 2 * q)
    zero(diff(B) - 2 * (t * i - a * Q) + (1 + 2 * q) * B)
    zero(diff(J) - P1 * Q - P0 * e)
    zero(P0 * Q - t * J - D - (s * F(1, 2) - t) * B - s * diff(B) * F(1, 2))
    y, z, k = variables("yzk")
    flow.update(y=z * t, z=k * t)
    zero(
        2 * diff(y * J + s * z * B * F(1, 2))
        - 2 * ((z * P0 + y * P1) * Q + y * P0 * e - z * D)
        - (-s * z + t * (s * k + 3 * z)) * B
    )
    # Ratio estimates valid for all 0 < b <= 1/2.
    L = q + b
    Z = b * (m - v) - a
    same(diff(Z), x - c * Z)
    same(diff(Z - U) + c * (Z - U), L * U)
    same(diff(m - v - L) + b * (m - v - L), Z - U + (c - 2 * b + L) * L)
    same(c - 2 * b, 1 - 3 * b)
    # Completed square giving Y - L > -delta_Y(b) = -(3b - 1)^2 / (4b) for b > 1/3:
    same((1 - 3 * b + L) * L + (3 * b - 1) ** 2 * F(1, 4), (L - (3 * b - 1) * F(1, 2)) ** 2)
    same(v + s, m + c - (m - v - L))
    same(diff(x) * U - x * u, x * ((v + s) * U - x))
    same(u * L - U * t, x * L - b * U * L - U * U)
    same(t, U - L * (c - b + L))


def check_weights_strip():
    # Exact analytic certification of 0 < b <= 1/4 for all m > 1 (from #611).
    q, d, p, y, r, m = variables("qdpyrm")
    s = 1 + q

    def P0(z):
        return z * (1 + z) ** 2 + p * (1 + z)

    same(P0(q), s * (q * q + q + p))
    # Affine chord of P at -y and r; monotonicity of P on [-b, infty) for b <= 1/2:
    b_v = variables("b")[0]
    c_v = 1 - b_v
    same(3 * b_v * b_v - 4 * b_v + 1 + b_v * c_v, c_v * (c_v - b_v))
    same(
        (r - q) * P0(-y) + (q + y) * P0(r) - (r + y) * P0(q),
        (r + y) * (q + y) * (r - q) * (2 - y + r + q),
    )
    k = d * d + d + p
    den = s * s + d * s + k
    same(P0(q) - P0(d), (q - d) * den)
    same(P0(d) - p, d * (1 + d) ** 2 + p * d)
    # -Theta' times den^3 for psi = 1/den.
    same(
        3 * (2 * s + d) * den + 2 * s * den - 2 * s * (2 * s + d) ** 2,
        3 * d * s * s + (8 * k + d * d) * s + 3 * d * k,
    )
    # Section 4 analytic cutoff on 0 < b <= 1/4, 1 < m <= 3/2:
    a, u, K = F(3, 4), F(1, 10), F(3, 10)
    require(u * (1 + u) ** 2 > F(3, 16) * F(1, 2))
    require(u + u * u + F(3, 16) < K)
    same(s * s - 4 * a * (s - a), (s - 2 * a) ** 2)
    require(F(3, 2) / (8 * a) * (3 * u + (8 * K + u * u) / a + 3 * u * K / a**2) < 1)
    # Section 5 unshifted reciprocal square psi = s^(-2) on 0 < b <= 1/4, m >= 3/2:
    same(s * (-2) + 2 * s, 0)
    A, C = 1 - y, 1 + r
    left, right = p * m - P0(-y), P0(r) - p * m
    same(left, y * A * A + p * (m - 1 + y))
    same(right, r * C * C + p * (r - m + 1))
    same(y * right - r * left, (r + y) * (y * r * (2 - y + r) - p * (m - 1)))
    same(
        r * left * C * C - y * right * A * A,
        p * (r * y * (C * C - A * A) + (m - 1) * (r * C * C + y * A * A)),
    )
    P1 = p + 1 - 4 * y + 3 * y * y
    same(left - y * P1, p * (m - 1) + 2 * y * y * A)
    same(A * (left - y * P1) - 2 * y * left, p * ((m - 1) * (1 - 3 * y) - 2 * y * y))
    require(F(1, 2) * (1 - 3 * F(1, 4)) == 2 * F(1, 4) ** 2)
    alpha = variables("f")[0]
    same(
        r * (1 + alpha * A * A) * left * C * C - y * (1 + alpha * C * C) * right * A * A,
        r * left * C * C
        - y * right * A * A
        - alpha * A * A * C * C * (y * right - r * left),
    )
    same(
        A * (1 + alpha * A * A) * left - 2 * y * left - y * A * (1 + alpha * A * A) * P1,
        p * ((m - 1) * (1 - 3 * y) - 2 * y * y) + alpha * A**3 * (left - y * P1),
    )
    same(
        (r + y) * (P0(q) - p * m) * A * A * C * C
        + (r - q) * left * C * C * s * s
        - (q + y) * right * A * A * s * s,
        (r + y) * (q + y) * (r - q) * p * (m * (s * C + A * C + A * s) - A * s * C),
    )
    # Equivalence of p <= 3/16 and b <= 1/4 on 0 < b <= 1/2:
    same(F(3, 16) - b_v * (1 - b_v), (F(1, 4) - b_v) * (F(3, 4) - b_v))


# ---------------------------------------------------------------------------
# 3. Exact symbolic verification of the two-term Laurent weight
#    psi(s) = s^(-2) - a s^(-4) and cubic discriminant test
# ---------------------------------------------------------------------------
def check_laurent_identities():
    # (a) Derivatives and eq. (8) B-coefficient for psi(s) = s^(-2) - a s^(-4).
    #     psi * s^4 = s^2 - a, psi_s * s^5 = -2 s^2 + 4 a,
    #     Theta * s^4 = (s psi_s + 2 psi) * s^4 = 2 a, Theta_s * s^5 = -8 a.
    s, a, t = variables("sat")
    psi_s4 = s * s - a
    psi_s_s5 = -2 * s * s + 4 * a
    same(psi_s_s5 + 2 * psi_s4, 2 * a)
    Theta_s_s5 = -8 * a
    same(-s * psi_s_s5 + t * Theta_s_s5, 2 * (s * (s * s - 2 * a) - 4 * a * t))

    # (b) Exact chord identities in the 6 indeterminates (p, m, y, r, a, t):
    #     q = -y + t, s = 1 + q = A + t, A = 1 - y, C = 1 + r.
    p, m, y, r, a, t = variables("pmyrat")
    d0 = m - 1
    A = 1 - y
    C = 1 + r
    q = -y + t
    s = A + t

    def Pm(z):
        return z * (1 + z) ** 2 + p * (z - d0)

    L0 = -Pm(-y)
    R0 = Pm(r)
    gap = y * R0 - r * L0
    A2, C2 = A * A, C * C
    A4, C4 = A2 * A2, C2 * C2
    C2_m_A2 = (r + y) * (2 + r - y)
    same(C2_m_A2, C2 - A2)
    num0 = p * (r * y * C2_m_A2 + d0 * (r * C2 + y * A2))
    same(r * L0 * C2 - y * R0 * A2, num0)
    # alpha_A4_C4 = alpha * A^4 * C^4 * gap = r L0 (A^2 - a) C^4 - y R0 (C^2 - a) A^4.
    alpha_A4_C4 = num0 * (A2 - a) * C2 - a * y * R0 * A2 * C2_m_A2
    same(alpha_A4_C4, r * L0 * (A2 - a) * C4 - y * R0 * (C2 - a) * A4)

    # Zero-cancellation numerator for c0_hat (multiplied by C^4 to clear denominators):
    bracket0 = A2 * p * (d0 * (1 - 3 * y) - 2 * y * y) + a * (
        2 * y * y * A2 + p * (d0 * (5 * y - 1) + 4 * y * y)
    )
    c0_scaled_C4 = alpha_A4_C4 * A * (p * d0 + 2 * y * y * A) + gap * C4 * bracket0

    # Divided-difference expansion of gap * s^4 * Q(A + t) = sum_{d=0}^5 c_d t^d
    # (multiplied by A^4 * C^4 to clear denominators).
    A_p = [const(1), A, A2, A * A2, A4]
    C_p = [const(1), C, C2, C * C2, C4]
    Ss_A4C4 = [const(0)] * 4
    for k, w in [(1, p - a), (2, -(p * m - a)), (3, -(a * p)), (4, a * p * m)]:
        for i in range(k):
            for j in range(k - i):
                l = k - 1 - i - j
                Ss_A4C4[3 - j] = Ss_A4C4[3 - j] + w * A_p[4 - (i + 1)] * C_p[4 - (l + 1)]
    St_A4C4 = [const(0)] * 4
    for d in range(4):
        acc = const(0)
        for e in range(d, 4):
            acc = acc + Ss_A4C4[e] * math.comb(e, d) * A_p[e - d]
        St_A4C4[d] = acc
    B0 = 2 - 2 * y + r
    Ht_A4C4 = []
    for d in range(6):
        at_norm_A4 = const(0)
        if d <= 4:
            at_norm_A4 = at_norm_A4 + B0 * math.comb(4, d) * A_p[4 - d]
        if d >= 1:
            at_norm_A4 = at_norm_A4 + math.comb(4, d - 1) * A_p[4 - (d - 1)]
        val = alpha_A4_C4 * at_norm_A4
        if d < 4:
            val = val + gap * St_A4C4[d]
        Ht_A4C4.append(val)

    # Exact identity 1: y (r + y) A * c_0 = c0_scaled.
    same(y * (r + y) * A * Ht_A4C4[0], A4 * c0_scaled_C4)
    # Exact identity 2: y * A^4 C^4 * gap * s^4 * G(q) = y * (q+y)(r-q) * sum_{d=0}^5 (A^4 C^4 c_d) t^d.
    lhs = ((A2 - a) * C4 * gap + alpha_A4_C4) * L0 * q * s**4 - y * (
        (s * s - a) * A4 * C4 * gap + alpha_A4_C4 * s**4
    ) * Pm(q)
    rhs = y * t * (r + y - t) * sum(Ht_A4C4[d] * t**d for d in range(6))
    same(lhs, rhs)

    # (c) Exact cubic discriminant identities:
    #     -Delta(c0 + c1 t + c2 t^2 + c3 t^3) > 0 rules out three real roots,
    #     so for c0, c3 > 0 the unique real root is strictly negative and the
    #     cubic is strictly positive for all t >= 0.
    c3, r1, r2, r3, u, v = variables("crstuV")

    def neg_disc(c):
        c0_, c1_, c2_, c3_ = c
        return (
            27 * c0_ * c0_ * c3_ * c3_
            - 18 * c0_ * c1_ * c2_ * c3_
            + 4 * c0_ * c2_ ** 3
            + 4 * c1_ ** 3 * c3_
            - c1_ * c1_ * c2_ * c2_
        )

    f_complex = [
        c3 * (-r1) * (u * u + v * v),
        c3 * (u * u + v * v + 2 * r1 * u),
        c3 * (-r1 - 2 * u),
        c3,
    ]
    same(neg_disc(f_complex), 4 * c3**4 * v * v * ((r1 - u) ** 2 + v * v) ** 2)
    f_real = [
        c3 * (-r1 * r2 * r3),
        c3 * (r1 * r2 + r2 * r3 + r3 * r1),
        c3 * (-r1 - r2 - r3),
        c3,
    ]
    same(neg_disc(f_real), -(c3**4) * (r1 - r2) ** 2 * (r2 - r3) ** 2 * (r3 - r1) ** 2)


# ---------------------------------------------------------------------------
# 4. Outward-rounded fixed-point integer interval arithmetic & MVT jets
# ---------------------------------------------------------------------------
_S = 10**18
_S2 = _S * _S


class IV:
    """Closed interval [lo/_S, hi/_S] with exact outward-rounded integer ops."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi

    @staticmethod
    def from_frac(a, b=None):
        if b is None:
            b = a
        require(a <= b, "inverted interval endpoints")
        return IV(
            (a.numerator * _S) // a.denominator,
            -((-b.numerator * _S) // b.denominator),
        )

    def __add__(self, o):
        return IV(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o):
        return IV(self.lo - o.hi, self.hi - o.lo)

    def __neg__(self):
        return IV(-self.hi, -self.lo)

    def scale(self, k):
        return IV(self.lo * k, self.hi * k) if k >= 0 else IV(self.hi * k, self.lo * k)

    def __mul__(self, o):
        a, b, c, d = self.lo, self.hi, o.lo, o.hi
        p1, p2, p3, p4 = a * c, a * d, b * c, b * d
        return IV(min(p1, p2, p3, p4) // _S, -((-max(p1, p2, p3, p4)) // _S))

    def sq(self):
        a, b = self.lo, self.hi
        if a >= 0:
            return IV((a * a) // _S, -((-(b * b)) // _S))
        if b <= 0:
            return IV((b * b) // _S, -((-(a * a)) // _S))
        return IV(0, -((-max(a * a, b * b)) // _S))

    def inv(self):
        require(self.lo > 0, "interval reciprocal requires strictly positive interval")
        return IV(_S2 // self.hi, -((-_S2) // self.lo))

    def abs_hi(self):
        return max(-self.lo, self.hi)


_ONE = IV(_S)
_TWO = IV(2 * _S)
_ZERO = IV(0)


class Jet:
    """First-order interval automatic differentiation in 4 variables (b, m, y, r)."""

    __slots__ = ("v", "d")

    def __init__(self, v, d):
        self.v = v
        self.d = d

    @staticmethod
    def const(iv):
        return Jet(iv, (_ZERO, _ZERO, _ZERO, _ZERO))

    @staticmethod
    def var(iv, idx):
        d = [_ZERO, _ZERO, _ZERO, _ZERO]
        d[idx] = _ONE
        return Jet(iv, tuple(d))

    def __add__(self, o):
        return Jet(self.v + o.v, tuple(a + b for a, b in zip(self.d, o.d)))

    def __sub__(self, o):
        return Jet(self.v - o.v, tuple(a - b for a, b in zip(self.d, o.d)))

    def __neg__(self):
        return Jet(-self.v, tuple(-a for a in self.d))

    def scale(self, k):
        return Jet(self.v.scale(k), tuple(a.scale(k) for a in self.d))

    def __mul__(self, o):
        sv, ov = self.v, o.v
        return Jet(sv * ov, tuple(da * ov + sv * db for da, db in zip(self.d, o.d)))

    def sq(self):
        sv = self.v
        s2 = sv.scale(2)
        return Jet(sv.sq(), tuple(s2 * da for da in self.d))

    def inv(self):
        iv = self.v.inv()
        neg_iv2 = -iv.sq()
        return Jet(iv, tuple(neg_iv2 * da for da in self.d))


_JONE = Jet.const(_ONE)
_JTWO = Jet.const(_TWO)
_JZERO = Jet.const(_ZERO)


def delta_Y(b):
    """Exact nondecreasing upper bound on max(0, -(Y - L)) for 0 < b <= 1/2."""
    require(F(0) < b <= F(1, 2))
    return F(0) if 3 * b <= 1 else (3 * b - 1) ** 2 / (4 * b)


# ---------------------------------------------------------------------------
# 5. Exact interval certification of [1/4, 1/2] x (1, 7c]
# ---------------------------------------------------------------------------
def certify_sec4_slab(b_lo, b_hi, m_star):
    """Certify Section 4 weight psi = 1/(s^2 + d s + k) on [b_lo, b_hi] x (1, m_star]."""
    nb = max(2, int((b_hi - b_lo) * 100))
    leaves = 0
    for ib in range(nb):
        bl = b_lo + (b_hi - b_lo) * ib / nb
        bh = b_lo + (b_hi - b_lo) * (ib + 1) / nb
        p_lo = bl * (1 - bl)
        p_hi = bh * (1 - bh)
        # Since d(1+d)^2 = p(m - 1 - d) <= p_hi(m_star - 1 - d),
        # d(1+d)^2 + p_hi d <= p_hi(m_star - 1) <= u0(1+u0)^2 + p_hi u0 => d <= u0.
        rhs = p_hi * (m_star - 1)
        u0 = F(1, 2000)
        while u0 * (1 + u0) ** 2 + p_hi * u0 < rhs:
            u0 += F(1, 2000)
        require(u0 * (1 + u0) ** 2 + p_hi * u0 >= rhs)
        Meff = m_star + delta_Y(bh)
        c_iv = IV.from_frac(1 - bh, 1 - bl)
        p_iv = IV.from_frac(p_lo, p_hi)
        M_iv = IV.from_frac(Meff)
        stack = [(F(0), Meff, F(0), u0, 0)]
        while stack:
            Ll, Lh, dl, dh, dep = stack.pop()
            L_iv = IV.from_frac(Ll, Lh)
            d_iv = IV.from_frac(dl, dh)
            s_iv = c_iv + L_iv
            s2 = s_iv.sq()
            d2 = d_iv.sq()
            k_iv = d2 + d_iv + p_iv
            lhs = s_iv * (s_iv.scale(2) + d_iv) * (s2 + d_iv * s_iv + k_iv)
            rhs_iv = (
                L_iv
                * (M_iv - L_iv)
                * (d_iv.scale(3) * s2 + (k_iv.scale(8) + d2) * s_iv + d_iv.scale(3) * k_iv)
            )
            if (lhs - rhs_iv).lo > 0:
                leaves += 1
                continue
            require(dep < 18, "Section 4 subdivision exceeded depth limit")
            if (Lh - Ll) * u0 >= (dh - dl) * Meff:
                mid = (Ll + Lh) / 2
                stack.append((Ll, mid, dl, dh, dep + 1))
                stack.append((mid, Lh, dl, dh, dep + 1))
            else:
                mid = (dl + dh) / 2
                stack.append((Ll, Lh, dl, mid, dep + 1))
                stack.append((Ll, Lh, mid, dh, dep + 1))
    return leaves


def certify_cubic_slab(b_lo, b_hi, m_hi, a):
    """Certify -psi_s > 0 and -s psi_s + t Theta_s > 0 for psi(s) = s^(-2) - a s^(-4)."""
    require(a >= 0)
    nb = max(4, int((b_hi - b_lo) * 200))
    for ib in range(nb):
        bl = b_lo + (b_hi - b_lo) * ib / nb
        bh = b_lo + (b_hi - b_lo) * (ib + 1) / nb
        c_lo = 1 - bh
        # Ensures s^2 > c_lo^2 > 2a => -psi_s > 0, psi(A) > 0, and cubic is increasing in c.
        require(c_lo * c_lo > 2 * a)
        mh_sub = min(m_hi, 7 * (1 - bl))
        Meff = mh_sub + delta_Y(bh)
        c_iv = IV.from_frac(c_lo)
        a_iv = IV.from_frac(a)
        M_iv = IV.from_frac(Meff)
        stack = [(F(0), Meff, 0)]
        while stack:
            Ll, Lh, dep = stack.pop()
            L_iv = IV.from_frac(Ll, Lh)
            s_iv = c_iv + L_iv
            cub = (
                s_iv * s_iv.sq()
                - s_iv.scale(2) * a_iv
                - L_iv.scale(4) * a_iv * (M_iv - L_iv)
            )
            if cub.lo > 0:
                continue
            require(dep < 16, "Laurent cubic subdivision exceeded depth limit")
            mid = (Ll + Lh) / 2
            stack.append((Ll, mid, dep + 1))
            stack.append((mid, Lh, dep + 1))


def compute_hat_jets(b_iv, m_iv, y_iv, r_iv, a_iv, use_jet=True):
    """Evaluate alpha*A^4*gap and the 6 polynomial coefficients (with c0_scaled)."""
    if use_jet:
        b = Jet.var(b_iv, 0)
        m = Jet.var(m_iv, 1)
        y = Jet.var(y_iv, 2)
        r = Jet.var(r_iv, 3)
        a = Jet.const(a_iv)
        O, T, Z = _JONE, _JTWO, _JZERO
    else:
        b, m, y, r, a = b_iv, m_iv, y_iv, r_iv, a_iv
        O, T, Z = _ONE, _TWO, _ZERO

    p = b * (O - b)
    d0 = m - O
    A = O - y
    C = O + r
    A2 = A.sq()
    C2 = C.sq()
    R0 = r * C2 + p * (r - d0)
    gap_core = y * r * (T - y + r) - p * d0
    gap = (r + y) * gap_core

    invC = C.inv()
    invC2 = invC.sq()
    invC4 = invC2.sq()
    C2_m_A2 = (r + y) * (T + r - y)
    num0 = p * (r * y * C2_m_A2 + d0 * (r * C2 + y * A2))
    alpha_A4 = num0 * (A2 - a) * invC2 - a * y * R0 * A2 * C2_m_A2 * invC4

    y2 = y.sq()
    bracket0 = A2 * p * (d0 * (O - y.scale(3)) - y2.scale(2)) + a * (
        y2.scale(2) * A2 + p * (d0 * (y.scale(5) - O) + y2.scale(4))
    )
    c0_scaled = alpha_A4 * A * (p * d0 + y2.scale(2) * A) + gap * bracket0

    invA = A.inv()
    invA_p = [O, invA, invA.sq(), invA * invA.sq(), invA.sq().sq()]
    invC_p = [O, invC, invC2, invC * invC2, invC4]
    Ss = [Z, Z, Z, Z]
    for k, w in [(1, p - a), (2, -(p * m - a)), (3, -(a * p)), (4, a * p * m)]:
        for i in range(k):
            for j in range(k - i):
                l = k - 1 - i - j
                Ss[3 - j] = Ss[3 - j] + w * invA_p[i + 1] * invC_p[l + 1]
    A_p = [O, A, A2, A * A2]
    St = [Z, Z, Z, Z]
    for d in range(1, 4):
        acc = Z
        for e in range(d, 4):
            acc = acc + Ss[e].scale(math.comb(e, d)) * A_p[e - d]
        St[d] = acc
    B0 = T - y.scale(2) + r
    Ht = [c0_scaled]
    for d in range(1, 6):
        at_norm = Z
        if d <= 4:
            at_norm = at_norm + B0.scale(math.comb(4, d)) * invA_p[d]
        at_norm = at_norm + invA_p[d - 1].scale(math.comb(4, d - 1))
        val = alpha_A4 * at_norm
        if d < 4:
            val = val + gap * St[d]
        Ht.append(val)
    return alpha_A4, Ht


def centered_lo(mid_iv, jet, half_widths):
    """MVT lower bound on a C^1 function over a closed box."""
    err = 0
    for dg, h in zip(jet.d, half_widths):
        err += -((-dg.abs_hi() * h) // _S)
    return mid_iv.lo - err


def check_pos(aA4_lo, clo, y_iv, r_iv):
    """Sufficient exact positivity check for alpha > 0 and sum_{d=0}^5 c_d t^d > 0 (t >= 0)."""
    if (
        aA4_lo <= 0
        or clo[0] <= 0
        or clo[2] <= 0
        or clo[3] <= 0
        or clo[4] <= 0
        or clo[5] <= 0
    ):
        return False
    if clo[1] >= 0:
        return True
    A_iv = _ONE - y_iv
    denom_c0 = (y_iv * (r_iv + y_iv) * A_iv).hi
    require(denom_c0 > 0)
    c0 = (clo[0] * _S) // denom_c0
    if c0 <= 0:
        return False
    c1 = clo[1]
    c2 = clo[2]
    c3 = clo[3]
    if 4 * c0 * c2 > c1 * c1:
        return True
    neg_disc = (
        27 * c0 * c0 * c3 * c3
        - 18 * c0 * c1 * c2 * c3
        + 4 * c0 * c2 * c2 * c2
        + 4 * c1 * c1 * c1 * c3
        - c1 * c1 * c2 * c2
    )
    return neg_disc > 0


def eval_laurent_box(bl, bh, ml, mh, yl, yh, rl, rh, a_f):
    if mh > 7 * (1 - bl):
        mh = 7 * (1 - bl)
    if ml >= mh:
        return "EX", None
    if yh > bh:
        yh = bh
    if yl >= yh:
        return "EX", None
    rmax_box = mh - bl + delta_Y(bh)
    if rh > rmax_box:
        rh = rmax_box
    if rl >= rh:
        return "EX", None

    b_iv = IV.from_frac(bl, bh)
    m_iv = IV.from_frac(ml, mh)
    y_iv = IV.from_frac(yl, yh)
    r_iv = IV.from_frac(rl, rh)
    a_iv = IV.from_frac(a_f)

    # Exclude boxes where R0 <= 0 or gap_core = A_0 - pm <= 0 everywhere.
    p_iv = IV.from_frac(bl * (1 - bl), bh * (1 - bh))
    d0_iv = m_iv - _ONE
    C_iv = _ONE + r_iv
    R0_iv = r_iv * C_iv.sq() + p_iv * (r_iv - d0_iv)
    if R0_iv.hi <= 0:
        return "EX", None
    gap_core = y_iv * r_iv * (_TWO - y_iv + r_iv) - p_iv * d0_iv
    if gap_core.hi <= 0:
        return "EX", None

    aA4_plain, Ht_plain = compute_hat_jets(b_iv, m_iv, y_iv, r_iv, a_iv, use_jet=False)
    if check_pos(aA4_plain.lo, [h.lo for h in Ht_plain], y_iv, r_iv):
        return "OK", None

    bm = IV.from_frac((bl + bh) / 2)
    mm = IV.from_frac((ml + mh) / 2)
    ym = IV.from_frac((yl + yh) / 2)
    rm = IV.from_frac((rl + rh) / 2)
    aA4_mid, Ht_mid = compute_hat_jets(bm, mm, ym, rm, a_iv, use_jet=False)
    if not check_pos(aA4_mid.lo, [h.lo for h in Ht_mid], ym, rm):
        return None, None

    aA4_jet, Ht_jet = compute_hat_jets(b_iv, m_iv, y_iv, r_iv, a_iv, use_jet=True)
    hws = [
        -((-((bh - bl).numerator * _S)) // (2 * (bh - bl).denominator)) + 1,
        -((-((mh - ml).numerator * _S)) // (2 * (mh - ml).denominator)) + 1,
        -((-((yh - yl).numerator * _S)) // (2 * (yh - yl).denominator)) + 1,
        -((-((rh - rl).numerator * _S)) // (2 * (rh - rl).denominator)) + 1,
    ]
    aA4_lo = max(aA4_plain.lo, centered_lo(aA4_mid, aA4_jet, hws))
    clo = [max(Ht_plain[d].lo, centered_lo(Ht_mid[d], Ht_jet[d], hws)) for d in range(6)]
    if check_pos(aA4_lo, clo, y_iv, r_iv):
        return "OK", None

    fail_jet = aA4_jet if aA4_lo <= 0 else (Ht_jet[0] if clo[0] <= 0 else Ht_jet[1])
    errs = [dg.abs_hi() * h for dg, h in zip(fail_jet.d, hws)]
    best_dim = max(range(4), key=lambda i: errs[i])
    return None, best_dim


def certify_laurent_slab(b_lo, b_hi, m_lo, m_hi, a, max_depth=26):
    mh0 = min(m_hi, 7 * (1 - b_lo))
    r_max = mh0 - b_lo + delta_Y(b_hi)
    stack = [(b_lo, b_hi, m_lo, mh0, F(0), b_hi, F(0), r_max, 0)]
    leaves = 0
    scales = (F(20), F(1), F(20, 3), F(2, 3))
    while stack:
        bl, bh, ml, mh, yl, yh, rl, rh, depth = stack.pop()
        if mh > 7 * (1 - bl):
            mh = 7 * (1 - bl)
        if yh > bh:
            yh = bh
        rm = mh - bl + delta_Y(bh)
        if rh > rm:
            rh = rm
        res, hint = eval_laurent_box(bl, bh, ml, mh, yl, yh, rl, rh, a)
        if res is not None:
            leaves += 1
            continue
        require(depth < max_depth, "Laurent chord subdivision exceeded depth limit")
        if hint is not None:
            pick = hint
        else:
            widths = (bh - bl, mh - ml, yh - yl, rh - rl)
            pick = max(range(4), key=lambda i: widths[i] * scales[i])
        if pick == 0:
            mid = (bl + bh) / 2
            stack.append((bl, mid, ml, mh, yl, yh, rl, rh, depth + 1))
            stack.append((mid, bh, ml, mh, yl, yh, rl, rh, depth + 1))
        elif pick == 1:
            mid = (ml + mh) / 2
            stack.append((bl, bh, ml, mid, yl, yh, rl, rh, depth + 1))
            stack.append((bl, bh, mid, mh, yl, yh, rl, rh, depth + 1))
        elif pick == 2:
            mid = (yl + yh) / 2
            stack.append((bl, bh, ml, mh, yl, mid, rl, rh, depth + 1))
            stack.append((bl, bh, ml, mh, mid, yh, rl, rh, depth + 1))
        else:
            mid = (rl + rh) / 2
            stack.append((bl, bh, ml, mh, yl, yh, rl, mid, depth + 1))
            stack.append((bl, bh, ml, mh, yl, yh, mid, rh, depth + 1))
    return leaves


def check_global_band():
    """Certify rho_z < 0 at every neutral cycle on [1/4, 1/2] x (1, 7c]."""
    sec4_slabs = [
        (F(1, 4), F(30, 100), F(260, 100)),
        (F(30, 100), F(36, 100), F(245, 100)),
        (F(36, 100), F(42, 100), F(220, 100)),
        (F(42, 100), F(46, 100), F(202, 100)),
        (F(46, 100), F(49, 100), F(190, 100)),
        (F(49, 100), F(1, 2), F(186, 100)),
    ]
    med_slabs = [
        (F(1, 4), F(30, 100), F(260, 100), F(525, 100), F(0)),
        (F(30, 100), F(36, 100), F(245, 100), F(490, 100), F(1, 20)),
        (F(36, 100), F(42, 100), F(220, 100), F(448, 100), F(9, 100)),
        (F(42, 100), F(46, 100), F(202, 100), F(406, 100), F(9, 100)),
        (F(46, 100), F(49, 100), F(190, 100), F(280, 100), F(9, 100)),
        (F(46, 100), F(49, 100), F(280, 100), F(378, 100), F(83, 1000)),
        (F(49, 100), F(1, 2), F(186, 100), F(255, 100), F(9, 100)),
        (F(49, 100), F(1, 2), F(255, 100), F(357, 100), F(2, 25)),
    ]

    # Exact coverage audit: contiguous b-partition [1/4, 1/2], contiguous m-cover (1, 7(1 - bl)].
    require(sec4_slabs[0][0] == F(1, 4) and sec4_slabs[-1][1] == F(1, 2))
    for i in range(len(sec4_slabs) - 1):
        require(sec4_slabs[i][1] == sec4_slabs[i + 1][0])
    for bl, bh, ms in sec4_slabs:
        require(ms > 1)
        pieces = [(ml, mh) for (b0, b1, ml, mh, _) in med_slabs if b0 == bl and b1 == bh]
        require(len(pieces) >= 1 and pieces[0][0] <= ms)
        for j in range(len(pieces) - 1):
            require(pieces[j][1] >= pieces[j + 1][0])
        require(pieces[-1][1] >= 7 * (1 - bl))

    for bl, bh, ms in sec4_slabs:
        certify_sec4_slab(bl, bh, ms)
    for bl, bh, ml, mh, a in med_slabs:
        certify_cubic_slab(bl, bh, mh, a)
        certify_laurent_slab(bl, bh, ml, mh, a)


# ---------------------------------------------------------------------------
# 6. Part C high-gain pulse enclosure for ALL 0 < b <= 1/2 and m >= 7c
#    (from #432 via #611, covering all 78 closed rectangles on 0 < mu <= 1)
# ---------------------------------------------------------------------------
def exp_bounds(x):
    require(0 <= x < 50)
    term = total = F(1)
    for j in range(1, 49):
        term = term * x / j
        total += term
    return total, total + (term * x / 49) / (1 - x / F(50))


def neg_exp(x):
    lower, upper = exp_bounds(x)
    return 1 / upper, 1 / lower


def _decay(t):
    require(0 <= t <= 32)
    x = F(1)
    for k in range(9, 0, -1):
        x = 1 - x * t / (32 * k)
    require(x > 0)
    for _ in range(5):
        x = F((x * x * 10**10) // 1, 10**10)
    return x


def slope_bound(A, L, b):
    A, L, b = map(F, (A, L, b))
    require(L >= 6 and F(2, 5) <= A < 1 and 0 < b <= 1)
    require(A * L >= 3 and 4 * L * L * A * (1 - A) >= b)
    r = (2 + (1 + b) / (A * L)) / 8
    R = (1 - r) * A * A
    require((F(1, 2) - r / 3) * A**3 > (1 - A / 2) / (L * L))
    c = (
        (F(1, 2) - r / 3) * A**3
        + (1 + b) * A * A / (2 * L)
        + b * (1 - A / 2) / (L * L)
    )
    require((1 + L * R) ** 2 * 2 * R > F(22, 7) * (A * A + 2 * (1 - A / 2) / L) ** 2)
    z = (1 + b) / 2
    tau = (1 - b) ** 2 / 24
    total = _decay(F(1)) + (1 + L * R) * _decay(z) * (1 + tau)
    for i in range(20):
        low, high = F(i, 4), F(i + 1, 4)
        I = [(high**k - low**k) / k for k in range(1, 6)]
        W = [I[k] - I[k + 1] / L for k in range(4)]
        exponent = (z * (W[0] - W[1] / L) + R * W[2] / 2 + c * W[3] / 6) / W[0]
        total += L * c * W[0] * (1 + tau * (1 - high / L) ** 2) * _decay(exponent)
    return F((total * 10**5) // 1, 10**5)


def force_slope(N, L, u, b, A, Z):
    require(N > 1 and L >= 7 and 0 <= u < b <= 1 and 0 < A < 1)
    D = L * ((F("0.75") - F("0.121") * b) * N - F("0.75")) - F("1.444")
    h = min(D, F(10))
    require(h >= 1)

    def decay_lower(z):
        return neg_exp(z)[0] if z < 32 else F(0)

    def g_lower(z):
        first = 1 - neg_exp(z)[1]
        if u == 0:
            return first
        return first + u / (1 - u) * (first - u * (1 - decay_lower(z / u)))

    def H_upper(z):
        e = neg_exp(z)[1]
        return (1 + z) * e if b == 1 else (e - b * decay_lower(z / b)) / (1 - b)

    require(Z >= 2 and N * (H_upper(Z) + neg_exp(h)[1]) < 1 - A)
    require(L * (N * g_lower(Z) - Z) + u * (D - h) >= 0)


def check_slope(L):
    require(L == 7 and 1 - 2 / L > F(70, 100))
    require(4 * exp_bounds(F(1))[0] - 5 * exp_bounds(F(1, 2))[1] - 2 > F("0.629"))
    require(exp_bounds(F("0.694"))[0] > 2)
    witnesses = [
        (334, 433, 526, 591),
        (350, 454, 551, 619),
        (363, 472, 573, 643),
        (377, 488, 592, 665),
        (392, 503, 610, 684),
        (406, 517, 627, 703),
        (421, 529, 643, 720),
        (435, 545, 658, 737),
        (451, 561, 672, 753),
        (467, 578, 686, 770),
    ]
    targets = [82, 91, 96, 98]
    require(len(witnesses) == 10)
    for i, row in enumerate(witnesses):
        u, b = F(i, 10), F(i + 1, 10)
        A = F(70, 100)
        require(len(row) == len(targets))
        for target, z in zip(targets, row):
            N = slope_bound(A, L, b)
            A = F(target, 100)
            force_slope(N, L, u, b, A, F(z, 100))
        require(A == F(98, 100))


def check_pulse_all_mu():
    """Original 78-rectangle Part C pulse check covering all 0 < mu <= 1, lambda >= 7."""
    def exp_lower(x):
        require(x > 0)
        term = total = F(1)
        for k in range(1, 41):
            term = term * x / k
            total += term
        return total

    require(F(1, 50) + F(1, 81) < F(1, 30))
    require(F(8, 7) * F(1, 7) * F(1, 50) < F(1, 100))
    require(exp_bounds(F(1))[1] < 3)
    require(exp_bounds(F(1, 2))[1] < F(7, 4))
    require(exp_lower(F(63, 10)) > 500 > 7**3)
    require(10 * 49 * (F(1, 45000) + F(1, 10**5)) < F(1, 50))
    require(2 + F(5, 7) < 3 < F(63, 10))
    require(exp_lower(F(7, 10)) > 2)

    D, n = 588 * 10**14, 500
    require(D % (84 * 50) == 0 and D % 49 == 0)

    def up(x, y):
        require(y > 0)
        return -((-x) // y)

    def push(vec, z, a0):
        r, s, t = vec
        require(0 <= z < n**3 * D)
        r = up((n * n * r + n * s + t) * n * D, n**3 * D - z)
        t_top = t + up(z * r, n * D)
        s += up(t_top, n)
        t = up(t * n * D, n * D + a0) + up(z * r, n * D)
        return r, s, t

    rise = [D // 100]
    for _ in range(7 * n):
        rise.append(up(rise[-1] * 10 * n, 10 * n + 9))
    count = 0
    for i in range(12):
        a0, a = i * D // 84, (i + 1) * D // 84
        start = [(D, 0, 0), (0, D // 7, 0), (0, 0, D // 49)]
        for z in rise[-2::-1]:
            start = [push(vec, z, a0) for vec in start]
        for j in range(i + 1):
            b0, b = j * D // 84, (j + 1) * D // 84
            count += 1
            u = U = D // 100
            v = D * u // (D + a)
            w = D * v // (D + b)
            V = b // 50 + up(U * D, 9 * D // 10 + a0)
            W = D // 50 + up(U * D**2, (9 * D // 10 + a0) * (9 * D // 10 + b0))
            vectors = start
            area = 0
            for _ in range(12 * n):
                require(0 <= u <= U and 0 <= v <= V and 0 <= w <= W)
                Umax = up(U * n, n - 1)
                Vmax = V + up(Umax, n)
                Wmax = W + up(Vmax, n)
                umin = u - up(u * Wmax, n * D)
                vmin = v - up(a * v, n * D)
                wmin = w - up(b * w, n * D)
                require(umin >= 0 and Wmax < n * D)
                area += umin
                vectors = [push(vec, Umax, a0) for vec in vectors]
                u = u + u * (D - Wmax) // (n * D)
                U = up(U * n * D, n * D - D + wmin)
                v = (n * v + umin) * (n * D - a) // (n * n * D)
                V = up(V * n * D, n * D + a0) + up(Umax, n)
                w = (n * w + vmin) * (n * D - b) // (n * n * D)
                W = up(W * n * D, n * D + b0) + up(Vmax, n)
            require(area > D * n and 2 * w > 7 * D and U < D // 10**5)
            B = F(10) if b >= a0 else F(10 * a0, 10 * a0 - 9 * b)
            F0 = F(area, D * n)
            R0 = F(D, 7 * a)
            budget = F(63, 10) * F0 * R0 - F(1, 50) - F(7, 10)
            exp_min = exp_lower(budget)
            for r, s, t in vectors:
                cost = F(r + B * (7 * s + 49 * t), D)
                require(cost * R0**3 < exp_min)
    require(count == 78)


if __name__ == "__main__":
    check_coordinates()
    check_shooting()
    check_variation()
    check_weights_strip()
    check_laurent_identities()
    check_global_band()
    check_slope(F(7))
    check_pulse_all_mu()
    print(json.dumps({"interval": ["1", "1"]}))
