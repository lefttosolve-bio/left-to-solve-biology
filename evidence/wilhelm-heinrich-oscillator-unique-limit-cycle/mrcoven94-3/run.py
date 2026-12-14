"""Wilhelm-Heinrich periodic orbits. Exact certificate, see README.md.
Endpoint checks from #432. Ordered returns and projective certificates
adapted from #458 and #487. See README for the precise theorem dependency.
"""

if not __debug__:
    raise SystemExit(1)

from math import lcm
import json
from fractions import Fraction as F
from math import factorial, isqrt


# Begin endpoint certificates from PR 432, bigdog69-lab-1.
def check_identity():
    # Integer coefficients suffice after multiplication by 12*w**2.
    # A key lists the powers of u, y, z, w, delta, in that order.
    class Poly(dict):
        def __add__(self, other):
            out = Poly(self)
            for key, c in as_poly(other).items():
                out[key] = out.get(key, 0) + c
            return out

        __radd__ = __add__

        def __sub__(self, other):
            return self + (-1) * other

        def __mul__(self, other):
            out = Poly()
            for left, a in self.items():
                for right, b in as_poly(other).items():
                    key = tuple(x + y for x, y in zip(left, right))
                    out[key] = out.get(key, 0) + a * b
            return out

        __rmul__ = __mul__

        def __pow__(self, n):
            out = as_poly(1)
            for _ in range(n):
                out = out * self
            return out

        def diff(self, i):
            out = Poly()
            for k, c in self.items():
                if k[i]:
                    out[k[:i] + (k[i] - 1,) + k[i + 1 :]] = k[i] * c
            return out

    def as_poly(c):
        return Poly({(0,) * 5: c}) if isinstance(c, int) else c

    u, y, z, w, d = [Poly({(0,) * i + (1,) + (0,) * (4 - i): 1}) for i in range(5)]
    p, E = w * w, u * u + y * y
    H = 1 + 4 * p
    g = (1 + 2 * p) * u * u + 2 * w * u * y + 2 * p * y * y
    # B = 12*w*P.  D(B) is w times its angular-time derivative.
    B = (
        -12 * w * g * z
        + 3 * (1 + 2 * p) * u**4
        - 6 * p * y**4
        + 3 * w * (u**3 * y - u * y**3)
        + 6 * p * E**2
        + 4 * d * u * u * y
        - 8 * w * d * u**3
    )

    def D(A):
        return (
            w * y * A.diff(0)
            + w * (z - u) * A.diff(1)
            + (u * y - z + w * u * z - d * u) * A.diff(2)
        )

    DB = D(B)
    lhs = (12 * H + 4 * d) * w * z * u * u
    rhs = (
        3 * p * E**2
        + (9 + 24 * p) * p * E * u * z
        + 24 * w * p * z * z * (u + 2 * w * y)
        - (8 + 24 * p) * w * d * u * E
        + DB
    )
    if any((lhs - rhs).values()):
        raise ArithmeticError("angular polynomial identity failed")

    r, t = 3 * u * y * y - u**3, 3 * y * u * u - y**3
    lhs = 8 * w * u * u * (y + w * z) ** 2
    rhs = w * (E**2 + (r + 4 * w * t) * z + 8 * p * u * u * z * z) + D(
        u**3 * y - u * y**3 + w * E**2
    )
    if any((lhs - rhs).values()) or any((r * r + t * t - E**3).values()):
        raise ArithmeticError("triple-angle identity failed")

    # A3. Clear denominators for the symbol and its tangent at 1.
    lam = u
    den = 1 + 2 * p * (1 + lam) + p * p * (lam - 1) ** 2
    num = lam + p * (lam - 1) ** 2
    Z = 1 + p * (lam - 1)
    require(not any((den - Z * Z - 4 * p).values()))
    require(
        not any(
            (
                num.diff(0) * den
                - num * den.diff(0)
                - (1 + (-5) * p * p + 2 * p * (1 + 2 * p) * lam + p * p * lam**2)
            ).values()
        )
    )
    require(
        not any(
            (
                (4 + p) * den - 4 * (1 + p * lam) ** 2 - p * (p * lam - 3 - p) ** 2
            ).values()
        )
    )
    require(
        not any(
            (
                num * H**2
                - den * (H + (1 + 2 * p) * (lam - 1))
                + p * (lam - 1) ** 2 * ((1 + 2 * p) * Z - p * (5 + 12 * p))
            ).values()
        )
    )

    # B5. In (q, q', q''+q) = (u,y,z), a total derivative has zero mean.
    lhs = u**3 * z + 2 * u * y * z
    rhs3 = (2 + (-1) * d) * u**4 + w * (
        u**4 * z + 9 * u * u * y * z + 6 * y * y * z + 6 * u * (z - u) * z
    )
    primitive15 = (
        -30 * w * u * y * z - 10 * d * u**3 + 10 * u**3 * y + u**5 - 5 * w * u**3 * z
    )
    require(not any((w * (15 * lhs - 5 * rhs3) - D(primitive15)).values()))
    residual = (
        (1 + d) * y * y * z + u * u * y * z - w * (u * y * y * z + 2 * y * (z - u) * z)
    )
    primitive12 = -12 * w * y * y * z + 4 * d * y**3 + 6 * u * u * y * y + 3 * u**4
    require(not any((12 * w * residual - D(primitive12)).values()))


def require(ok):
    if not ok:
        raise ArithmeticError("a uniform bound failed")


_SCALE = 10**12


def up(x):
    return F(-((-x * _SCALE) // 1), _SCALE)


def root(x):
    require(x >= 0)
    return F(isqrt((x * _SCALE**2) // 1) + 1, _SCALE)


def strip(lo, w):
    # Entire closed omega slab, restricted to omega > 0.
    t, p = lo * lo, w * w
    H = 1 + 4 * p
    eps = 1 / (5 + 32 * t)
    m = 1 + p * eps
    denom = 2 - (p + m * (m + 1)) / (t + 6)
    require(denom > 0)
    pM = m * (p + m * (m + 1)) / denom
    K = 2 - 2 * p
    B = 2 * pM / (1 - 2 * p)
    J2 = pM - t
    wf = root(J2)
    f = None
    ell = root((H + 2 * J2) / K)
    L = up((ell + root(ell * ell + 4 * B)) / 2)
    nu = F(0)
    R = None

    for _ in range(44):
        # Fourier estimate, with the previous lower bound on nu.
        require(0 <= nu <= 1 and K >= F(3, 2))
        ratio = (nu + t * (1 - nu) ** 2) / (
            1 + 2 * p * (1 + nu) + p * p * (1 - nu) ** 2
        )
        for n in (1, 2, 4, 8, 16, 32):
            mass = nu * (n + 1) ** 2 - 1
            if mass > 0:
                rhs = root(1 / K) + p * root(2 * eps * n / (1 + 2 * t))
                L = min(L, up(rhs * root(nu * n * (n + 2) / (ratio * mass))))
        if nu > 0:
            # All frequencies
            C0 = (1 + 2 * p) ** 2 / (4 * (5 + 12 * t) * (1 + 4 * t) ** 2)
            gap = 1 / H - C0 * f * f
            if gap > 0:
                rhs = root(1 / K) + root(
                    (1 + p / 4) * F(22, 7) * eps * w**3 * root(1 / nu)
                )
                L = min(L, up(rhs * root(1 / gap)))
        if 4 * nu > 1:
            # First harmonic of r squared, with centered r bound from (A4)
            Dmin = 1 + 2 * t * (1 + nu)
            sup_r = R + p * p * eps
            alpha2 = 8 * eps * p * p * (4 + 9 * p / 4) / (Dmin * K * K)
            tmp = root(1 / K + alpha2) + sup_r * p * root(2 * eps / Dmin) / K
            L = min(L, up(tmp * root(3 * nu / (ratio * (4 * nu - 1)))))
        a = up(L * root(eps))
        speed = (
            1 - w * eps / 2 - a * (root(1 / (1 + t)) / 2 + 3 * w * wf / (4 * (1 + t)))
        )
        if speed > 0:
            nu = max(nu, -up(-(speed**2)))
        if nu > F(1, 4) and f is not None:
            nu = max(nu, 1 - up(f * f / (4 * nu - 1)))
        require(0 < nu <= 1)
        share = min(1, (1 - nu) / (4 * nu - 1)) if 4 * nu > 1 else 1
        D = 1 + t * nu * (4 - 3 * share)
        T = up(F(44, 7) * root(1 / nu))
        C = up(T * root(F(1, 12)))
        x = up(a * root(1 + wf * wf))
        rdot = w * x / (3 * K - 4)
        R = up(min(C * rdot, root(T * p * root(eps / K) * rdot)))
        K = max(K, 2 - R)
        basic = up(C * a * root((1 + wf * wf) / D))
        f = basic if f is None else min(f, basic)
        # Refine the energy estimate.
        Q = 2 + T * f
        if 4 * nu > 1:
            Q = min(Q, up((root(2) + 8 * root(nu / 3) * f / (4 * nu - 1)) ** 2))
        S = T * f / 2
        H2 = min(4 + S * S, 2 * Q)
        W = (H2 + root(1 + 16 * p) * f * root(Q * H2)) / 8 + p * Q * f * f
        G = root(W / D)
        f = min(f, up(a * G))
        wf = min(wf, up(w * f))
    k = F(3, 4) + 2 * p
    D1 = min(
        S * S / 4 + k * S * root(Q) * f,
        (1 + root(1 + 4 * nu * k * k)) / (2 * nu) * Q * f * f,
    )
    rhs = (
        L**2 * (1 + D1 + 2 * w * root(H * Q) * f * G)
        + (F(2, 3) + 2 * p) * w * root(eps) * S * L
    )
    return up(rhs / (1 + 4 * t))


def check_strip():
    bins = 128
    bound = max(strip(F(i, 2 * bins), F(i + 1, 2 * bins)) for i in range(bins))
    require(bound <= F("0.944406456211") < 1)
    return bound


def check_wedge():
    # Terminating decimals denote exact rationals.
    w, delta = F(1, 40), F(1, 10**4)
    p, m = w * w, 1 + delta
    K = 2 - 2 * p
    require(K >= F(3, 2))
    require(m * (p + m * (m + 1)) < F("2.01"))

    def bound_L(L, pM):
        # (1): B <= 4 pM and J^2 <= pM.
        require(L * L > 4 * pM)
        require((L * L - 4 * pM) ** 2 * K > (1 + 4 * p + 2 * pM) * L * L)

    bound_L(F(4), F("2.01"))

    # (2): log(40) < 4, log(2) < 1, log(3) < 6/5.
    for z, limit in [(4, 40), (1, 2), (F(6, 5), 3)]:
        require(sum(F(z) ** k / factorial(k) for k in range(12)) > limit)
    require(w * (1 + 2 * 4 + 1) <= F(1, 4))
    require(F(44, 7) + 4 * F(6, 5) + F(2, 4) < 12)

    def period(u):
        return 12 * w + 8 * u

    def improve(L, u, pM, newL):
        # (3), then (4), then (1).
        require(u**3 > 3 * period(u) * (m + u) * (1 + p) * delta * L * L)
        require(2 * m * p + (1 + p) * u * u + 2 * period(u) * delta * L * L < pM)
        bound_L(newL, pM)

    improve(4, F("0.24"), F("0.067"), F("1.1"))
    improve(F("1.1"), F("0.07"), F("0.0064"), F("0.75"))
    u, pM = F("0.05"), F("0.0039")
    L, wa = F("0.733"), F("0.00733")
    improve(F("0.75"), u, pM, L)
    require(wa * wa >= delta * L * L)
    require(3 * 12 * (m + u) * (1 + p) < F("6.3") ** 2)
    require(F("1.002") ** 2 >= max(1 + pM, 1 + p, m))
    require(36 * F("1.002") * (F("1.002") + w) < F("6.3") ** 2)
    # At q extrema: |x| <= (m+1+u) u and U <= 2.4 u^2.
    require(m + 1 + u <= F("2.06"))
    require(F("2.06") ** 2 < 2 * (1 - F("2.06") * u) * F("2.4"))
    require(F("2.4") + F("2.06") + F("0.5") <= 5)
    require(F("1.001") ** 2 >= m)

    def profile(R, N0, Y, xi, N, e, nextR):
        u = wa * R
        require((1 + p) * R * R + 2 * period(u) <= N0 * N0)
        require((wa * N0) ** 2 + w * wa * (F("1.001") * N0 + w * R) < Y)
        require(
            min(period(u), period(u) * (delta + 3 * u) + (2 * u / 3 + 2 * Y) * R**2)
            < xi
        )
        require((1 + p) * R * R + 2 * xi <= N * N)
        t = wa * N
        require(
            N
            * (
                t / 2
                + 2 * delta * (t + w * F("1.001"))
                + 2 * u * (t + 2 * w * F("1.001"))
            )
            < e
        )
        require(F("1.733") ** 2 > 3)
        require((F("1.733") * (1 + e) + e) ** 2 + 2 * xi < nextR**2 * (1 - 11 * p))

    rows = [
        "6.3 6.41 0.0035 0.67 6.41 0.21 2.7",
        "2.7 2.87 0.001 0.14 2.76 0.036 2",
        "2 2.2 0.00068 0.064 2.04 0.020 1.85",
        "1.85 2.06 0.00062 0.052 1.88 0.017 1.82",
        "1.82 2.04 0.00062 0.05 1.85 0.016 1.82",
    ]
    for row in rows:
        R, N0, Y, xi, N, e, nextR = map(F, row.split())
        profile(R, N0, Y, xi, N, e, nextR)
    u = R * wa
    require(11 * p * R * R + 2 * xi + 4 * e * R + 2 * e * e < F("0.241"))
    g4 = (9 * (1 + e) ** 4 + 6 * F("0.241") * (1 + e) ** 2) / 5
    g = F("1.222")
    kurt = F("2.35")
    require(g4 < g**4 and (g + e) ** 4 < kurt)

    t1, t2, t3, t4 = map(F, ("0.070", "0.045", "0.022", "0.091"))
    d = R / (1 - u)
    require(wa * R * (kurt + 4 * R**2) / 3 < t1)
    require((3 - 2 / m) * wa * R**2 * d < t2)
    require(2 * (Y * R * d + 2 * Y * d * d + 2 * p * R * d) < t3)
    require(2 * wa * R * d * d < t4)
    require(u < F("0.014"))
    upper = F(2, 3) * kurt + t1 + t2 + t3 + t4
    lower = (1 - F("0.014")) / L**2
    require(upper < lower)
    return lower, upper


# Part C. A bound for every cycle at gain at least seven.
def exp_bounds(x):
    # Truncate at 48, bound terms from degree 49 by a geometric series.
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
    # Degree 9 is a lower Taylor bound at t/32, then square 5 times.
    require(0 <= t <= 32)
    x = F(1)
    for k in range(9, 0, -1):
        x = 1 - x * t / (32 * k)
    require(x > 0)
    for _ in range(5):
        x = F((x * x * 10**10) // 1, 10**10)
    return x


def slope_bound(A, L, b):
    """If P >= A, gain >= L and mu <= b, lower bound 1+m."""
    A, L, b = map(F, (A, L, b))
    require(L >= 6 and F(2, 5) <= A < 1 and 0 < b <= 1)
    require(A * L >= 3 and 4 * L * L * A * (1 - A) >= b)
    r = (2 + (1 + b) / (A * L)) / 8
    R = (1 - r) * A * A
    require((F(1, 2) - r / 3) * A**3 > (1 - A / 2) / (L * L))
    c = (F(1, 2) - r / 3) * A**3 + (1 + b) * A * A / (2 * L) + b * (1 - A / 2) / (L * L)
    require((1 + L * R) ** 2 * 2 * R > F(22, 7) * (A * A + 2 * (1 - A / 2) / L) ** 2)
    z = (1 + b) / 2
    tau = (1 - b) ** 2 / 24
    total = _decay(F(1)) + (1 + L * R) * _decay(z) * (1 + tau)
    for i in range(20):
        low, high = F(i, 4), F(i + 1, 4)
        # Moments of s^k and (1-s/L)*s^k on [low, high].
        I = [(high**k - low**k) / k for k in range(1, 6)]
        W = [I[k] - I[k + 1] / L for k in range(4)]
        exponent = (z * (W[0] - W[1] / L) + R * W[2] / 2 + c * W[3] / 6) / W[0]
        total += L * c * W[0] * (1 + tau * (1 - high / L) ** 2) * _decay(exponent)
    return F((total * 10**5) // 1, 10**5)


def force_slope(N, L, u, b, A, Z):
    # Given n >= N, lambda >= L, u <= mu <= b, force P > A.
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
    # Rows in increasing mu, columns for the four successive slopes.
    # Each integer is 100 times the time witness Z in (R).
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
        for target, z in zip(targets, row, strict=True):
            N = slope_bound(A, L, b)
            A = F(target, 100)
            force_slope(N, L, u, b, A, F(z, 100))
        require(A == F(98, 100))


def check_pulse():
    def exp_lower(x):
        require(x > 0)
        term = total = F(1)
        for k in range(1, 41):
            term = term * x / k
            total += term
        return total

    # Entry and tail constants
    require(F(1, 50) + F(1, 81) < F(1, 30))
    require(F(8, 7) * F(1, 7) * F(1, 50) < F(1, 100))
    require(exp_bounds(F(1))[1] < 3)
    require(exp_bounds(F(1, 2))[1] < F(7, 4))
    require(exp_lower(F(63, 10)) > 500 > 7**3)
    require(10 * 49 * (F(1, 45000) + F(1, 10**5)) < F(1, 50))
    require(2 + F(5, 7) < 3 < F(63, 10))

    require(exp_lower(F(7, 10)) > 2)

    # Integer enclosures on a grid of spacing 1/D. Endpoints of
    # the 78 parameter rectangles and all initial vectors are exact.
    D, n = 588 * 10**14, 500
    require(D % (84 * 50) == 0 and D % 49 == 0)

    def up(x, y):
        require(y > 0)
        return -((-x) // y)

    def push(vec, z, a0):
        # Ignore diagonal losses first. The resolvent bounds
        # components throughout the step, then restore one loss.
        r, s, t = vec
        require(0 <= z < n**3 * D)
        r = up((n * n * r + n * s + t) * n * D, n**3 * D - z)
        t_top = t + up(z * r, n * D)
        s += up(t_top, n)
        t = up(t * n * D, n * D + a0) + up(z * r, n * D)
        return r, s, t

    # Upper bound for u at successive earlier mesh points
    rise = [D // 100]
    for _ in range(7 * n):
        rise.append(up(rise[-1] * 10 * n, 10 * n + 9))
    for i in range(12):
        a0, a = i * D // 84, (i + 1) * D // 84
        start = [(D, 0, 0), (0, D // 7, 0), (0, 0, D // 49)]
        for z in rise[-2::-1]:
            start = [push(vec, z, a0) for vec in start]
        for j in range(i + 1):
            b0, b = j * D // 84, (j + 1) * D // 84
            # Lowercase and uppercase give lower and upper endpoints.
            u = U = D // 100
            v = D * u // (D + a)
            w = D * v // (D + b)
            V = b // 50 + up(U * D, 9 * D // 10 + a0)
            W = D // 50 + up(U * D**2, (9 * D // 10 + a0) * (9 * D // 10 + b0))
            vectors = start
            area = 0
            for _ in range(12 * n):
                require(0 <= u <= U and 0 <= v <= V and 0 <= w <= W)
                # Bounds over the whole next step
                Umax = up(U * n, n - 1)
                Vmax = V + up(Umax, n)
                Wmax = W + up(Vmax, n)
                umin = u - up(u * Wmax, n * D)
                vmin = v - up(a * v, n * D)
                wmin = w - up(b * w, n * D)
                require(umin >= 0 and Wmax < n * D)
                area += umin
                vectors = [push(vec, Umax, a0) for vec in vectors]
                # Endpoint enclosures by variation of constants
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


def check_boxes():
    def width(p):
        return p / (5 + 32 * p)

    require(width(F(1, 1600)) == F(1, 8032) > F(1, 10000))
    require(width(F(1, 4)) == F(1, 52))
    a, b = F("0.491"), F("0.493")
    require(0 < a <= b and 2 * b < 1)
    require(1 / (2 * a) - 1 <= width(a * a / (2 * b) ** 2))
    a, b, c, d = map(F, ("0.00000025", "0.0000005", "0.999996", "0.999997"))
    require(0 < a <= b and 0 < c <= d and b + d < 1)
    require(b * d / (a + c) ** 2 <= F(1, 1600) and 1 / (a + c) - 1 <= F(1, 10000))
    a, b = F(1, 10), F(1, 7)
    require(0 < a <= b and 1 / b >= 7)


# End PR 432. New section argument and auxiliary checks follow.
# Independent sparse polynomial ring, with monomials stored as sorted strings.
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
            for j, v in const(other).items():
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
            for i, u in enumerate(k):
                if u in flow:
                    out += P({k[:i] + k[i + 1 :]: v}) * flow[u]
        return out


def const(x):
    return x if isinstance(x, P) else P({"": F(x)})


def variables(names):
    return tuple(P({k: F(1)}) for k in names)


def same(a, b):
    require(not any((const(a) - b).values()))


def identities():
    half = F(1, 2)
    # Original-time to normalized-time equations, after clearing denominators.
    i, j, k, l, n, o, t, L, M, N = variables("ijklnotsfg")
    # i,j,k,l,n = rates 1..5; L,M,N = unscaled x,y,z
    flow = {"s": (i - l - j * M) * L, "f": n * N - k * M, "g": l * L - n * N}
    same((l * j * L).derivative(flow), l * j * L * (i - l - j * M))
    same((j * M).derivative(flow), n * j * N - k * j * M)
    same((n * j * N).derivative(flow), n * (l * j * L - n * j * N))
    X, Y, Z, m, b, a, u, d, z, r, h = variables("XYZmb audzrh".replace(" ", ""))
    c = 1 - b
    p = b * c
    e = half - 2 * p
    same(e, 2 * (b - half) ** 2)
    f = dict(X=X * (m - Y), Y=b * (Z - Y), Z=c * (X - Z))
    D = lambda g: g.derivative(f)
    R = Y + 2 * D(Y)
    same(m - (m - a * d), a * d)
    same(D(D(Y)) + D(Y) + p * Y, p * X)
    same(D(R), 2 * p * X + e * Y - half * R)
    same(D(Y), half * (R - Y))
    same(D(D(R)) + half * D(R), 2 * p * X * (m - Y) + e * D(Y))
    same(R - m, 2 * b * (Z - m) + (1 - 2 * b) * (Y - m))
    # In the scaled variables X=m+a*u, Y=m-a*d, R=m+a*z.
    g = dict(u=(m + a * u) * d, d=-half * (d + z), z=2 * p * u - e * d - half * z)
    G = lambda t: t.derivative(g)
    same(G(m + a * u), (m + a * u) * a * d)
    same(G(m - a * d), half * (a * z + a * d))
    same(G(m + a * z), 2 * p * (m + a * u) + e * (m - a * d) - half * (m + a * z))
    # Compound with positive orientation in section coordinates.
    i, j, k, l, n, o = variables("ijklno")
    A = lambda i, j, k: (-j, half * (k - j), 2 * p * X * i + e * j - half * k)
    V = lambda i, j, k, l, n, o: (j * l - i * n, k * l - i * o, j * o - k * n)
    L = V(i, j, k, l, n, o)
    L1 = V(*A(i, j, k), l, n, o)
    L2 = V(i, j, k, *A(l, n, o))
    for s, t, q in zip(
        L1,
        L2,
        ((L[1] - L[0]) * half, e * L[0] - half * L[1] + L[2], 2 * p * X * L[0] - L[2]),
    ):
        same(s + t, q)
    for s, t in zip(V(d, half * d, r, l, -n, 0), (d * (half * l + n), r * l, r * n)):
        same(s, t)
    # Adding a time shift to the varied column leaves its wedge unchanged.
    for s, t in zip(L, V(i, j, k, l + h * i, n + h * j, o + h * k)):
        same(s, t)
    # Determinant identity used by the wrapping bound.
    v, w, x, y, t = variables("vw xyt".replace(" ", ""))

    def cr(I, J):
        return tuple(I[q] * J[s] - I[s] * J[q] for q, s in ((1, 2), (2, 0), (0, 1)))

    def dot(I, J):
        return sum(q * s for q, s in zip(I, J))

    rows = [(i, j, k), (l, n, o), (v, w, x)]
    det = dot(rows[0], cr(rows[1], rows[2]))
    for idx in range(3):
        co = cr(rows[(idx + 1) % 3], rows[(idx + 2) % 3])
        for col in range(3):
            same(dot(rows[col], co), det if col == idx else 0)
    # Unscaled compound for the original two filters.
    A = lambda i, j, k: (-j, b * (k - j), c * (X * i - k))
    for s, t, q in zip(
        V(*A(i, j, k), l, n, o),
        V(i, j, k, *A(l, n, o)),
        (b * (L[1] - L[0]), L[2] - c * L[1], c * X * L[0] - L[2]),
    ):
        same(s + t, q)
    # Exponential input: E=exp(a*q), v=F, a*v=E-1.
    # Check both first partials and the mixed partial, clearing denominators.
    E, q, v = variables("Eqv")
    same((a * v - E + 1).derivative(dict(q=1, E=a * E, v=E)), 0)
    same((a * v - E + 1).derivative(dict(a=a, E=a * q * E, v=q * E - v)), 0)
    same((q * E - v).derivative(dict(q=1, E=a * E, v=E)), a * q * E)
    # Taylor convolution product split and both majorant eliminations.
    same(
        (i + j + k) * (l + n + o) - i * l - i * n - j * l,
        i * o + k * l + (j + k) * (n + o),
    )
    same(
        n**3 * (i - u) - n**2 * j - n * k - n * i - v * i,
        (n**3 - n - v) * i - n * (u * n**2 + j * n + k),
    )
    same(
        n**3 * (i - u) - a * n**2 * i - l * (3 * n**2 * j + 3 * n * k + 2 * i),
        (n**3 - a * n**2 - 2 * l) * i - n * (n**2 * u + l * (3 * n * j + 3 * k)),
    )
    # Extra checks for the imported endpoint lemmas.
    B, C, H = variables("BCH")
    f0 = lambda x: x.derivative(
        dict(u=w * d, d=w * (H - u), H=u * d - H + w * u * H - r * u)
    )
    same(f0(d + w * H), w * (-u + u * d + w * u * H - r * u))
    # Section B improved energy derivative after removal of common w.
    same(
        w * (r - d - w * H) * u**2 + f0(u**3) * F(1, 3) + f0(w * d * u**2),
        w * (r * u**2 - w * u**3 + 2 * w * u * d**2),
    )
    # Riccati elimination, in S-time.
    T = dict(r=i, i=j)
    Lr = lambda q: q.derivative(T) + r * q
    val = Lr(const(1)) + b
    val = Lr(val) + c * val
    same(Lr(val) + val, p + j + 2 * i + (1 + p) * r + 3 * r * i + (2 + r) * r * r)
    # C3 barrier derivative and contact residual.
    A0, D0, E0, U0 = variables("ADEU")
    df = dict(C=(1 - U0) * C, U=r, r=C - D0 * r - E0 * U0)
    same(
        (C - (1 - U0) * r - E0 * U0).derivative(df),
        r * r + (D0 * (1 - U0) - E0) * r + E0 * U0 * (1 - U0),
    )
    W = A0 * v - B * v**2
    # Multiply C3 by A0 to clear the only denominator.
    lower = (
        A0
        * (
            E0 * (1 - A0)
            + (A0 - v) * W
            + D0 * (A0 * v - half * v**2)
            + A0 * v**2 * half
            - B * v**3 * F(1, 3)
            + E0 * v
        )
        - E0 * v**2 * half
    )
    same(
        lower - A0 * (D0 * W + E0 * (1 - A0 + v) + W * (A0 - 2 * B * v)),
        v**2 * (A0**2 * (2 * B - half) + D0 * A0 * (B - half) - E0 * half)
        + A0 * B * (F(2, 3) - 2 * B) * v**3,
    )


def check_bounds():
    # Bounds common to all subdivision nodes.
    require(S % 20000 == 0)
    e = F(4, 25)
    require(F(1, 2) - e > 2 * e and 2 * e <= F(1, 2))
    require(5 * 10**7 * S * S < (1 << 144))
    require(5 * 10**7 * S < (1 << 95))
    require((1 << 144) * (1 << 95) == (1 << 239))
    require(2 / (1 - F(1, 8)) < 3)
    # Shifted filter matrix exponential at h=1/12.
    require(2 * S * F(1, 6) ** 15 / factorial(15) < 1)
    require(2 * (100000 + 2) + 100 < 300000)
    require(201 * 300000 + 2 < 10**8)
    require(1 - F(1, 24) == F(23, 24))
    require((6 * (1 + 5 + 5) + 6) * 100404 + 10**6 < 10**9)
    # Product budget for signed lanes and fixed-step error.
    require(2**159 > 100 * 10**6 * S * S)
    for n in (2,):
        t = F(1, n)
        require(1 / (1 - t / 2) < 2)
        require(2 / (1 - t * t / 2) < 3)
    # Check algebra used on the rising part and in the section argument.
    x, Y, R, m, b, u, H, v, z, j, k, d, r, t = variables("xYRmbuHvzjkdrt")
    p = b * (1 - b)
    half = F(1, 2)
    eps = half - 2 * p
    field = dict(x=x * (m - Y), Y=(R - Y) * half, R=2 * p * x + eps * Y - half * R)
    same((R - Y).derivative(field), 2 * p * (x - Y) - (R - Y))
    same((m - Y).derivative(field), (Y - R) * half)
    # H=pX/Y, u=Y'/Y. Two identities behind min Y < 1.
    same((u * Y).derivative(dict(Y=u * Y, u=H - u * u - u - p)), Y * (H - u - p))
    same((H * Y).derivative(dict(Y=u * Y, H=H * (m - Y - u))), H * Y * (m - Y))
    # Perron ratios and tangent-plane constraint. j=w1, k=w2, z=w3.
    W = dict(j=(k - j) * half, k=eps * j - k * half + z, z=2 * p * x * j - z)
    same(k.derivative(W) * j - k * j.derivative(W), eps * j * j + z * j - k * k * half)
    same(
        z.derivative(W) * j - z * j.derivative(W),
        2 * p * x * j * j - z * (j + k) * half,
    )
    same((eps + 2 * t - (1 + 2 * r) ** 2 * half) * half, t - p - r - r * r)
    same((2 * p * x * 2 - 2 * t * (1 + 1 + 2 * r)) * F(1, 4), p * x - (1 + r) * t)
    same(2 * t * v - (1 + 2 * r) * u, -u - 2 * (r * u - t * v))
    same(-(p * m - (1 + r) * u + (t - p) * v) - u + p * (m - v), r * u - t * v)
    combined = dict(field, **W)
    determinant = (m - Y) * z + (R - Y) * half * k - field["R"] * j
    same(determinant.derivative(combined), -determinant)
    # In the alternative equations, use deviations v,u,t from equilibrium.
    same(
        -b * j * v * u + b * u * (j * v - k * t) + k * t * (b * u - d * t),
        -k * d * t * t,
    )
    require(7 * 3 > 13 and (F(13, 12)) ** 10 < F(7, 3))
    # Exponential error, in grid units. Reduced argument is at most 1/4.
    require(F(40, 2**8) <= F(1, 4))
    require(F(6, 2**5) <= F(1, 4))
    require(2 * S * F(1, 4) ** 17 / factorial(17) < 1)
    require(sum(F(40) ** i / factorial(i) for i in range(100)) > S)
    require(exp_bounds(F(6))[1] < 404)
    # Nonpositive inputs contract up to the factor 2 at each squaring.
    require(2**8 * (3 + 1 + 1) < 2000)
    # Positive inputs: per squaring relative error at most 2r+r^2+1/S.
    r = F(4, S)
    for _ in range(5):
        r = 2 * r + r * r + F(1, S)
    require(r * 404 * S + 32 * 404 < 100000)
    # 7 signed lanes. Upper bounds include products before division.
    require(1000000 * S * S * 100000 < (1 << 159))
    require(2**159 > 2 * 11 * (1000 * S) ** 2)


# Fixed point scale and radix for the independent linear coefficients.
S = 10**17
B = 1 << 240
N = 7
mask = B - 1
half = B // 2


def pack(V):
    r = 0
    for a in reversed(V):
        r = r * B + a
    return r


C = pack([B // 2] * N)


def unpack(r):
    r += C
    u = []
    for _ in range(N):
        u.append((r & (B - 1)) - B // 2)
        r >>= 240
    assert not r
    return u


# Two small-divisor calls in step have lane inputs below 2000*S.
# Precompute upward reciprocals and bias to reproduce floor division.
SMALL = [0] + [((1 << 84) + d - 1) // d for d in range(1, 4097)]
round_bias = C + pack([1 << 69] * N)
small_mask = pack([(1 << 156) - 1] * N)
small_zero = pack([1 << 155] * N)
require(2000 * S < 1 << 69 and (1 << 70) * 4096 < 1 << 84)


def divide_small(r, d):
    return (((r * SMALL[d] + round_bias) >> 84) & small_mask) - small_zero


def dec(r, g):
    r += C
    return (
        ((((r >> 0) & mask) - half) // g << 0)
        + ((((r >> 240) & mask) - half) // g << 240)
        + ((((r >> 480) & mask) - half) // g << 480)
        + ((((r >> 720) & mask) - half) // g << 720)
        + ((((r >> 960) & mask) - half) // g << 960)
        + ((((r >> 1200) & mask) - half) // g << 1200)
        + ((((r >> 1440) & mask) - half) // g << 1440)
    )


def norm(r):
    r += C
    return (
        abs(((r >> 0) & mask) - half)
        + abs(((r >> 240) & mask) - half)
        + abs(((r >> 480) & mask) - half)
        + abs(((r >> 720) & mask) - half)
        + abs(((r >> 960) & mask) - half)
        + abs(((r >> 1200) & mask) - half)
        + abs(((r >> 1440) & mask) - half)
    )


def column(i, v):
    return v * B**i


def exp(x):
    # Grid approximation. Caller budgets include the error proved in README.
    if x < -40 * S:
        return 0
    assert x < 6 * S
    k = 0
    while abs(x) > S // 4:
        x //= 2
        k += 1
    r = S
    for i in range(16, 0, -1):
        r = S + x * r // (S * i)
    for _ in range(k):
        r = r * r // S
    return r


def start(q, Q, a, A, m, M):
    """Reconstruct X and (X-m)/a from the log coordinate at each step."""
    # x = m F(q); w=m exp(aq)
    r = norm(Q) + 4
    t = norm(A)
    u = norm(M)
    l = a * q // S
    L = dec(a * Q + q * A, S)
    e = exp(l)
    w = m * e // S
    W = dec(m * dec(e * L, S) + e * M, S)
    dr = r * t // S + 50
    du = norm(L) + dr
    assert (
        0 <= t <= a and du < 5 * S and S // 100 <= a <= 4 * S and abs(q) + r <= 250 * S
    )
    high = exp(l + du) + 10**9
    rw = (
        m * (e * dr // S + high * du**2 // (2 * S * S)) + u * high * du // S
    ) // S + 10**9
    assert not A
    return (w - m) * S // a, dec(S * (W - M), a), rw * S // a + 100, w, W, rw


fast_mask = pack([(1 << 96) - 1] * N)
fast_zero = pack([1 << 95] * N)
recips = [0] + [(1 << 144) // (S * d) for d in range(1, 4097)]


def scaled(v, d):
    return (((v * recips[d] + C) >> 144) & fast_mask) - fast_zero


def step(state, params, n, K):
    """Scaled-time Taylor step with uniform error on [-1,1].
    Lowercase scalars are centers, upper-case integers pack seven linear
    coefficients. Here b is the center of epsilon, and c is 1/2-b.
    """
    q, Q, y, Y, z, Z = state
    a, A, m, M, b, H = params
    c = S // 2 - b
    x, X, rx, w, W, rw = start(q, Q, a, A, m, M)
    v = norm(H)
    u = norm(A)
    pol = []
    ws = []
    ys = []
    aa = []
    bb = []
    ry = rz = rq = 4
    q1, Q1, y1, Y1, z1, Z1 = state
    errY = errZ = 4
    for i in range(K + 1):
        nx = norm(X)
        pol.append((q, Q, y, Y, z, Z, w, W, ry, rz, rw))
        dy = norm(Y) + ry
        dw = norm(W) + rw
        ws.append((w, W, dw, rw))
        ys.append((y, Y, dy, ry))
        aa.append(abs(w) + dw)
        bb.append(abs(y) + dy)
        assert max(aa[-1], bb[-1], abs(x) + rx + nx, abs(z) + rz + norm(Z)) < 1000 * S
        d = n * (i + 1)
        g = S * d
        if i == K:
            break
        q = y // d
        Q = divide_small(Y, d)
        q1 += q
        Q1 += Q
        rq += ry // d + 12
        h = j = r = 0
        for (p, P, dp, rp), (l, L, dl, rl) in zip(ws, reversed(ys)):
            h += p * l
            j += p * L + l * P
            r += abs(p) * rl + abs(l) * rp + dp * dl
        xnew = h // g
        Xnew = scaled(j, d)
        rxnew = r // g + 20
        w = a * xnew // S
        W = scaled(a * Xnew, 1)
        rw = a * rxnew // S + 20
        yn = -(y + z) // (2 * d)
        Yn = divide_small(-(Y + Z), 2 * d)
        ryn = (ry + rz) // (2 * d) + 12
        zn = (c * x - S // 2 * z - b * y) // g
        Zn = scaled(c * X - S // 2 * Z - b * Y - (x + y) * H, d)
        rzn = (c * rx + S // 2 * rz + b * ry + v * (nx + dy + rx)) // g + 20
        x, X, rx = xnew, Xnew, rxnew
        y, Y, ry = yn, Yn, ryn
        z, Z, rz = zn, Zn, rzn
        y1 += y
        Y1 += Y
        errY += ry
        z1 += z
        Z1 += Z
        errZ += rz
    # defect over step
    ex = sum(ai * sum(bb[K - i :]) for i, ai in enumerate(aa)) // (S * n * (K + 1)) + 1
    ey = (abs(y + z) + norm(Y + Z) + ry + rz) // (n * (K + 1)) + 1
    ez = (abs(x - z) + norm(X - Z) + rx + rz + abs(x + y) + norm(X + Y) + rx + ry) // (
        n * (K + 1)
    ) + 1
    eq = (abs(y) + norm(Y) + ry) // (n * (K + 1)) + 1
    # assume extra dx <= S//1000
    L = sum(aa) + (a + u) // 1000 + 10
    R = sum(bb)
    # dz<=2ez+dx/n+dy/(2*n); dy<=2ey+dz/n
    # thus dy <=3ey+3ez/n+2dx/n**2
    den = S * n - (a + u) * R // S - 2 * L // (n * n) - 5
    assert den > 0
    dx = (n * S * ex + L * (3 * ey + 3 * ez // n + 1)) // den + 5
    assert dx <= S // 1000
    dy = 3 * ey + 3 * ez // n + 2 * dx // (n * n) + 2
    dz = 2 * ez + dx // n + dy // (2 * n) + 2
    return (
        pol,
        (q1, Q1, y1, Y1, z1, Z1),
        (rq + eq + dy // n + 2, errY + dy, errZ + dz),
        (dx, dy, dz),
    )


def cross(x, y):
    a, b, c = x
    d, e, f = y
    return b * f - c * e, c * d - a * f, a * e - b * d


def dot(x, y):
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]


def unit(x):
    n = isqrt(dot(x, x))
    return tuple(z * S // n for z in x)


def qr(s, e):
    """Rebox just the three local error columns using exact cofactors."""
    assert max(e) < S
    q, Q, y, Y, z, Z = s
    r = list(zip(unpack(Q), unpack(Y), unpack(Z)))[4:]
    r.sort(key=lambda x: dot(x, x), reverse=True)
    if not any(r[0]):
        return q, Q + column(4, e[0]), y, Y + column(5, e[1]), z, Z + column(6, e[2])
    i = unit(r[0])
    j = cross(i, r[1])
    l = cross(i, r[2])
    if dot(l, l) > dot(j, j):
        j = l
    if not any(j):
        j = cross(i, (S, 0, 0) if abs(i[0]) < S // 2 else (0, S, 0))
    k = unit(j)
    j = unit(cross(k, i))
    out = []
    for row, co in zip((i, j, k), (cross(j, k), cross(k, i), cross(i, j))):
        rad = sum(abs(dot(co, v)) for v in r) + dot(list(map(abs, co)), e)
        det = dot(row, co)
        assert det > 0
        h = rad * S // det + 1
        assert h < 100 * S
        out.append(tuple(x * h // S for x in row))
    return (
        q,
        pack(unpack(Q)[:4] + [x[0] for x in out]),
        y,
        pack(unpack(Y)[:4] + [x[1] for x in out]),
        z,
        pack(unpack(Z)[:4] + [x[2] for x in out]),
    )


def combine(s, r):
    return tuple(x + y for x, y in zip(s, r))


def div(k, t):
    return (
        k[0] * t // S,
        dec(k[1] * t, S),
        k[2] * t // S,
        dec(k[3] * t, S),
        k[4] * t // S,
        dec(k[5] * t, S),
    )


def ev(pol, t):
    r = (0,) * 6
    for h in reversed(pol):
        r = combine(h[:6], div(r, t))
    return r


def derivs(pol, t):
    r = (0,) * 6
    for i in range(len(pol) - 1, 0, -1):
        r = combine(tuple(x * i for x in pol[i][:6]), div(r, t))
    return r


def recenter(pol, t):
    # sums of absolute values of higher derivatives via upper Horner
    out = [0] * 3
    for i in range(len(pol) - 1, 1, -1):
        for j in range(3):
            out[j] = (out[j] * t // S + 1) + (
                abs(pol[i][2 * j]) + norm(pol[i][2 * j + 1])
            ) * i * (i - 1) // 2
    return out


def hit(pol, err):
    # Choose a center in [-1,1]. The sign test below certifies the hit.
    l = -S
    h = S
    for _ in range(43):
        u = (l + h) // 2
        z = 0
        for row in reversed(pol):
            z = z * u // S + row[4]
        if z > 0:
            h = u
        else:
            l = u
    t = h
    x = ev(pol, t)
    f = derivs(pol, t)
    assert f[4] > S // 10000
    w = dec(-x[5] * S, f[4])
    assert norm(w) < S
    a = norm(w)
    R = recenter(pol, S)
    r = a + (err[2] + abs(x[4]) + 10**5) * S // f[4]
    for _ in range(12):
        E = [
            err[i] + 100000 + norm(f[2 * i + 1]) * r // S + R[i] * r * r // (S * S)
            for i in range(3)
        ]
        dt = (E[2] + abs(x[4]) + 1000) * S // f[4] + 20
        if a + dt <= r:
            break
        r = (a + dt) * 101 // 100 + 10
        assert r < S
    else:
        raise AssertionError
    assert -S + r <= t <= S - r
    res = []
    for i in (0, 1):
        M = x[2 * i + 1] + dec(f[2 * i] * w, S)
        e = E[i] + abs(f[2 * i]) * dt // S + 20
        res.append((x[2 * i], M, e))
    return res, (t, w, dt)


def comp(pol, rr, n, params, u, lo=S, hi=S):
    """Upper bound on a positive compound column at any time in [lo,hi]."""
    a, A, m, M, b, H = params
    c = S // 2 - b
    v = norm(H)
    w = [p[6] + norm(p[7]) + p[-1] for p in pol]
    w[0] += (a + norm(A)) * rr[0] // S + 1
    l, r, t = u
    L = []
    R = []
    T = []
    K = len(pol) - 1
    for i in range(K + 1):
        L.append(l)
        R.append(r)
        T.append(t)
        assert max(abs(l), abs(r), abs(t)) < 10000 * S
        if i == K:
            break
        h = sum(e * x for e, x in zip(w, reversed(L)))
        d = n * (i + 1) * S
        l, r, t = (
            (-S // 2 * l + S // 2 * r) // d,
            ((b + v) * l - S // 2 * r + S * t) // d,
            ((c + v) * h // S - S * t) // d,
        )
    # residual for endpoint
    g = n * (K + 1) * S
    il = S * (abs(l) + abs(r)) // g + 1000
    ir = (S * (abs(l) + abs(r) + abs(t))) // g + 1000
    it = (
        (c + v) * sum(abs(w[i]) * sum(map(abs, L[K - i :])) for i in range(K + 1)) // S
        + S * abs(t)
    ) // g + 1000
    # crude majorant
    k = sum(map(abs, w)) * (c + v) // S + 1
    # dl<=il+dr/n, dr<=ir+(dl+dt)/n, dt<=it+k/n *dl
    assert n**3 * S > k + S * n
    dl = ((il * n * n + ir * n + it) * n * S) // (n**3 * S - k - S * n) + 5
    dt = it + k * dl // (n * S) + 5
    dr = ir + (dt + dl) // n + 5

    def top(z, e):
        h = z[-1]
        for x in z[-2::-1]:
            h = x + h * (hi if h >= 0 else lo) // S + 1
        return h + e + 1000

    return tuple(top(z, e) for z, e in zip((L, R, T), (dl, dr, dt)))


def adjust(pol, e):
    """Vary the step duration affinely to limit phase uncertainty on the rise."""
    t = 2 * S // 3
    x = ev(pol, t)
    f = derivs(pol, t)
    if f[0] < S // 10000:
        return
    w = dec(-x[1] * S, f[0])
    assert norm(w) < 10000 * S
    if norm(w) > S // 3:
        w = dec(w * (S // 3), norm(w) + 100)
    r = norm(w)
    assert 0 <= t - r <= t + r <= S
    R = recenter(pol, S)
    err = [
        e[i] + 100000 + norm(f[2 * i + 1]) * r // S + R[i] * r * r // (S * S)
        for i in range(3)
    ]
    y = list(x)
    for i in range(3):
        y[2 * i + 1] += dec(f[2 * i] * w, S)
    return qr(y, err), t - r, t + r


from functools import lru_cache


@lru_cache(None)
def kernel(b, c, n):
    # exp of A h, including constant forcing and Y integral. upper or lower
    # A+I has nonnegative entries and infinity norm <= 2.
    mat = []
    for j in (0, 1, 2):
        y, z, w, h = [S * int(i == j) for i in range(4)]
        Y, Z, H = y, z, h
        for i in range(1, 15):
            d = n * i
            y, z, w, h = (
                (y + z) // (2 * d),
                (b * y + S // 2 * z + c * w) // (S * d),
                w // d,
                (h + y) // d,
            )
            Y += y
            Z += z
            H += h
        g = exp(-S // n)
        mat.append((Y * g // S, Z * g // S, H * g // S))
    return list(zip(*mat))


def jump(s, params, U, cut):
    q, Q, y, Y, z, Z = s
    a, A, m, M, b, B0 = params
    dm = norm(M)
    ml, mh = m - dm, m + dm
    lo = b - norm(B0)
    hi = b + norm(B0)
    # state physical values
    l = (q - norm(Q) - 4) * a // S
    h = (q + norm(Q) + 4) * a // S + 1
    yl = max(0, ml - (y + norm(Y) + 4) * a // S - 1)
    yh = mh - (y - norm(Y) - 4) * a // S + 1
    zl = max(0, ml + (z - norm(Z) - 4) * a // S)
    zh = mh + (z + norm(Z) + 4) * a // S + 1
    assert yl > mh and h < cut and a > 0 and not A
    n = 12
    Kl = kernel(lo, S // 2 - hi, n)
    Kh = kernel(hi, S // 2 - lo, n)
    wall = mh * (exp(cut) + 100000) // S + 1
    assert wall < S // 8
    highY = highZ = 0
    lowY = lowZ = 100 * S
    best = (0, 0, 0)
    for j in range(n * 120):
        # enclose up to first hitting cut from below
        assert 0 <= yl <= yh < 100 * S and 0 <= zl <= zh < 100 * S
        w = min(
            wall,
            mh * (exp(min(cut, h + max(0, mh - yl * 23 // 24) // n + 1)) + 100000) // S
            + 1,
        )
        L = (yl, zl, 0)
        H = (yh, zh, w)
        u, v, i = [max(0, dot(row, L) // S - 10**8) for row in Kl]
        x, r, I = [dot(row, H) // S + 10**8 for row in Kh]
        ll = l + ml // n - I
        hh = h + mh // n + 1 - i
        if U:
            # comparison sweep with decay
            t1, t2, t3 = U
            top = max(U) * n // (n - 2) + 1
            for _ in range(2):
                t1h = t1 + top // (2 * n) + 1
                t2h = t2 + (hi * top + S * top) // (S * n) + 1
                t3h = t3 + w * top // (2 * S * n) + 1
                top = max(t1h, t2h, t3h)
            U = (
                2 * n * t1 // (2 * n + 1) + t2h // (2 * n) + 2,
                2 * n * t2 // (2 * n + 1) + (hi * t1h + S * t3h) // (S * n) + 2,
                n * t3 // (n + 1) + w * t1h // (2 * S * n) + 2,
            )
        if h + max(0, mh - yl * 23 // 24) // n + 1 >= cut:
            # bounds for all times using nonnegative shifted series
            highY = max(highY, x * (exp(S // n) + 100000) // S + 1)
            highZ = max(highZ, r * (exp(S // n) + 100000) // S + 1)
            lowY = min(lowY, yl * (exp(-S // (2 * n)) - 100000) // S)
            lowZ = min(lowZ, zl * (exp(-S // (2 * n)) - 100000) // S)
            if U:
                best = tuple(map(max, best, (t1h, t2h, t3h)))
        if ll > cut:
            assert highY < ml and highZ < ml and lowY <= highY and lowZ <= highZ
            # retain m as correlated column
            f = (highY + lowY) // 2
            g = (highZ + lowZ) // 2
            return (
                cut * S // a,
                column(4, 2),
                (m - f) * S // a,
                dec(M * S, a) + column(5, (highY - f) * S // a + 10),
                (g - m) * S // a,
                dec(-M * S, a) + column(6, (highZ - g) * S // a + 10),
            ), best if U else None
        l, h, yl, yh, zl, zh = ll, hh, u, x, v, r
    raise AssertionError


def run(m, dm, a, y, da=0, dy=0, db=S // 2500, rad=0, K=9, rq=0, slope=0):
    """Enclose a section hit, or test stability when slope is positive."""

    s = S, column(1, rq), y, column(1, dy) + column(2, rad), 0, 0
    assert not da and not dy and K == 9
    db = DB
    params = a, column(1, da), m, column(0, dm), EB, column(3, db)
    # Turns is a search hint. A positive-time hit suffices even for a later lap.
    turns = 0
    did = False
    if not slope:
        U = None
    tt = 0
    if slope:
        x, X, rx, *_ = start(*s[:2], a, 0, m, params[3])
        B = S // 2
        D = y + rad
        assert y > rad and 0 < slope < 20 * S
        U = (
            B * D // S + D * slope // S + 10,
            (B - EB + db) * (x + norm(X) + rx) // S + 10,
            (B - EB + db) * (x + norm(X) + rx) * slope // (S * S) + 10,
        )
        low = ((S // 2 - EB - db) * (x - norm(X) - rx) - (EB + db) * D) // S - 10
        assert low > 0
        ratio = 0
        startU = U
    assert 0 < m - dm <= m + dm <= 6 * S and 0 < y <= 10 * S and rq <= S and rad <= S
    for stepno in range(900):
        q, Q, v, V, z, Z = s
        assert max(abs(q) + norm(Q), abs(v) + norm(V), abs(z) + norm(Z)) < 250 * S
        if (
            not did
            and m >= JUMP
            and (q + norm(Q) + 4) * a // S < CUT - S // 8
            and v + norm(V) < 0
        ):
            s, U = jump(s, params, U, CUT)
            did = True
            turns = 1
            continue
        n = max(
            2,
            (4 * (a + da) * (abs(v) + norm(V)) // S + 3 * S - 1) // (3 * S),
            isqrt(max(1, m * exp(a * q // S) // S**2))
            + (2 if m < 18 * S // 10 or m >= 23 * S // 10 else 1),
        )
        for retry in range(8):
            assert 2 <= n <= 100
            try:
                pol, ns, e, rr = step(s, params, n, K)
            except AssertionError:
                n += max(n // 3, 1)
                continue
            break
        else:
            raise AssertionError
        assert 2 <= n <= 100
        if ns[4] < 0 and not turns:
            turns = 1
        if (
            slope
            and turns
            and z + norm(Z) < -10
            and q > norm(Q) + 10
            and v > norm(V) + 10
        ):
            turns = 2
        if slope and turns == 2:
            # Accumulate bounds at every possible zero until z is strictly positive.
            ze = norm(Z) + sum(max(0, e1[4] + norm(e1[5])) for e1 in pol[1:]) + e[2]
            if z + ze >= 0:
                for i in (0, 2):
                    assert (
                        s[i]
                        > norm(s[i + 1])
                        + sum(max(0, -row[i] + norm(row[i + 1])) for row in pol[1:])
                        + e[i // 2]
                    )
                if m < 26 * S // 10:
                    # time where z(t)=0
                    for i in range(24):
                        lo = i * S // 24
                        hi = min(S, (i + 1) * S // 24 + 1)
                        h = g = 0
                        for row in reversed(pol):
                            v0 = norm(row[5])
                            h = row[4] + v0 + (hi if h >= 0 else lo) * h // S + 1
                            g = row[4] - v0 + (lo if g >= 0 else hi) * g // S
                        if g > e[2] or h < -e[2]:
                            continue
                        A = comp(pol, rr, n, params, U, lo, hi)
                        ratio = max(ratio, max(x * S // y for x, y in zip(A, startU)))
                else:
                    A = comp(pol, rr, n, params, U, 0, S)
                    ratio = max(ratio, A[1] * S // low, A[2] * S * S // (low * slope))
            if ns[4] > norm(ns[5]) + e[2]:
                assert ratio > 0
                return ratio, stepno
        if not slope and turns and ns[4] >= 0:
            # Center the section polynomial at either endpoint, whichever works.
            assert tt > S
            if ns[4] < -s[4]:
                try:
                    p2, _, e2, _ = step(qr(ns, e), params, n, K)
                    h, r = hit(p2, e2)
                except AssertionError:
                    try:
                        h, r = hit(pol, e)
                    except AssertionError:
                        p2, _, e2, _ = step(qr(ns, e), params, n + max(n // 2, 1), K)
                        h, r = hit(p2, e2)
            else:
                h, r = hit(pol, e)
            assert all(c > norm(g) + u for c, g, u in h)
            assert (m - dm) * (h[0][0] - norm(h[0][1]) - h[0][2]) // S > (
                h[1][0] + norm(h[1][1]) + h[1][2]
            ) // 2
            return h, stepno
        if q < S // 2 and v > S // 3 and norm(Q) > S // 200:
            move = adjust(pol, e)
            if move:
                s, lo, hi = move
                if slope:
                    U = comp(pol, rr, n, params, U, lo, hi)
                tt += lo // n
                continue
        if slope:
            U = comp(pol, rr, n, params, U)
        s = qr(ns, e)
        tt += S // n
    raise AssertionError


def tune(m, dm, L, H):
    a = (H[0] + L[0]) // 2
    y = (L[1] + H[1]) // 2
    s = y * S // a
    slope = s + s * a * (24 * S * S + 10 * a * S + 5 * a * a) // (100 * S**3)
    return run(
        m,
        dm,
        a,
        s,
        rad=(H[1] - y + 1) * S // a + 5,
        rq=(H[0] - a + 1) * S // a + 5,
        slope=slope,
    )[0]


def go(m, dm, L, sign):
    a, d = L
    assert 0 < d < min(2 * a, m - dm)
    ((v, V, e), (y, Y, f)), _ = run(m, dm, a, d * S // a, rad=2)
    return (
        (v + sign * (norm(V) + e)) * a // S + sign,
        (y + sign * (norm(Y) + f)) * a // S + sign,
    )


def lower(l, h):
    # At R=1 compare with X=Y=R=1 at the same parameters
    n = 250
    x = y = z = X = Y = Z = S
    a = 0
    L = 0
    for _ in range(10 * n):
        assert Y < l and x <= X and y <= Y and z <= Z
        top = X * S * n // (n * S - h + y) + 1
        high = Z + top // (2 * n) + 1
        highY = Y + high // (2 * n) + 1
        assert highY < l
        xnew = x + x * (l - highY) // (S * n)
        Ynew = Y + (high - y) // (2 * n) + 1
        Znew = (
            Z
            + ((S // 2 - EB + DB) * top + (EB - DB) * Ynew - S // 2 * z) // (S * n)
            + 1
        )
        znew = z + ((S // 2 - EB - DB) * x + (EB + DB) * y - S // 2 * Znew) // (S * n)
        ynew = y + (z - Ynew) // (2 * n)
        if Znew < l:
            L = xnew
        x, y, z, X, Y, Z = xnew, max(y, ynew), max(z, znew), top, Ynew, Znew
        if z >= h:
            break
    else:
        raise AssertionError
    while h * (exp(a + S // 1000) + 100000) < L * S:
        a += S // 1000
    assert a > 0 and Y < l
    return a, l - Y


def upper1(m):
    a = 0
    while (exp(a) - 100000) * (S // 2 - EB - DB) < (m + S // 2) * S:
        a += S // 1000
    return a, m * m // (m + S // 2) + 1


def replay(l, h, ops, L=None, H=None):
    """A pre-order traversal. Only a successful contraction closes a leaf."""
    m = (l + h) // 2
    dm = h - m
    while True:
        op = next(ops)
        if op == 0:
            require(l < m < h)
            replay(l, m, ops, L, H)
            replay(m, h, ops, L, H)
            return
        if op == 1:
            L = lower(l, h)
            H = upper1(h)
        elif op == 2:
            L = tuple(map(max, L, go(m, dm, L, -1)))
        elif op == 3:
            H = tuple(map(min, H, go(m, dm, H, 1)))
        else:
            require(op == 4 and L[0] < H[0] and L[1] < H[1])
            require(0 < tune(m, dm, L, H) < S)
            return


JUMP = 26 * S // 10
CUT = -4 * S
from base64 import b85decode
from itertools import product
from zlib import decompress


def pd_check(M):
    # A rounded-down Schur complement in Loewner order.
    for k, row in enumerate(M):
        d = row[k]
        require(d > 0)
        for i in range(k + 1, len(M)):
            t = M[i]
            for j in range(i, len(M)):
                t[j] -= row[i] * row[j] // d
            t[i] -= len(M) - k


def basis(n, h):
    return [
        "".join(a * i for a, i in zip("ABCDKL", key))
        for key in product(range(n + 1), repeat=6)
        if sum(key) <= n and sum(key[4:]) <= h
    ]


def sos_box(low, high, p0, b, data, ph):
    lo, hi, p0, b = map(F, (low, high, p0, b))
    require(1 < lo < hi and F(1, 5) <= b <= F(1, 2))
    ph = F(ph)
    require(p0 < ph <= b * (1 - b) and ph <= F(1, 4))
    require(hi * (hi * hi + hi + F(1, 4)) <= 24 * p0)
    require(3 * 4 + p0 > 12)
    A, B, C, D, K, L = variables("ABCDKL")
    m = (hi + lo + (hi - lo) * K) * F(1, 2)
    p = (ph + p0 + (ph - p0) * L) * F(1, 2)
    v = A
    u = B * F(1, 2)
    r = C * F(2, 5)
    t = D * F(1, 4) + p
    x = p * m - (1 + r) * u + (t - p) * v
    Y = m - v
    Z = Y * F(1, 2) - u
    field = dict(
        A=u,
        B=2 * (r * u - t * v),
        C=F(5, 2) * (t - p - r - r * r),
        D=4 * (x - (1 + r) * t),
    )
    same(x.derivative(field), v * x)
    same(Y.derivative(field), Z - Y * F(1, 2))
    same(Z.derivative(field), x + (F(1, 4) - p) * Y - Z * F(1, 2))
    G = [
        const(1),
        x,
        Z - x * (1 / (hi + 1 - b)),
        (m + F(1, 2)) * Y - Z,
        r + b,
        t,
        t * (4 + m) - x,
        Z - t,
        (3 - r) * (r + b),
        t * (12 - t),
        Y * (24 - Y),
        Z * (12 - Z),
        1 - K * K,
        1 - L * L,
    ]
    if ph <= F(3, 16):
        # q is rho+B here. The true q0 uses the smaller root b0.
        require(b <= F(1, 4) and p0 >= F(4, 25))
        require((b - F(3, 100)) * (1 - b + F(3, 100)) <= p0)
        require(F(3, 100) ** 2 / 2 <= F(1, 2000))
        Z = b * Y - u
        q = r + b
        G = [
            const(1),
            x,
            Z - x * (1 / (hi + F(4, 5))),
            (m + b) * Y - Z,
            q,
            t,
            t * (m + F(4, 5)) - x,
            Z - t - q * q * F(1, 2) + F(1, 2000),
            (3 - r) * q,
            t * (12 - t),
            Y * (24 - Y),
            Z * (12 - Z),
            1 - K * K,
            1 - L * L,
            q * (m + F(3, 5)) - t,
            Y - q + F(3, 100),
        ]
        (a,) = variables("a")
        c = 1 - a
        P0 = a * c
        t0 = D * F(1, 4) + P0
        x0 = P0 * m - (1 + r) * u + (t0 - P0) * v
        q0 = r + a
        z = a * Y - u - t0
        flow = dict(
            field,
            B=2 * (r * u - t0 * v),
            C=F(5, 2) * (t0 - P0 - r - r * r),
            D=4 * (x0 - (1 + r) * t0),
        )
        diff = lambda f: f.derivative(flow)
        same(diff(x0), x0 * v)
        same(diff(q0), t0 - (c - a + q0) * q0)
        same(diff(z), q0 * t0 - c * z)
        same(
            diff(z - q0 * q0 * F(1, 2)),
            (c * F(1, 2) - a + q0) * q0 * q0 - c * (z - q0 * q0 * F(1, 2)),
        )
        same(diff(Y - q0), z - a * (Y - q0) + (c - 2 * a + q0) * q0)
        same(diff(x0) * t0 - x0 * diff(t0), x0 * ((v + c + q0) * t0 - x0))
        same(diff(t0) * q0 - t0 * diff(q0), x0 * q0 - a * t0 * q0 - t0 * t0)
        same(
            Z - t0 - q * q * F(1, 2),
            z - q0 * q0 * F(1, 2) + (b - a) * (Y - q0) - (b - a) ** 2 * F(1, 2),
        )
    else:
        require(b >= F(1, 4))
    values = iter(map(int, decompress(b85decode(data)).split()))
    poly = P({k: next(values) for k in basis(5, 2)})
    residual = poly.derivative(field) - F(11, 20) * r * poly
    gram = []
    pivots = {}
    for index, g in enumerate(G):
        keys = basis(3, 2) if not index else basis(2, 1)
        M = [[0] * len(keys) for _ in keys]
        terms = P()
        for j, y in enumerate(keys):
            for i in range(j + 1):
                z = "".join(sorted(keys[i] + y))
                if not index:
                    pivots[z] = (i, j)
                a = M[i][j] = next(values)
                terms[z] = terms.get(z, 0) + (1 if i == j else 2) * a
        residual = residual - terms * g
        gram.append(M)
    require(next(values, None) is None)
    # Reconstruct the exact rational correction in the first block.
    factor = 1
    for z, d in residual.items():
        if not d:
            continue
        i, j = pivots[z]
        h = F(d, 1) / (1 if i == j else 2)
        gram[0][i][j] += h
        factor = lcm(factor, h.denominator)
        residual[z] -= h * (1 if i == j else 2)
    same(residual, 0)
    gram[0] = [[int(a * factor) for a in row] for row in gram[0]]
    for M in gram:
        pd_check(M)
    return lo, hi, p0, ph


def bridge(bands):
    global EB, DB
    for left, right, start in bands:
        boxes = []
        for a, b, l, h, data in TILES:
            if left <= a < b <= right:
                require(100 < l < h <= 600 and l >= start)
                boxes.append((a, b, l, h))
        cuts = sorted({left, right} | {k for a, b, l, h in boxes for k in (a, b)})
        for x, y in zip(cuts, cuts[1:]):
            edge = start
            for l, h in sorted((l, h) for a, b, l, h in boxes if a <= x < y <= b):
                require(edge == l)
                edge = h
            require(edge >= 350 and (F(edge, 350) - 1) ** 2 >= F(2 * y, 10000))
    for a, b, l, h, data in TILES:
        require(any(left <= a < b <= right for left, right, _ in bands))
        EB = (a + b) * S // 20000
        DB = (b - a) * S // 20000
        require(0 <= EB - DB <= EB + DB <= 4 * S // 25)
        ops = iter(decompress(b85decode(data)))
        replay(l * S // 100, h * S // 100, ops)
        require(next(ops, None) is None)


TILES = [
    (1000, 1050, 119, 125, b"c-muNU}Rz@9x|}7Fp{L2SmTK`7^n^amx2Mc"),
    (1000, 1050, 125, 135, b"c-muNU}Rz@1R0o^S%8R<NOky)WMIK<5DNfc00CS"),
    (1000, 1050, 230, 270, b"c-muNU|?io20|t#1{M|w69j=As01@il!XCP1j2yx0U2fht^"),
    (
        1000,
        1060,
        180,
        230,
        b"c-muNU|?iohC(I=CT12OLWlq%R1B{&m>MKSV139+Sdfjtv<N5<09IiELI",
    ),
    (1000, 1075, 135, 155, b"c-muNU|?io#ts>nm|1{`kxW@AgM|f&iQO`&VyHrFMl!(VSpbse0j&"),
    (1000, 1075, 155, 180, b"c-muNU}R#3LnbB$2n$HDfDsah5sNYw7B~aNAc!ug2`tDmNWuU`9|0r"),
    (1000, 1075, 270, 330, b"c-muNU|?WmVg^DcCI%K32$PuwDhA=RK$XCFC>*?UIHdqN`2hj"),
    (1000, 1100, 330, 525, b"c-muN00KrPW+rA92#LzUCq=F{1RpE~VIWutA#7q8LI9Vv0hR"),
    (1050, 1100, 119, 125, b"c-muNU}Rz@1v0R(Fp{L2SPO_X7^n^an*9N~"),
    (1050, 1100, 125, 135, b"c-muNU}Rz@9WXF4<AN+WB^YsQ0zn3_UKR$t${1L18^Zzs*&_lF"),
    (1050, 1100, 230, 270, b"c-muNU|?iohC&7w7AS`WCW;V%ir`Yg0st2&0Hy"),
    (1060, 1120, 180, 230, b"c-muNU|?ioMnDE8W)>jACWfSt37;~!I&@WFJ`1Wek`W9bwE$ch0ZR"),
    (1075, 1150, 135, 155, b"c-muNU|?io#ts>nm|1{`kxW?>Wl%1Zhuu!79;jMuCNse0Spc5Q0lo"),
    (1075, 1150, 155, 180, b"c-muNU}R!Og$!_t1&qKP78ac9SP*KE3}a#f%Y)@m^&*J_07!HJD*"),
    (
        1075,
        1150,
        270,
        330,
        b"c-muNU|?WmVg^DcCI%K32$PwG0mgvPEHFj56oB-?Oo9lppmK0a0RTnZ0UH",
    ),
    (1100, 1150, 119, 125, b"c-muNU}R#Z3SeMjCJb4KQp8A%DhOm?VPRk-S}6gQEC7670=x"),
    (1100, 1150, 125, 135, b"c-muNU}Rz@9WXF4<AN-Bq!@9_K_CNIKMMl^g$ykCi~`C60PafyC;"),
    (1100, 1150, 230, 270, b"c-muNU|?io216zW78V#A$b^dnAwq@)uAT)UkE9wZ$^rl&x&Xx"),
    (
        1100,
        1200,
        330,
        525,
        b"c-muN00KrPW*}r@U||8XSfBz3K3D)n5-x+vMU}%Ng(L}<Le_&K2(<!T3_}P2qnH7v",
    ),
    (1120, 1180, 180, 230, b"c-muNU|?ioMuH4X%q&2JA_x^jQi)d?k~&Ofm}W8KR0IHS9szC"),
    (1150, 1200, 119, 125, b"c-muNU}R#Z5@29rCJwR?rHGMO<CvHkSXdYsNl;8cEeimXZvxQ"),
    (1150, 1200, 125, 135, b"c-muNU}Rz@9WXF4<A*GGq!{sQWdQ4DVPGUe5gs)REGz)~Zvr;"),
    (1150, 1200, 230, 270, b"c-muNU|?iohCv1v7E~TW5=jaq&Va;$G7*Xqf*=+EDii?S"),
    (
        1150,
        1225,
        135,
        155,
        b"c-muNU|?io#ts>nm|1{`k&rAtz<^gX4oMak?2ckUQUPJ0IgW{m0Yw1|0Ptl3C;",
    ),
    (1150, 1225, 155, 180, b"c-muNU}R!OhYWCv1&ok5$f}vJs$*e6H<AG^1ESzYFhLD~hynmr!2v`"),
    (
        1150,
        1225,
        270,
        330,
        b"c-mFUQ4#<!1Vh0zasM+nT4or2)&l^C@(@&bzoM>>R#ELy^LckwZ){CmLJR>D",
    ),
    (1180, 1240, 180, 230, b"c-muNU|?iohC>D>W)>hq7Gj2q5v>kcA%;41!%$6va{*<s0bK"),
    (1200, 1250, 119, 125, b"c-muNU}R#Z9566369-v{Qp8BCaZJn%EG!I+L@Onrk_7;L>jJ$"),
    (1200, 1250, 125, 135, b"c-muNU}Rz@3otM-<AN-Bq!@9_K_CNIKMMmRQOXzzssI27wE{%"),
    (1200, 1250, 230, 270, b"c-muNU|?io216zW78V#A2!TB8QXmPK3``W8QV<IOCPDzy"),
    (1200, 1250, 330, 525, b"c-muN00KrPW+rA92#Lx8^RUYh&;??%AQ%i-1+l3kMi~Hv?*V!"),
    (1225, 1250, 135, 155, b"c-muNU|?io#)K@4#ECI6F);vTfC#%eP)SCdG5}0?0W|"),
    (1225, 1250, 155, 180, b"c-muNU}R!Og$zv0EI@=y99;tz<xEg904Ik4-2"),
    (1225, 1250, 270, 330, b"c-muNU|?WmVg^ALFwFwt!Z@frR4IINIHdqIqyY8"),
    (1240, 1250, 180, 230, b"c-muNU|?iohC>Dx79=hUvK&H!1xXLGD5f9_04II`+W"),
    (1250, 1300, 120, 125, b"c-muNU}Rz@7BaA~Fp{8_SfdFU%K`v^dI6I"),
    (1250, 1300, 125, 135, b"c-muNU}Rz@128Z#<AyAFq!{sO1VIL{eijBsqLeWbQ~>}71_DF"),
    (1250, 1300, 230, 270, b"c-muNU|?io216zW78YbST!I-%h6SM>E{LKS-4p;PT>#Y"),
    (1250, 1310, 180, 230, b"c-muNU|?ioMnDE8W)>jACPutMWR+;@n9vPl!ZZjf0sw2v0ci"),
    (
        1250,
        1325,
        135,
        155,
        b"c-muNU|?io#ts>nm|1{`2zdx#z^e?eBz8wI;4p%L1)HOws#)M_0ONWB76",
    ),
    (1250, 1325, 155, 180, b"c-muNU}R!OhYWCv1&ok52-QG<M;*GcFr_Rka0WINU|ALbWpe>y"),
    (
        1250,
        1325,
        270,
        330,
        b"c-mdd0SW*x2m(N7{{PJ@GH9b9&I$kyBa2`tdr4k(Na1l!2e$BE_@Fiaqm2tp!T~7",
    ),
    (
        1250,
        1350,
        330,
        536,
        b"c-muN00KrPW*}r@U}0irfv}l@92SH)iYQnZNihpd0LFzHh%5`|;FBVx55#6cFtCbY2mt`jZ2{W",
    ),
    (1300, 1350, 120, 125, b"c-muNU}Rz@9x|}75TTxhSVIXJ#{vL%YypJ"),
    (1300, 1350, 125, 135, b"c-muNU}Rz@2QV-(<AyAFq!{sO1VIL{eijBsA`~$aQ~>}58v;T"),
    (1300, 1350, 230, 270, b"c-muNU|?io216DYgP8>`#>~XP0uyIJC}l>7f)v2T5vsvV03`MR&j"),
    (1310, 1370, 180, 230, b"c-muNU|?ioMnDE8W)>jACPutMLMpKs2oi!TVS*|E0B-sLZv"),
    (
        1325,
        1400,
        135,
        155,
        b"c-muNU|?io#ts=k1PhqJrv|8k1(zXEX-1N@GN7p<XdprZ3k#e90Oace6#",
    ),
    (1325, 1400, 155, 180, b"c-muNU}R!Og$!_t1&mO*M5%^yP>g1RDP&=RGZ?WL1(sz20BGL<Xa"),
    (
        1325,
        1400,
        270,
        330,
        b"c-n1@Ne%!Y3<9z6|2Nwj(YT}sQf2}Gv|wJK0@94#W}_t;a1h}ER(XguVfQb3%HOrC4tWj%bN",
    ),
    (1350, 1400, 120, 125, b"c-muNU}Rz@9x|}7Fp{L2u<?WpWB~wuiUE%"),
    (1350, 1400, 125, 135, b"c-muNU}Rz@128Z#<AyAFq!{sO1VIL{eijBsqLeWbp#}g8lmbZ"),
    (1350, 1400, 230, 270, b"c-muNU|?io216zW78V#A2!TB8QXmQJGU$3Bs(~b25m-F{IamP#"),
    (1350, 1400, 330, 536, b"c-muN00KrPW+rA92#Lx8^RUYh(uFJqVzNMOg0K;SScHgD1^|nR0fY"),
    (1370, 1400, 180, 230, b"c-muNU|?ioMnDE8W)>hqh%qs+u%IbnVL|6J5LST@K$c|z07yy!Cj"),
    (1400, 1437, 270, 330, b"c-muNU|?WmVg^G778WEXOc+HBi&~gM2%iOJ9*m2^!7T*<OyvP7"),
    (1400, 1450, 118, 125, b"c-muNU|?ioCIzxElB$|gz(BNRL?~gP)IkhXa0#(t$iTt^0Cx@qMF"),
    (1400, 1450, 125, 135, b"c-muNU}Rz@3otM-<AyAFB^mL_f*=Ff1QrHHqLeWbp#}gIk^)o"),
    (
        1400,
        1450,
        230,
        270,
        b"c-muNU|?iohCmh=i;01Sg#noZVMD~RNB|+K4zLJR7)U`$6ai$#EU4;%1OQ<E0Z{",
    ),
    (
        1400,
        1460,
        180,
        230,
        b"c-muNU|?ioMnDE8W)=|5f<=@CNhuRl2w53S6|#wF%9zki!ZZge003xf0b&",
    ),
    (
        1400,
        1475,
        135,
        155,
        b"c-muNU|?io#swKb1Php8#G?kNf(4f`P-#ZuwE_VHiacSXaHwZt0RZN70u}",
    ),
    (1400, 1475, 155, 180, b"c-muNU}R!Og$!_t1&ok5sA`$;s6;XrhdLHC(;)VOWmy1b(*a}"),
    (
        1400,
        1500,
        330,
        542,
        b"c-ozfTM_^e3<INj|1;|&iZSB@KiiEIV5dos3+d_r)l_1Hg_{h^0zHR%&rLJ+Qf6uN9A42!kDnzL+-d+176Ky",
    ),
    (
        1437,
        1475,
        270,
        330,
        b"c-muNU|?WmVg^Gd1{M|=8_0x-qlhseabWULF({t}ZX!egDh=bH@{l<IP%{B9",
    ),
    (1450, 1500, 118, 125, b"c-muNU|?ioCJi#Mu#lvOg?KB7H5hCp1%QE|1=MjTFsJ}zSp$R"),
    (1450, 1500, 125, 135, b"c-muNU|?io#tm5*@ynqA20UtUO5nGj31lb>es{pt007B^0s8"),
    (
        1450,
        1500,
        230,
        270,
        b"c-muNU|?io216zW78V#A2!TATQXp}h5(sgy5m0j=l1L(O0R|SR5@d}m=z39%0RV^C0gn",
    ),
    (1460, 1500, 180, 230, b"c-muNU|?ioMnDE8W)>jACPqLZ6HFNcvKR|o1rxe4Oqg~7l>-1>gaJ+"),
    (1475, 1500, 135, 155, b"c-muNU|?io#)K?5MTr0mSaf0$!frDYNIMI57eHkIp|%0a"),
    (1475, 1500, 155, 180, b"c-muNU}R!OhYU>2EI`DFLmXWTcI8k}04pc}=l"),
    (1475, 1500, 270, 330, b"c-muNU|?WmVg^ALD9yygz`}xE5GD%ZfSFKrFb)GM7gY|Y6aYwO0U!"),
    (
        1500,
        1537,
        270,
        330,
        b"c-muNU|?WmVg^Gd1`x%-!omU*0kUDTC}MCeKpk+^Fr^4S1BwWmQ7}_bB%vGtUTgtM",
    ),
    (
        1500,
        1550,
        115,
        125,
        b"c-muNU|?WmVkRFluprnhjO3fbLXI;?w-9U%wEzQ2Hk0Zxy1S8u_&_8rvVgJ6NcFTptdT(D0I#M8X8",
    ),
    (1500, 1550, 125, 135, b"c-muNU|?io#tm5*@yn4881NW~Qv$yunLviJ;CC!s4FDwT0%`"),
    (
        1500,
        1550,
        230,
        270,
        b"c-mc#0S*8l2m(p_|C?K3>uhcq2%4l3S*1BI*>91w0Wyi18DdAV?DZSV##T_g`QUB0xEx_afP_Bbec(IKY#3-=g-QaW",
    ),
    (1500, 1560, 180, 230, b"c-muNU|?ioMnDD-!2%}G#et$M4A=y*DnwF=sSJy0Xo_H(0CQylb^"),
    (1500, 1575, 135, 155, b"c-muNU|?io#ts=k1PhoTMhz~57{Cg!8v&KWqZLIRVIv9X000UN0zd"),
    (1500, 1575, 155, 180, b"c-muNU}R!OhYWCv1&mO*sOp)psfBXTjmD!Che{R}I0FEKi2;)"),
    (
        1500,
        1600,
        330,
        549,
        b"c-oyziw*z~2t4Zlzu8qYOvA9%Jp=5OD*P3;pvuJ=qD(4>M?GmwdyxhPb`(+RWb>o7m9A%2zM2Q?w{|NU)&Wv2i@oMvVhv0R1Gx",
    ),
    (
        1537,
        1575,
        270,
        330,
        b"c-mc!3km=*2tr-+{%4*Ax-o*jPXmBed!o=q38Xq@-V<pq%icvSnQ@Z>LNk9X|NLy_=^YMn`~hk",
    ),
    (
        1550,
        1575,
        230,
        270,
        b"c-muNU|?iohCmi5iv=bG6<}e&5P<1nVgOMLED#bx0hJ-lf~i0#fGLBr0Z0D<Bm",
    ),
    (
        1550,
        1600,
        115,
        125,
        b"c-muNU|?WmVkQ?dz!)rW1|t>CBFAZ@I{<7A6#)au4j|Qkbay8U@nK0?oH4MF9%~FNBqR)=VuET}0H)aoy8",
    ),
    (1550, 1600, 125, 135, b"c-muNU|?io#tm5r%8~^b@R*5H0*6aMfB~!zzhj|l03{UyX#"),
    (1560, 1600, 180, 230, b"c-muNU|?ioMnDE8W)>jACPutMB$a5&n9$8)VqjsxPz?ZMTme}"),
    (1575, 1600, 135, 155, b"c-muNU|?io#s*oiinCx-j;WLdm#GXuIjm+wB>-Q*0a^"),
    (1575, 1600, 155, 180, b"c-muNU}R!OhYTQs1xzqvkps%GplgE)V;2PgF6{vF"),
    (
        1575,
        1600,
        230,
        270,
        b"c-muNU|?iohCmi5iv=cx5Wp0HFqoJaKr{mjPzcNb(=b&qS%?yl0tksF0su?W0W1",
    ),
    (
        1575,
        1600,
        270,
        330,
        b"c-mEqK@I>Q2*WDw|8G`|ObG|lrUMu;&jtBVAn8e|3d?k!?UnONd)eeo3OfC;0AxS`Qv",
    ),
]

INNER = (
    b"c-lPO36kVUkSo}$@B$&i%}Cn)FIIRk&zkw&U6~o-PTHai6bk*j?tL8hyYKt`ZhznTzTY$6=i2_xagMRy{(4;JJKt-*-~DZW?{S~|{e0({AKKqJ"
    b"@BFXp{kHFX?vbAy`N_Hc9pih?Z=U{n`<wUtp5vNhd%iipv7hriuYAvO@5j8J=Q@sKJHBzf<IW$?Bj5C0?|Yx$_3hs`w(~fiGr#*?<GHuL``W+z"
    b"_|9*C{NX+iPx%hNdF<!2`=}#d`0e@pd5+_Iw*2yO9@iN2yYu`{UT_}sy}#q#@)PI&?B~19c|7m4AIBK)cF)~s9eY0a`JOZXea+|doyYag=Xg)A"
    b"^*6?M=Xv)tk9r*EdE`^CvF}zXOR+!4@n$8mO5>Z?J+FD++xcZV=R5Xezqh=2zIBXydq$S<-hK1C=f%H$&v)hN@;&!C?(;duef#Khj(5+8WNA-Z"
    b"wSUL`-JW>g#<k~hpRB^UUEdf_c6lDz?kvfd=ezRSbIZbKX+|C^8}K*YEKN2iZ~lCFzVq>Lmo>DfS=emno0ra(=AoW@W;vg{$=@;ap);@d%q_2W"
    b"`igx&w_{{;^HTm-)-WG&dEoaxoU%Oc`CQrVtVBK|AGVK~gOu~&>vEp<BmZyDsmZ%%J->5Y-;*`Wk7o(8pU>=ZICFHLD~ppo%TkYfK6%hLzm-F@"
    b"&wRy^<Fe)JABQ$;?VGcwPSE#Rn=JLnqFK;8PdeUw`<wqY-s|yBS<bwNb<SDZ^B#Ln!qKC+XPI&wpKRDRa<;Ry&-3nCv&+V3kB_`ow(@a!vS|B}"
    b"C(EA>x8XeRJEtY<;Y8;M`eg6>=BQuUne0R^(|25#wb-)9bKI|AeSC_8m#048Ydi9ZPfpWy<r#B${>GD^%1`HpXJI^OPF$XF<_mHLb7}Hcc|}{8"
    b"t9!h;oY$9S&R^utW+$FIXU1*MirqOJPj1z{WxuV{{AP}e4ak|jvi@&=D#zo<9m@Y3`G))HmCU8vXYN`L%azNJm3Vf`oQ-+17diZ&O^<QO!O1Ut"
    b"Th7Nla;1-)$~?g1Ebg%hS>jy5T(+!8PG<g=DLI~4jF^{Pc3+sYmF+r?+@yRZ^D(me<9UxQNASGtr9a$Ri`<6sWMTH6@^Qxy&D`&tvKYG@nPX&Q"
    b"Z!dBA-F+V0lY5{4iP`aJ*_+(K+p71T#ANkCJl*GfLG~?MbL3j?4(FN0VYx<*-e4;803I@zGEbN#$;EIVcdPas`SBdjoSOTx9Orj#`SO^veDR1`"
    b"$n(brWS?T8V#xDFS8VrTWAc|->%7u4J;HXeWqFOf(zx8IH$T4TO1<u5KA}th&2QcDT*o&KASNUR@yyltX4}2zsKyrLq>b#vmEFJZe4tJH%NgM$"
    b"a)@Gg^9^TSH%2V)kl)OHjJ&Wznf1T6=~QRk@?y`Ht&cJKV!^Wa_lUXqyk-76rs&8U-A>nOMX&sSbLU7nuAI#|<`pw_eOopuhb_;RQyia?3lY<N"
    b"aU)hE?>=%;W}MjWY0h|!=gN=ffomt@8scTf+}_;NEE=PiUCc$a39*0o!`<ckdULMFp^4e&wz6~iw)}2>CWk6#H+C=o?4NR*p4&Z(Yst~svl{vC"
    b"{PE7_<STPgbF<@}@=ae%N>(5yHm7u+&O{8^6`z*1&3SmTjal8;s{Cj6Y|nOQ{j)l;0C|)g_C2?R2|0Fm?w+<HYx`!cc4oT&ns<wj%Ez7`(|n%U"
    b"&D%xsvuBQ$J&I$<PsRD=q1@U0(fx=++Q0hZoQ3?$=X|?(laY40xb3)cm*$L_$ns`UW-iu~#o8F`J@z`Qds^R`&{)1~o=*{p%-XTRjKwkJ{c<~E"
    b"AF|^)`1zZ7x9h!qNtWU{dGjnl-Y-_-6HU09JWihF&C0T!IfXGGZ!Byaz;;;VoWIzytgbc48pfac(H#5T4Y+bnVngC`b0Twhw`_1sU(V27r}bp}"
    b";$9PrxIz1syEt4T&z*(KiONOI>-GM=dFh<Jyu_Qcaa!L*VR6H`TCvIbhCNGqIEP=%ZT)Vdg}i4Rb}aqgE1RR21&DDGmDsNwfp~%1*4?V)T4j?t"
    b"fLyh+cVLgfA79ofH$eE4{r%kiL`hlED+`}3;-TI=O+GDKoh^!)&C9$@S7Hq(^m7pt3&xf(*)tY=%l}Obbu&i^8?uN`UNisph#?XIWR)L2B%771"
    b"nYXMV+w#*qZ@ftM{J63d2ggwpnlH!$WOp1!2lWyNS&lqoY$yYr@WsU*vB%kl+`~h#_0Rm}HSz}Ih@;$iqnAm}cb!@Kc(GidR}`DbGsgDLLR@(w"
    b"UvcIv9OvcPv(1TOW94IkvQqJXxdkV?kz<wPA!g*yvNQ2KyVzvy*db_q<63%LbIM(7`y+UXt<H%^+~a}cv~r7IXEmYt$KsxA-G>n6VoUemN5&OR"
    b"-Z=+kGO>rZiM7aGImL*d;OBJwES%UNn-x>VZ^nYfbmv|2KF&hUY<}I5u=bbJocK9`U-oazTr=@Z4)?}9#<+YrfC(u#W+8?wrr}uU-$H&O8^OKj"
    b"%{5KvwH-Y`S+J{NaN_x$8LT^g?OWC-@xtxCU(9lX`0Q3p!_(WHFNqyH>bs>8Tz5?T)|fjdGVdkv$bFxuOE<ZVzr+U4a!v)uoK24nv2&s-kzp2!"
    b"iOp|%sC<;2%7vbm@=rLDSI;NrcQ)oQCnq;an8yYs9L>*uPGNs459yA@%J13Yi>b){h<S^*$#Q13;?Z-N9P)UDnDDqW*CIYKrr9A$HjwpC*pkR}"
    b"tUyQfdNg|2EpW1jdFRN*X<S?UjhD||W%~1flEQtr*fyRqL8fdfR&}$!tmP>MO9UCSan|_cF6C#R-V?!L7UgRg9-}vX{VgQOHh!ZEl64<UT;A<j"
    b"VOxG~SZm(@bwcy!6*&2)c%Hnhd@ZZY6y-39bYdtZF201*J_XZ)!hC45wAi?vF_fch;*$hxjkcTD<X*`8UgvaA=);^`Zcbh=-YA><vg<paHg8@z"
    b"XCNmd=Q|s0%@fJxKRJQkG`{JQg*HZyWzAy<dSVK*r~H0wVX}b4@7cO<d{(m=N>0Oc23-3D8K-ZJCr{uLFPH7jnLlsgsLOD3r=o|vdp4sHM64Kp"
    b";%Hssu$?JR44s!v#{JA5(o4?g(*DU#KWTv9^Qj{r6jKxbxFvMR_Qz_(lyH*qTD=OxqDj)TpSj7q{5GLaj$nR5a(FZ`Ncb-MZ({3RVv}RkS)_O-"
    b"p{-Cd*C`v8OXGc$j?YFVpS6iwO7`U)9*-s#&(FP1m#dO!GWYmOI@?4lrqv;d>CJz{wbhl$V<cd?Dz8L-zWJpX@tj(xfJqy|_NT@%f16#)jX5~("
    b"{IW}(myb6)W2>{JLvRuEcnb*PW<EY|O0aT{6Uf8{9vs3U+!i6^m^%vhCP>Hu8)Bu4k9U$~hjGq{!3BkkMQ!SJi&BqT$E1HTV|+-ibnacA@Rk|x"
    b"jar2b-u=lRge$q?dG&mllbXyTKGXF~kg(-PM9^%%v_H-yX7-cho*Ppg)AQM#Jaw*l-aJcmGGkXWD_8Z9x+N65*Fp~|Yy#dXF3SS#XXAt%m7KTO"
    b"9w}=LPRz|SeF{q|WJ`qf)bBqss~k(Nj6>g<sw6-VgDkO2pBQjwo+K%DH2Fe~U6!*T&LcxQL?Eu+^rR;z8LyIENmQ1tZ(I(IxcFt+<0ll!Va?`k"
    b"x#*8GoO>w0b*6LRb9oXcBnpjb%;(7m#e{>$OLV?-B#ER%2n=nU6t^rC$&FxCdRB9<r%)#5`0LU!0CA?@%htlA5<_LP<RmL9&Y6fgAI|2plHxs{"
    b"G$$r+3oDZ7ow+|bf)^(mM{_?in-N2h|B5@3KIL3+k4e1YP>H2tmh$s)ZjUn_yBG_RXG|0&qRA-{TjqpFRk8(~j&l|Ro0UscdkRxxaC2&to7{dg"
    b"$1AIx3zi!n?~;WC-o>_D&GvU`We#W-mbZ8Xa(R*AE)5_XTa)(~O~}RcPr<D0N`6U{aLbbt-OuLc2@h|PQI`5_;(WT<8<QzKfunSvoxyj4UXtw`"
    b"O~Mj33B(gfbcLA!r!+gmBgC0+-19HJ$hibE#IAfYsoW~3`(mMEfP5SW7<ZYk&SJsY^5HSex3$a(iV4i;j{YD>r3pry=fz#cMJLv~VWF~qcQ3a+"
    b"o7vbp=R$xyL1rwAa}op65YR=CP30<rP7?v=v>hBn)+DcV08@C>+^pD-gpNmjNFL#2_CKELWNX}qSh84paE`nDN>pQZo+74M|0JJrZn?--E{l3B"
    b"Gz<EdSDpFqQ;aZYL);i6Yxx$I1>{QNa=EjBIWS^_EXoBpl6K2rb2n<C9N~DHoP&qaIsB5HOFjdiWN1EU6&qFn;S~Tf*IB@vAdv9NU3bCcIcs+F"
    b"EcH!$AM*i0W~=gc<BRLI`2FvE$74OVoZ8r@`11Tu9xHZk7Tgp#a)B{FwP`tGlex;K@37y$(>)kqi2PM-OS~H6ko7rWuvdSAi@qD}-+adBIEe+a"
    b"yNB>1ugu_hse~_adNB_<-?^yY%I>|s=x<$v1X<ZHfJOXl{baU3!F7CDqsT*|wql?di!63-e|8cOlgBSG$X(?)Wc`ZJ<QJf_f`}O1>`yL2Zr%+{"
    b"&Z`#y&s_#tuRt&MXBNT8@}KP5w|A2-@5NTb7KWtv<H4Y@cOm9S0GJ!H@EO*`!_2z|%1JyWFFB+$!ELwoJ-?!>zAP)8hk%`az}Ia4(fr5z=UOLF"
    b"2eZ3Qxe8efu}mI+a@V;Ju>&zoT;`PpPh60FzhkPCe8?$JnTu?iDTKP`7Vb7a(e4g7Wm7(>e>NkV6K`|4CagjZMcziZz>u=7399z`jD5xA$uzUR"
    b"j{7cxgv`Zw>_>6xL`exdKA8zn=mogiOK?yAxI>2~Ncg&nWBY3c7><y)e;Ay6eLo6_k>EAY0YKRSs4+S5<axi_krD6O=o4r>dV1v2JCM+39cnBd"
    b"A-|LRk^8zcZaLviY#ylEU#w-8Kk<b#o3&yc@;1D!x<-pV(8?}mHY+CRWfNk~-d>3sz8w}BE7rP0eld?%lp0WUE-*{pTL6Lyy+H&Ycjs*q3A~Q8"
    b"e4UxS7OM0D4igb=`4+30Fx0xdbpSc&uR=s4`fDXFtW~Uq-_B3uMxQVZs6YZg3kZ<<iV)@Xu6~KkC&%OY1xD}DLPl&zUaKx0oM~g@nzFeMFR+Oo"
    b"AY-tDxD3Une|a>Ak&_;?Y=axS7pclg5ytG$#4qn&N089qQ@M)i|3Cm!Zu@qP66NH<9`OsyIoa!@IBgQ@TzVEhhX0Xr7g~7S{;Wgp)0Wp5&JU9l"
    b"Uz0;{$dud-ZYR;*v{jZ;vYku1WjXVq%)<j21Wz3R46tTg@z`r^5+TQ|<OMIjBBs*gXEPIkxRq1JsLYX{0DH08ulgF)EEgdkbu#q%^qjp*<x8U9"
    b"9Jx{XB_)8j<#TS(TrS#CTs&UkkQoCX<vcE4BEz_xT;5Gol|b%(?#BPIB@FipL!LqsJ|zbw%heM&91a<hq&E3Mtk~1sGjEir`Ia$HMFFKCAWULG"
    b"24M&vV!+&h9Nd_z82@c5Cp~Y2iY8!;vbXoL$1>H4`F4i1hciA=2rGB_nteb02e3+BN0~#Co&-hl^68%vS4i7dZl@9v{|x_l>Q#3^^D7T})HoXw"
    b"#Yh0Dc%WSo^-=t3<Q;1cP~8jX<*??8zY3!^C=tB4p=eaT{N*+GM({b>S>Y)dP!Y1tJcJYYI`cQD`q;_=^R0hLJby~jVw|!JVyTtIoDBk+F3+Q7"
    b"m#H*)7X`bLIOext2?=v!SUr&sjNeu&&CkaG$i#E83j0i{#lgWTs9p*fd6InC=XzWPs?;^+-XF=+CxpI5p;^aA^!7HORF8>gpMaLUEIT+_D;u(i"
    b"H@R2*s{&z?#zgU)<|SP17iAIn>TG61Y4=DeQKh4`isoXqSW`N=YGE-OZ|&nzEGbF%w+fR<0S^@smm>#m+M`X76%Qc=sJV*uoTB?i2-j6;VieBE"
    b"gPq3;ud)R>2RVZ|eJ8K?sdgSK`HJIaSJknV=T0@N7e3N&Of1uM2*_lCXMG<N@QEpfu5r3YD=pID*sj?+Ywk?8WZ1fUlbGi~G{Sk7wa!7z!Te6f"
    b"GZD{Qd!m|{olN?gXUb8I5s`l%Elw4F-j!8GB8XF_kd1R>lgY)5=H`e=a{OY`AnBv9K~8MeGIxS4%;Ttk?9i{I*#OT^;0VEUxCNwnM<`5^fTJl-"
    b"lTJi|!b0<G<aEYwB{G<By0?&P{@te96|vDSFU(S~T}k9~pYE0(6F+8aVlHktaSn;NEV+?fRLmskdY@I(uA_fiqf`ft0UdQwLy5QuL!ywA(|-Dl"
    b"aq>AMYq@gO9j)DaKZ*)30s!Oa1BwkeWV`4?3A#Q!9$gtSzbE?zEuSjViK?c+{x1*Bw89ZuWsQ%^5dgKra)m_638iE)8lQA$QxeSGliJ1J=l+X_"
    b"#BMKNHFK|v=_W48_bCx>Ek2&tTCJpqaU8LvGH;9yw(xGSQ!^<gD8!=}e~IiGO(!JkA{?qWUkuI#3Y<;w-M}2IQ5FE2NvpZ1+G)!P&i<~(8>0nK"
    b"6XQY)^Bt<*!-A>B#d#%fhAOJF9%F5(^PYW^7RyHBsq^~03Hzqd#$9>heD}*WwaT45S76F(J@r|wk3Ng4@xTzCM%W53CrtAO)Ew^gfQ#39th6lV"
    b"zvZKIz-{-dhA>xKne9}=p1lE|wCyUa{lS71`J1}t|G5phi(`eZVw+X*W<?*Bx9kTjBHMI`Cv)4gGmrEyA@s8fCAX*<TDXat2KRh#>|2af!i~Zn"
    b"jXS@3hvWs>zC;h)Q)06@TaS;$ySx2O7$hdH_t)GzYuH#SC!!Tg^@&5&l4ozo*Bty3y6{BVV|9Y*C4@&#830m=>JVCTM~_PU3%_A)aUo#hEkoSv"
    b"+~;G<M9Ah1nbZ^uzK$u_U;r@y+28Rll(M-^eqMS8EX~e{mGZg*BxvXvW5I`KEn!IU9v))B<lg3%?+F%~Ko8ek{>pirF_4NYcvGWL;>s#lz6dcD"
    b"yKlGHL_XRi11LOX<w^=N^!;erQGCdVz4DZcb-|OGJZw(6>PcQSh8A+6MwujO%0lB#tXJ|H8Cxk8^Db<iC%;Q9_==VOPJY6z6NXeimIwi4aU(FP"
    b"Oe9c;FW=AAL;Zr#)IqMZDg51wslJ^&5+EBZk{oE|--($O9qvVc8l}42>qcdf@7hsS<%Vy6xv5{i*WJ(89#}q~uvTV2aTk1L!adm0(dhN>b2o|v"
    b"#imNU@+%X*rQGdajqP(N6D0E*`3uEP$mO@tV6J|Y!IXm)AD$B@IlfxygMf+|UJ*(B6Fe&W3B=@y;w|~;+_1GYx0<Zt;L3{QjHK!k+w4+|OY<8W"
    b"Ek@?Q`%BrxUNoEy1)7tyKMEO6L;?B7R;1avI|MXO`4@==^C25c1dT3mS?E)~5*wK4ATHgy?<FTWT+n|ZIdCBHu;f@=myNqnMRH-wW#Zz2KSE%|"
    b"uGv#0F|b|Yk4scHCB6CO3*Ls!GGli*WeJJ&N|k%(AC6_mb31Qdxb@PkbPNgWAHOB!gu1X}=R(lz4e%AqDyzJ~gyR8~xL96EEWojW%7MS33^$7>"
    b"I+Wvo!qTax^fk78oPb2_Ush>r5jYMvw&N8<Wnb#$AQuT2aytrz9`L8^PtWsFz&g(4ZT5ARnRk_+1!o!Z;R{#^v0ALCDKE|E9rd?t*lux>fXb8Q"
    b"8mwcsMfQ4j1C+7y(mWPM-Q9e3G+MD8*0-!F+!&~GHb-eW{|dSG*r;lK)&y?sfV5**@65s;DnY=_8-N}wHF>d3y?o+ks<<76Kz{L!5H<@PpY@_#"
    b"wXVi;a9wVqBDb34TmE8Aa6HB>NSOcMai+l6{7Gm(khhCzf6zZJgvn1i6`FoSx(m%JHL^#IRa@uBgNsoX3?RUMI6x&XxDN4B1)}Y0eBZvUm<E|r"
    b"CJ2s+m%JF5m(M7AP&>sJ=g%lX@HUYIzQtZf%gF#uSGBopwl9ZcmN0f^W8zjX=7{llS`HR~$rdiWmgW6WB^8&E6Ot$^BIGJ9WPMi)UX}91TMDH)"
    b"sbv`EoCx0ho*z{K&*mLhGv*I7Zbw~s>uy_`I7`56ZF=`;BK6`3rzB}l3Vtzy5cJ2ZtJgBYic4SPVJ1q|D;GKE|JrL{)$M`#E>_|^KNL3>m%(J6"
    b"&G}HkB&rI>LX+IjTcIK;a&e&ty+x&8jAj$#>fL8_q6C~rF=4hAkupzT9NChbjS<h%C@?y5RE2<8a^JG+SL=VMOF8iC4qRnMA+SwF;0BX1QHPRe"
    b"R=CDMnwpz&HStvp<n?;D?0C!!xR06MkHR_$nOM%ptJPtHAunk!o|!mvn>QRV3I8mp|46}G^75Ja>|0uX7yMurE}PLyl90u9z7o@H4j#gV*TOXU"
    b"5azDj59JM{lQO+dV4b4Q=XcK)-7FT$w|rVI5A!>YYeClN-b47L92b{}QhMT*)oP(p<(oea9-S@M`@7^UXRF{&;9WCaV&E&uL~dwgm)pIg72q4?"
    b"P~3}L=3)c(KNdf$okw{KyW@=7qGouThn=OfwJNKKT2t>aa=zVCEX=$+o(?uwjfzTJ)($c3Q}Tu$i5gjNh)(HmfU3d*%1%R)d!Q^epUXKL_#LOr"
    b"xwtF<36lL5SOKfYrOj3bu|@DpXFVOZ4iX@&5nOg7c1oiYujPiR&7K8S>Yaq;$l|kc2D+ka3ey1P-%3)STGxdFtaSIZHX%vPEmeMvD^q?(o>}%S"
    b"kHm?MMIBey<;rKXZ>*E@3d{5#a4!CQJGmSv@zuuw_}2So>8Ai;D>m0yqN$}jn1g$Z%ZGp(K%z$dVvS6zr1pnmnqLvMJ4sF^Ab^9-fe~zZjFQd="
    b"s%4C_MB^N-O28cRVzm$-{2%t2D}13U^$=Uf9H>#tj(zYoRZ=NR%-4{?1@~M?M7*%_*``)7u~2@T2?bMi_@Q9@N?A4)J9n;?F<aaEWqlSX3(BVK"
    b"2xMK9+_HA!f{vEuWgojjTnw|S*py77G=e|4Ww_CGmn?H}`B%fNb1^UmAaq@zj|rY%*WfN$oFT>HRbWzcvSV{EH1}buySh@SPhs-FEn~Q_jQpQm"
    b"PYG0xZ?1%tW&f6+$pxN*C2WMdB#EnhebH%NkZoUPOA<5%<V{`fro+%o><R$Rs@F{<@$V|{|LFDLn=xDevH*G=vYBA|v!P-v%hp1G0(Gp~#+%=w"
    b"R)PM3+xN<7xJQgrIr(fM?g8$qJu@FT8?b_8R%ojE<Ex!vTy+|M+9l4o5gfM@FEX17FDxXJ1B2Z!MX9r6<}kHkAnx9caC)mcip0?z@F<dSedRiO"
    b"OdtP=#q*S|X{=-t#|3CVcthx!+ufv8<u73mMwfrSeEjaOa}bm$c=At&#mDkrz~@}~8^aKKd_ZOyXKt@N#{`is-}%(de+ryWAA?ojO9Zn7{7j7M"
    b"*V<B^=u;2cN{`F^D7!9?|Kh_zXgGPbo_*uLImiM!5M>1TQ#y<AF`MZO?9MW)@uoOD#gNs!lS}h{i_^c0xjoQ^*@22EX#6X8B)8>Mnvhy>+Fzrt"
    b"SNjAo5WJ4id)|wwf|!A1cq0g%vXcT)F%$!r<r|HNv?8f|mUxF=;!Wfy0<#-xkSn>jm>;KOnXdwHiAL{B@$O<MQH0%9Y`3DryQ-;XklvF76Z>)3"
    b"NW3MLGKX7j5~M463V;dMswYfJ`IdmfqPVUxDw{Tf9XHI+wCChhAX#zSxd>8D)35+vt9x;X=q&fI{PBw66i%K+-m<$qyZ(y&-Ujf<f;IolMRK)<"
    b"l2jb<geuN*8}eHDoJMbXVt|=C*y%v#fG3{c6yHv;9^hc0;97WfeFWEcl_3#k&Qfq7?}rxyDy+t!*(gr?1}{+lc4DS{7XD4#C5Q&!AU|;3%|2IL"
    b"iALXq7-dVm^6EQqr_P1OD&Zj~@Da%Z=3AmRv^Z8pxO$dCEk9ud6vqLQIbi^<lAGSL`FGSg+^=1@@vUyE{pFYrITN^N$ARMsx~I1?{~`qs?F0&1"
    b"t)C%e_6TvDg@C3WhK8>&96ZKsVr-&Y|6#W#oQ);-lKj;G4xO@~Tz6JzAok+wY;d>4GKrywvdy?lAMs>Go3aIY0r3;i_^MxOsrdo$NiC;}=f%gW"
    b"J{F?Z9rkF>*`Y4C2sf*;=&`kr1-UtQr%oHe@GCeHqe)hY!Hw>7mNeTbjEEj`CW<2A=H-K**_MjCG0@|PqJED0U8Mf3cRsB~L=VnDQ!Bt!iZ$qR"
    b"Ye_dp@Pc~gaA;tJ2ITwVxH+)5<e1XL26+3Hsb6g^fGcU{0f~G?@YLM%V6WIxI}!T<c!0M)r5HhCRJxkP57n8ww+L34MO@vC@hFLDnZQG77O_=-"
    b"+4k@k$ZYVNLthQP{@Vg<BNK;$Hy?UFX6vVO?~&G`(0WjLXZb4!@+h6c=`Xty)}fgz=IOz#gimS|vN<szd%eeja$!^8x$++6%Egl1RfnE}Q}x(K"
    b"gGHTb)<czi)Asj5$N@)gtN3v*saKwd0QV@2s2Omg`(mWv#t9bpQCLOQTh;Vg0qui3xO_1Zv(i>^F|27wM!xqhGA`yXqXlo~g^40f<~AW$iReBl"
    b"HI(dY3&eXBx?@PoI$#X`o>GT|shgI<(-|(g2oHU5jrQ=o8r1$expFt;?G39WOs|_c>k+g$>}{cxOYM3C?e5=MLO5{h{E>!qklrW;pwR)qIa(n="
    b"O}f-DU;PhS9@?F#R4fR_75P=ePieOJ{Lx0Yk`PXEAP>3Ta<~sHkNTWHObvhgx`uti{a2*)OKnyGAwFv()UO_xz*|tO_gVvIt7Y1ZM6J#ABuQFh"
    b"6*@Gl;kxI)amsO~pf_y+{Ms+%j3ipskf~J>ldL%zSUE;!1pq@&PNK$FpH1BGt?Qxt5}z#vdrO0rwmIYZpRet=Ixcaiu`<L8Z##pZyAYj2vYJnd"
    b"AuldfB6Q$pF3&g@=!+$pZ7mTg8M|he*3qyKFWE}su|wUKJ7S#xxknp<kepPL7My*wO8Tr)`e=9P^EIm$a@ww|Z5utVTI<xJFJ547vU+G{p$Dj^"
    b"{7Uw-f+)OT<+{0*jC8Z0C!Pv+*pCh}8Q|5Ivll<s6qI;h9Q;1=v8Rk$-G4gIMk}7NYFUcBc;2v`l~>D<F%y6yJ}2RWzpD8HoZU@I4n?8%V;n!4"
    b"ehkDa;cBwL#JP0}B~I6$fexyYp=vgut6I+r3Lo`^4<mEy4A;&2XhQ+V3{m;#88)x_4X1&9(PMK!9`jSDfESaqXT04@8t6)QMdK>{?E|4CJ8Jt1"
    b"mgb4KeQE_w)T70#4LPC!-tsQkw!NQ{RQ%iBY6dHziCKPtd$=No<RfJuU#jCz^V#f=o9yrxN<w_xeazJ+gtpn{+FtUQn3=Yr?}+azdIHDzfU`6?"
    b")h2KpZl*X>@`J8o)h=k%<5<+5W3<QQeJ#+vy0^5xgJ@Mnt~*KNS=tt##mVS1z<1K8rfv!l!HxpjVu$88Uu-A~wZm9WoGPtdqx_Xz82H*cZx^#y"
    b"K>*y%d98*V?>HJsxo8gn+6m}mv_>Tr%Mr<%J>brXUEbEmzj2}joqh5zw#+BzS|pxXO%VJ<og_FPuk$M6<=Z}t-`dbmXIa5taKomWi*bnp2)Qg="
    b"^<nkH{)I(#F70!hlD_zZxmy1&O{wmI-X|SWeDGKQRL*iXRpSE_DbkcwHxOp)HJVtEr&)AvUV9nwn4$FzfJTwHf!=|XuTLAFOW$|wM{dL>i`=dF"
    b"wK}k?6!5?Vywa^b;Nr10x>mBF<Wu0j0PV!O7{&crB}Hz9{RLm1aM=8X^!SzIXgd+Bmw%!{SeN1b6S1@=h}xG2d<(Q6I2aClyCn9fMT=3A+g$x2"
    b"Y8X09^cp{R`;x|JQglm$T!){AfPKq*4J6vTgb%!zEe_~_)0L>tcC`=qTl`*?bCeOX3)&2Y)Qe&0AX0_c+JlN1D$u~E_;jc}NAK043N`h;EolFJ"
    b"p`t3kII*-VN*Wpf{2kVX2K(Z}!cvMBKlNCLfEzOE&bHqzu55QH_EPzTw2P~XNU90$TfIivEGbi*+NEo=jXo_q>I=;8%W##x^sEXZ;H656k{pQ)"
    b"Fy?`Fzv?cJ27HyuSsjhi_;1+xfuHs+SpEFkJ*?Nz7DB<X-~eU-L)NSrvT6acMu~^8lq8z3d~j<MI7Y5Ek;d@ZmRWTT5#<Y^7`2V9@wO#l0k!W}"
    b"cY*j)bq`H6#29k>A04IH%T>?HcMT0x*xVcVQj^z&6RDoJ@svo#p9&*1eJW9ifJ<qeqhXL0X*O_`tZ}+=l8~VzM3pKxVQ(M$%hGDwmrd!+yOy{E"
    b"hs)06a93{t!3_kYOOgf5zhY4Duk@y^Tbux(KTgG&!{{Pw5l?Uez_R+W!DYQLPhv4S__i8svMu1j5{xEbQtWLL-x3ETX!$G&2BHu@)ZAfJW6|b@"
    b"hD|}pF)IVIf!vD=2%MyeK1)ZV``N~fZ`EK=3JH9_aQpgxjO#XzX(&!0rz1<#(5L^PsvF5R_8TDn0J+ZUIIyWw>Z=%Yg$^8^IFGoUvN!*((xMKW"
    b"C)FMq+w1iAq=LEHkBJqlwMkaXp4^TWhgKGgTC(1iL+hX`l>AeYlh0_K?bE(-Rmb23{e619igsgdVBYF}X(gTBitJvkNuN)>>0&fgV#T@7_UH87"
    b"O}6f%f&NKx1$Uy1I)W8%+bbDpMDUyqF6-oF=Tcjl(s!LWMd_-TAS_3X0|?>|mQ(vFx(arEaSlQj=xJSkyS0Of*TKrUVTTmU12#a^$`22<Q#!}T"
    b"*=pC-udcX<*mGNHHF&8tiTiio72@;@w5;-B*N=*mz@*!0+LSdHXyBIVBz9PKZH(9AkFesP!KVbwnala<oZadR-yf;QKI#l@wkIlpI4cj<e8@d;"
    b"+4CnP>^!g5)dU?#tqD%Q%V&t!<9pimhjrgDvw`-XR6~ScFKBrb`g1wz$nY^Ckt#*PQ&GZAK8N~Cb|?Ru^bSKy_NCbvs0QWSi6u!>QN0U=wE_~u"
    b"4!FANbc^oK)#1|ih7X#VV|d6-SghNME)j=Z03d{BVMw8pIDATl4&a(4c!80Z%$Zv}8Sw?d=b$?CPucwwA&)Qk<5}@0K3HXJWbS-c_9@@4h@QRz"
    b"fJUNqyjnJM5wL3IICYmmuVv|t`PL$)XEiC#HoQI_#Wf~-R3d0|(xih2+U}*A-|CD-TvgPg?ebH3d_cysw!|`?ZFR&dU_mubvHz5Rw0fXAHCI2q"
    b"VqOfx<tDjalfRX&Emr2<#<bC>ltrYQq3K!M9vZ`;JR$yb@v!@O<);D8c{ivmb@X~x!)3*4PAuT|jHqPm$GwUgUd^NB5GALp4eRdv^axB<90(YU"
    b"o0G*NN+5S?0fG;^^L`f1_g!sGfJhA}OV#9QQ%I|P?G_-*(mX3B`6{oiPPV!Llg-qLo!AF0wZ#Is>a`jf1{er)Z)%o)R&z(gl()vRv9(x2H!Dl*"
    b"-j1&tAz}ee^De=!9NNzs$<@9U5GEWs+xDpE>%+oeLi{Hmd9EHE-eRZdqdh2}2wq}C->d8iIb`XG%`4&BnDbAi1qejVRg2J8bCEOwNpU79kwU<{"
    b"GOn8qusoMDb*UDBjMN%M<hgsuhEBbNnXW+|re4K*on<wb$iAJWWVHJ$M)%X^J=<Z-57CS`R{<s$(2WHAKYA(fE+wal5`DwI%1ceJMlnOJDi2;l"
    b"lO3=0!m7^lsV{XXEe-d=GqwHb54bJT0xq6!)p!&f&{Qu*{I3E_nxk5OaKT!1t$)u0xp!i$gh^+QTT=jPEX&S*%DTQZH=r!ydn|4SR_61xFP0jW"
    b"ib3;>vvss~U~tHyIBgP}g7DcgSkXKElZcvM35-gW4o@-7<W??zX<t;<ENHRkt6CKR#?n_B@7kEvDT;w7-*e}c#c#_EdXjflkj+84s<hE4iPo8z"
    b"+Ik4co4UBz=n3t3T4aky1eY6np}^0YS4R!EK;wy}%mqR%1)gAwYH({s>}yZUu~Y(t5OTd%L0j$LT69zqF26v!Q+Nq^2Y#9l-Q@T105zTsvEeS?"
    b")nh;9<?1Jtj=>MkR+iLHb-9&!^0qbXT9F~)Ak?hAbt=*0uGpe&3-u6)Ue?*yYEBt&Fb=vcZC3dciN9s@6sn-5^zOZFqrIv+w3Vm?c)E}BP#ZuR"
    b"*GlpLNowobqWCtcrD4!4Gx0m!ll=d8^WRoJaJ>G&_@YQ%a;-v?c0<^w0#Q!|S*rerp)8C;W~w0H^qOKG_gv4JX0hWc9S@Nh_hD%ujdsu$se5~R"
    b"E(faYAPK_JB(F8KV=2Grtgq|~-V!ifmD?Mu5hye*KKu!Lu;#LKK}Q@b@3>di?$L3&Vnq%9`pVDpDG=JQ)#qLd#ead1&vt&`3_Yc+;b);hK!#PN"
    b"yjl_8qbdX-jZ?Qsdj#nORHn-!d<Yj>RV7Ypy*UIT0k=RTqw~0SO%ickM9-?J)SlRHb;SSr=GutcO5vrzu2Z5_BMpH}kEBB#w#~o-cK?7QB~>gD"
    b"-RX(JF9Ay$0hHbV)F-I03T3i=B5C=+yxC6tKykO7*AlK%64U~6-W>KO3BC%p<E2pIf=FwL*ENkwPjEst&e0|+6jvm!%{smnIVkUTEP8KGjk;n2"
    b"sjswh=bn>Cd!#D|DwGBvUxkDI>TgRiz89S;Mp-($5CNIgD2eir+_oN#9F$9(A9x24N~DKmvpb398g3Kc00>fmS?q|)s$_&uD@D0mIPJxkAnyei"
    b"Y#T6o-!My6_sgoKodY7aL`*NYI|(SXh_3xqPBEMm9oKhh@TIP}{2B_tg6&OJ0-Mh0iA`35*w^A=+i>X%p-?0-`lNMZ`FeeTcO?#l)%qV4bVl)I"
    b"g;LItTc~0nJ+8meo`eJbiH-f0-?JzwciALg6_j|@Um5U(0M2rWm{0+AHbf&-t{l*2AdJhPTEWv6-d5VTia!lUe{q-;B$h}VOEE|9U^}%A%0|5&"
    b"NF1kV792|2L>}%`16CBWd7rm&TRc{4OBmXyGRP|kE>G3Xywu`x=xD;{d#fYDRH$)i)O|}}FFl;9nC6XST-Q>Hl;(e<?Lp1ZHUC#lg0w>8k3G3V"
    b"(-qC7NrU%ZAg#;UG-<=1N3Zak1W*n8M9EO2D)w=-g>idJXs#Y;_2J0-JcaSNhap!{4l9a=T8Gx3yO+D7tE&DEv5BCLXUo#YUcFUwC<4=Z7%ZRR"
    b"D9E7K`J&)R>#Vga5DnE-_zq@W_T!@wi2_)uke6CzMOgFNDE?MjHLAa!Ly7u?{eyON>S-#0<XR{BhJ$^h%`~_yPw$i1UY!3_^eD%j1rfrqz$h9;"
    b"_bUgY3j*eV*{ClW+^=nvl~z-DG}IopRMreq*xJ$oFWa7`R(Bf*SL7mou09vE?kzEJiX~AWm1~dEbV$HfQLOF_SyU!B?zS~jSA1%^=U$0OMJ)D="
    b"3%XjX+9WVl;Myy&g$}Hkf@mv2-7!+Wr6_?RCHnl@rGB6jbzjIP^`L#nwp1jaYoY(NQAzr3#6;+u&Lz)Op7T}T)G(wJu<WRa>0J!)$4l!g*(&vi"
    b"?7Ur7X**XpU&;B%3~EI(byl%oz%vh`M~E30C^)BJR1uTptCACr_|}x|g88T<I%-!XZ^-mOkV^Ud!9LVF)zn{@_r}c%E9SFK7Dg~&U!+M=747G<"
    b"bvOvCYaamO$m)=X$u!OZWq%c4(5Y5AoQfUmd8tW9q(W#EO>RX6M;Uqge3oV+Qc&6ZgsQ}|`6!4;#R8?y^5w6*?baL48h@mHWnWo2=>~|wSv@H!"
    b"&w>G9O|)4+OJ|j$S_fH_iq+Cf!|!4CW}QZRr*8>CiAuAQo)rp|T9Y!7@x^pef4NB_uaGr&R~MkX)lDG`ifONwpvOhVs=QY+4TYs8-M5+u%0O;-"
    b"H}pa9;q-R4GR^jOrLj2Z1N0Bj@~VBTg*P@xm|U{30!F-Rvl|+AHteYs!3(Cq8E<Kwj#sJ6pEl^Xg{v0K8Pwy~bq-L_?|L=&$|aBwDnKno-0>`p"
    b"1)Y#t@1Y<f8DpXL>VQ~4T{%*uq~1EkTg89f$EoKr=c;Ni?Ulah4(7rXU*b4zYqd@}wf5C&4{B|!^}<)bW<|LbQZb=tD_-jCRQUi(WQ0rKU0l1_"
    b"9P3Az6jjIliISjnC5;fA%FU9)s1uB{>Xzi~N~-sLXarVF$-Yq=h-OOIG$2ARh^cJirUB470dkVXQ*+Pw^^7hjDOgkfRXRWIGWT+KBg7`yxNj8^"
    b"knNKu>L$h**WXtG)T>Qft;w~ApLhY(0B5{n5Be`py}nh9fWheoJliIqvZL?0P2D(*i!#<qwk2(E{)-!tV|Df9Yh{L$PfBoOA>(&1?j(Fg1IPWY"
    b"G&-1z4qRKcPQB<9*I$c(OkUQ`qG{`$MFZKuDU=$jKUlpRM7+5u(JDK*xOe5!$Lfed0eH{KVX3b1VQ{2U@u?<OrJ!<+$P^!zvYu0WIiAJ(gj=)+"
    b"`CKnl@!h91rcvUH%FRWFQwHLKH*wUtn-J$*y*_tIou!136w)HwfbyduL2IP?jMDA5iU&Z!rBJF<61(ivJ=f!QI|@r5j~evbJND;>?LS*h&Fx#N"
    b"@|@>{iO$*oEXjrid8@&NzoT|`w=qb&_277sf9P-NIYnUEDr5I9oJ1BhmrV54TY`(bspXwS_ZxFo@2O-Hq_Dd?vp<c3PUKv?2~faN+M%d&ikGLu"
    b"p^$K4ZoU;x)-n1hq?W}ok(vRBm#pNj7LW2XFmaqK{eCI|xD|jI<uK^L!0i;jePzcjYB_|I-@X_8gI1{a<@lCHaS`bwe{-~ZwR)&zwazAU`)D?J"
    b"v=_8~_|YKOK7+&pgFS{gEi&4*fZ3fOQgs=}FXdj{_;FcJDUC#t_g>F!wwb(m)FW!p9&t)qlqBX-W-@J{J-YW%iJ`(Jnt%c2n+wBc9ZRWOjkN3s"
    b"JrEVC2KoG^AjqvJ9iuoJVl;1W&1&)7adwWyX8<?V-y@yu)ds6%h$euq<T}5=LctEJj+76M4bWuR_UC;rq6NwbPK+?3N{qO0Eo~Amr2Hhn_3dmk"
    b">%!ltAy)OX)n|3@CF?=<UAm;pr`mv+acz;`=Mt+sn^W9XH+o&%O;9M7(j7+l100vAAdVI^diTU!m3(ZE|K<{4S`Er+c;%YDZ~0eKcrrdJ_&x1D"
    b"yETLc0K<5RR&GSU%5I$`P}%;L9kf$-c!h1I7k8JTB|oJ<vcIc&XS|hJ{WSkWNc|lB6piVa;_<PgDn*qGc679Q!S2=TNNDPdJgfTy)@>*8q8lmd"
    b"{Ua7v39c5O;yE!#1<q_5s%S-k=mOB5DJP=U{(;pg4MnjL*gh44|JqH7qJ6Z#Lu=ub?gR0bNg=4yKK7;ehIXYj=xmBXy1V=XB30A?mVll_adpG_"
    b"fUlC#`bDc|#qa65Z;!|+%u-Fac6e9q)X)WqlA&jTmJHn)p{>rnULn1cwjbT+Akb4OQ-lG*)~P!e5vd5G-daB=fK_pjha(Y7N=MUutcbH`yMn9w"
    b"^<?iuT^y=RQKW!>j-UvBQWrhYmyb4`;`S4RoktU)Hli1ZMRfb*=%^$*SU^)%idk~Mn~>w4oig!sltmjr+t2WEtW>Uq9eKsODnnD*P;k}eJvi%m"
    b"{Q7V|78T)4bdE$s`BkZ15%O0HAYg`HT)2TjRSU0~c0<_hO4JFS%x4jKGG1#AL1o(U9;;nbm5jIP?bB%x!!a8BQc0NQNoeER+Uj#u#DiPW=qzJc"
    b"ohkBtAISu@BOMRDDzImheI{(_N62lAk-42&yjOJ1rS(OHf!%HNtj@4CQ|1%ed4gBdM*$m(v)i5jR~mCwuR9J#mO<L)dP?-cg!wcxmMVpnRngE2"
    b"7x0!%YdLsUj9b3iw9q&WAVwHbkwAe2<=`m=M3@4FDuV=TfcPW+bt6$)MmLxJRxerv^HfN>B}5-suJ>*H3a#x;9y|yj3Q7?pkJ4Q?WUw)cwN`xM"
    b"tM?YWAQ|12Khsx939ORnuTVoPBYfZ}6RTTZtXRnQRzN`H;Ds>@-gX~!ZVVVZn?XUn3Zh3V#w$6W_afup%9V>^^oI$m_gh(&k1&&`;>l`5ydunm"
    b"bEWTF9InF1m1IDbMF`MBcUMiKeZP#GtzBxD<Re-*Te3Tv1zALbb(G^OgmrN%7>i3gC&{w1YDEvoovnkc%^Qbil)rA~Lhb-`K%eW`62R&#a|^%K"
    b"UT+AF&LUHD^qiDUG~4uY_>ymF;Fe~O!1Ht+33c(s<hiqH(nU0$A&;>6XNw+J6`%KtO)8#iD#+UdqH!kYQexE<qYrN^9x&HmW#*-;b&K82{n4jz"
    b"lqUU^qxi}6WKIf@qhT!ZdQU%FD`+`I$C<@Bisn)!SWTT2QE5-mMrm^;uExG39uj_bGSIF*L0C?+X73AOXB~HqL)-OnA8o&Ds!HAEYQDc!bY-Hx"
    b"wi8XlEM=j<_F-6!j*9Ari&fMh_eJ)~Ga%#64(zE&gmU-38i7<xW|4zD+C}ter|5MqMhH<uB+PG#OKEk)mM+jjqx7NU)yv#=TrGKggzQ-~{j~)_"
    b"(8@7Z(*%vurP8N_-_>G1TGvzMpcOptV7cm#KUCG*$<?MTZ$_iEioGwJRD{f?jf%D5a}h=32sGCV7{0w+#VJ^>_{3G@@+~G#@KNgfQ$#EhBxshV"
    b"EK<~L=2@KvK1B-hEoLCaltVqkG@`$!5Y~tGN81bJm3vU4Ub!8Fl0-+%XGg&X<(ZDjP;LLJ1z-9>JJKP*8dzXR36?6deWE*3T*lp>xMzA)U$LA#"
    b"sH`Gp9=6}!$ko=~hiN?++4E}z+pJu|aV~!Uj_~bnOAbn4(As*FmtM_7w7sR&gbj&1FQKvys%TTC{8TxfH8nn_!y}k^MyI2Z+Vra#8lR#$PG>b$"
    b"28tIw>}bVzh~rIc91@^kiS~^?r0ZEo)f=z2&!y5P`3D~*Mm5x<x|=UIz}(_Q0MWa^7}3HK7Njy;ZIeQGD_fn_ysE8D3bTsIlB^BpE(b#{DV(c6"
    b";H~H-hM8mMXK`=!d?E1Q7=V*it_zv?;A^f@MYApu)PoW2nZKob=Uo{tMrA`H&3SPGJJ|-z_m%dnF?u5Ju}P3(HKZzG+ZhE?geRch(jdpUWK_tR"
    b")Y{Mbld&ZA#HS`pG!fI2q6~%41sHg$xln@1u81uOZehvn7;$QigFyJ!t*W+!uU_Gxukvfu9`<IhieXE6`9tVh;%n6t>c9*vd<k~Z4<BB&5z~W8"
    b"5`>#7$Wp|vY9vP2Sh{y&QOZ9II~Lwk`4r@suON2im71Q?uRe(-$#>v0qGjD1iK_HL7pPnl*b)Ocr4sy7nE*wU&pzFpf2PZjdV;VXWx|lZd0TF{"
    b"5&nEx#q$s7gCP$3y}nxGy>f?|j7>Cft12Y4cdEu!9f7;yP>C0OC>@eg%dgTPPQo9cZiTK<yx`~zt8d*ES>@A7YOB(g=w@f*SlxF`{>yng%8~)#"
    b"RX~)Ve14tY@ZwGrYS&dc;2ir~o|fuXxz}4s#UiY)0}fVe0^UY9=BlpKZt%>8M)zp0s5oHdoXfd+D?lSgJle=0K}8u*cU!GnPg6uP#M)0s=h)N("
    b"RvtqwXDR=jEoRt`xteIS20Ga>wM&h9BX(;_L%FN3ipbffVg_50W?&q)bO3^1GS|4Hd8g`xRq=eOj<QV~3y8q?ye&mlAX*u_$pbWN7Rey%Y5YnR"
    b"Lcs~nV$S$RR3lM@%8@qwtHAWAvN`$R=d8A7uR+y-D@yT)9d^mX_ch!})~Tf-e^wmA3vIh(J1f4`KVg>8wb*Eu8*(s}n#zDh!b1JrK;w6tTbpVt"
    b"zDTla;FS$kZnZL%FZUJRLJ;4VU=vE6P$z*O>Zpk;wLTq%q&fO2$Y;GE;a7F<rA%MZza`%?i}Y+7U~uBU(q#Rt-uN<(btv4{w4MH=X7Fj*y%M!&"
    b"3-=5p<yinz;k=uKVW&`b#DE&j8m4!(2v$3Jw6J4CzH{A($K@-z$N@_1t&#4plXb|`Fb%&jnGR{?d&EPCQ&$Zo7*c)3{7ELDnj@kvGC9QQtk_$2"
    b"=B1#qgJXbc`@J5;E0WjQOY5vuK!^EIqXiliwmsW@s5xGQ_#qZAzSG%$y=u<4|D@__2E+h``$TVNZs~lHE<AnRQd7W2Sk6m;ti9Fz!}tl+n(kQ~"
    b"#S_r!F!@K<h#Y)W_NwDN^z>_}Ei*uF=-zX}qM?((Zn1~et4~`Dm?|e43{37KiUE18vARUHEt9x7J0VGCM1YlI%`Ej0ShK1Aj>edkzb?(9F=ROv"
    b"*R_VaNQ>3JFW;#^xL3tfqD0G<sALIGf?{0@o|943Tl#A3?i8VlpC66D+Hm@nsJrPMESmL8S*Knr7FW`V{D?#o&!fUTf4#*-3?}K`Kf@Ol=C0<p"
    b"8m_W7s1aA)t=}tfB$5Q=WDAdle89Up3_&FrhSsp!?S1+hxK4_;6&$=eed}!gs<&z5w#q22^yO1+@3S#?6Jk-EjJqNMe_sc%0STcr%`NaHPFg5t"
    b"!N3)%N0OpcyV*v&<vxg8g>E43dP_PV>`+%}9E`>?sRL`T13$G#2!lTcmi(C8$kuo8fVu;4?RjcNSSV80BI8yXh^1j_irX<-)i;Ec;x?}@EmbKv"
    b"7bx>J6Fw_~#B-w^=jArc7v;xJ$Y{3mRsgp2ICEGAZDwRKbn;j7SLWC#aFBgv;u%Ls8BlG*R5Il0oQoyzzSA1N8du)RL|{as+k88r^S#As%kdQr"
    b"F5P=ojEuD#aPqH`0z@9^ZEU6waGP^cAe%!r8h}JE^mQ&ZFOCG+Yc3hly(o(8mz%){lwi)L6c@5Uo0h;d#=u@}1}p<3r*qBSxXOt7-sadS0MlNp"
    b"QI*RKq_0R`HF>bMau}MK;(8I%HN0Z3!Au<;yGAdl1&sC$<n0ouC>?6$pl@PiTIUT2jAXZm&b3#%R1PueP&!ls2$WSr70y*Y7;On*p(&tho~UR>"
    b"$J{P0DuNq2#yUxnXu;73EY3jq4yN%Eq;<%B{XKtz++5RQjjb_66>P55rQ3I{ipfdO+pdqr5)opxKNg&5W?>-^EUwC~zds#6lT=wBzFt(jf_zvI"
    b"gi9EGw5wjS*Djs6CGNX*8mu>LditD&eqK<Xl1{}-;T<=y)r}cy3!NBI5uDb$J9MPR;}(^5cqhr0-59`f<Td%I!?jgix$It!oCO~MSn_cE$Y@7N"
    b"_4AKPy<tv0NYuw~AWG?sT<_UPU;PhH0L`+Tj;l=%t;^_ufL!?l`3B}z+l<oZ+rC4B%q<q&B~Sgilkye?4XSCX1v+Q$MYQ;k=~v-cX~*P}YTe&$"
    b"_xnnyMIaP(DvDq5>_TyxpX9io3)H&pj(s7q2BUTUTP45&e5JgMLRI4R1#|;}c)<N%HOood+dZrw^lNE1=0v?@7H|J+*Auc$@{wvv;tnmz2g|F+"
    b"y5qHa@v@hlrflQ2lLAY$UVI9U9Wr&V>m>pnos20Yb4uo0z~1mp@K%egXN6KoxwoailR1y}%~toGT4Qr2&9jCQzrq`wo~uePZ)Ybw6-SA~RxNy3"
    b"X#Lp0XDyi5LJ~+3s4$c+Zy4WaPAi6;4$P$*)26?#@HfzkmtC_%&g$+^)w~uKX0UG6W2+5*ersYPyx;XRC+A#fcOjX1R$Y%eza*x8{bz?zpOs+!"
    b")(M;)Tz!@_qbN#*W<RQ={&uV$*<FtADn-gjy`zKQDw-tqZ%0rOWUPq}P&Rn@Ej(Dkk*gLG`vruIKtUaC-&<=@Fju^vzm$_>M9|&n%H36$E7&-T"
    b"$bDxa;DZ1?(LOUu$VJmrX?Ie)Q!)4|me@kC>e9ZZN8Xi#_^Q4L)1e}R^-=1}B?#lzwu&4a9ay$BNW_wJDZ`ugJ+be=Ddj#Ni<5q1kQn3OTrHmV"
    b"56<ANJ7-Xl@~bG>R|U??n9^TA2JTm*@8%#KuHwkAHhEg2V(^M3c5>|MZfsTOsT!4xWbY9*)5}NgjUCGIV9Q1`ElO4}hrKvYg@9w8Gzekkhz8A7"
    b"86d@3Rb<iM-NK$w;c4Ay4U*#w$;Msn{{GO!sTMSKy`CDK6<#7w5;GhXK$cuC)mrw_@IUHErM-#85bE1xNDF`}Uz;G29sr!38&Nr0?4$OQs0SIL"
    b"Zg$$%o*!-CMe&_3{cp<B+KKly@Tp3i$^oNOjZBMxaqrg}TtS*uGe|jXqZ4d|)L(@rpT_+qpI9Ey9jd|GG0_6uIXVm*%^Uzi+vHfH7o^-oQm)5D"
    b"XQUcIe`0BQehLJgW8ce9jhGv&d=&Y%Z^^Cl|B03LFS7)YO!KwiV@GW|WjQ1FAQ-5Mrkm=xQmn%7sAgF4rZV&!yb504MidP|NeaOuN|{3LY%lv&"
    b"sbxTc7Ekf|8s(>lL+e9RIw@l(cMrKWmf2fn<!h-)o@y{eGRliBzS9YdT5}jeW^JzN*Q`<JDVnnQQZq9yduy9r6~p!pK7%6Z^-+`o*j|gj<C>~0"
    b"d<FJ?)FaN+JZn-?B8-h{Pv=8cBe;%UH|#!sIwh4ndJ)+?gg&a$lPWPlU>GlTc66$8c4e<~{f49379Q*%V^x|}$*sUHI=~SE=9-(PNVZ_{jyEJ%"
    b"NK}iJJ${2K_G;|58&IezZW9t$-$6R}m9vRer*<vH`310zTd37@yPfEugJ|zCd9m?ZdU;38|Dj+Y1MQW-sg70>FKG+PBBH7(mnM0MHD?e0z53kR"
    b"?*(||5k+`hzA_n6Pcb%L7HUzuW!nG-veGe5uSN4D01bVfdRRM^n~>1tGsn?L1JmP1<=0pc+Fr8?;9uv^>zsKtJKfj01OPk0SUJ1?qh)Hvh^3;X"
    b"9%r5m)TC~FbP(#*$+v%mSlB!W1}Xs&<XLmMs-~Sqn{Z$FxR>2$_@KPz)HA^2$7B>>>zJssahT4I0_=aZH;1`o(`-2|fZCcD+JId|rL~{*;OpaM"
    b"fGGih0wI7Ety~jqX!D?+&4RT|%+$Jyi(l28yB)7YPX)>_@7Di~7$8k>6iqNKl^l(dK4~a4x%S6s2qGw>s5mRvG-)lNZgo%^O)@G*Mk*LJR9!|y"
    b"V|qc9D2_F80ygBwHB5qW_i~Kis!beK5NsvHozzbHEefZqF4hF7a7{2c_BB<zfv={XteED7GM(mXn8%l8>(4R+OT29(dG~I%rRr*(N--Z(8)H}U"
    b"rWjx)w3V&8lvyQ}Y*xcTplK_+JObxe!AJ&*h}O&4FtXFv{*-kTJ<iVW`>V?TQ%y~vs)OIYr?-)1HR+TYR`Is8*%UWW=f~A*ZSUJB_^$jG-Mp#n"
    b"ds;;kBd>B}|6peAA$;(F)fKDs@)UYo;`K{^m8T?}^fsx{_`A3X{Pp)67jCR(XOl^5IxnR4_^V!zE#vC0Iu5Aq*QPYED5v%F|Eh+gV~Y$NGFXW5"
    b"2XTKAy`{@0H|v<WLI8K$L|S{vJ0OD?Mu`=o??yhUel{CTL2Hf<`TiPo?w$YpR^p>#wT70yOXHV}qcgE))j@W8T&n1yvRXkE6VDvm>Uzw2^Um66"
    b"TdF=)MOz<;U?BuKG3^bRI4X}&l%@p?I<@g>ZQ|G8Y=X<U3ir13esnl9;roUt8h`t%?T(Z<tic9%mG{pd6|Up(D(_cSogr4H*0goD&{662vmNu~"
    b"g+Aj$w4{D*KV*Kla#$7r%V!nl^E0D&r8MW4aQW7R19;{(!ls8;q<fo-tDs3HxOh1;tYrN@>u^_~$t|0WaJ6@7FI*CoSj;r3XUPRi7@HkdxrH)g"
    b"Agw`YC?9x|U_{e~^toxq(wW$9mlBuHHDsld=%(1VLF%mD=%G=8NM)xi!7eo4Ey*R+!iv4%>X7#6V6dYbmZLq^!T8iV(B#=6#b3On+`^@!xoN!X"
    b"q&fTs2MSdD)BYD%EF;;baYcL7#j|dveB4qhiJXdq^?`lJI9ljTcH^1Nx@1g$GZ_tx!>pcFhNHUmm344ot0)b2Z;eU^Ag^la(P`Y({RMHCwEgHV"
    b"-qGi(eq)rB7M}{s-e_^Sp)E?79!ZT|m5Of}Rp2V0N)SRhg-C?5uOohzN3<K+trCTCPlEVa83E{YG)leNLM3UG!~uK3HcQ4emS}X0M(HKEiKBpi"
    b"`GChlaKH}mvJOxzBb+q!s9NpAr4l4&P6-d4r1!6O$jjh&Jn#+(ZzocRF6vy&dlkJ{f|Xczy11^ZsO`1HojOWd(0Db>Z=)-t1mk@>wp4doX%1go"
    b"Oq>^XNqY#p*zR@_De=f&IBn;Z;uFW<s4*y8=W@2zrmS@}javcUUDR<2VVH9G2!8?0Z|8g%Sylw)YO_hZbt`gzYfrBtV54q@t-G>Y8kQ=^!tR-_"
    b"aIT`&Y-u&g;G=LsVw|BeBF8Ep<?eoG<xoAx-f;ma^O8)1H_tke`L)re+D}H%DiYx4Tx4GFcd-_$`Cb%VNrSfQH0z7-S;xrpy?cWfIJdJe<tlWE"
    b"?Q&OY_u9nYt)m=O!pFic;e8EXa|}nd)rzxRxChEAnvvT*1ABa`?>IVi1hs_juO25aLYB07q2b7;x_TrjtSS@Y@_Teh9unCcEkEe(-z&NIEHG3|"
    b";7JSxA}89NIcb1(BJB60)|VO7aMd`OujP70if6eJfd{=~9iP|NV(<1=gyW^MT|DpUaN+BBr8VU~6%V3J*wtI3Wi<6xX1T+#S}cX%Q(jzfN{2-4"
    b"Ra20s#puBaIHI@DrdF{gWOW`6Jq?q=J00Qa98I>gYW8aHuyo>|NC9iC31c^vI1^~U6;RRcs_=UD8wrq!N;LzY4J_^wa8&-T{)6d@rVx#lC{yx%"
    b"C~h!4G@H)KG%8z`?XHJMpUpAWV8yrNXl93=bv~S8HJS+Zt;@VO8NpS7jYBE!q#~F7@jp*p<5k}I6^lo<{%y?M5^pCJi=`XZP?A-=Xf1;%BN@1-"
    b"U6MHA#`KNq*j31J-&fu`DzKx^<m#*@PtjWZ{;MQEEq08ys-c)uzI4Lm_(uA)P^Q%g08{q*RfQy~Qb#lBx2g!w>V!Euue1Wb^*1|+07;K>ZHcV-"
    b"HytfKkIs-KC61_|PJ&4Cl?AsiiQfECQdAn5Q>g?X2PwV9SgPk<aIm`MET@JyduuG(Uyph+elRLZyZ~*q{}CZY6I`i%YlP^vRA~i<<sTVBz9ueq"
    b"66{`(h^8)?kLRj}&AFyVijNuqj+W6l?)oa+9Ri^1;_n@4r|(UhoC4X@#NP4gxI_jJ2*BhqOTx)hcJfF2pnB5>jyly25`$L}zfsXu<Do_gpQ`i<"
    b"-QYXFVPYg&_#zp#TX?T4+%+fVPgPLV`=V8Aw2g*@`?Z`7@~9U7qBb3^ZTcl6xoKlz@|3Y__m&>Bfs`bXZT7ux7qPfXd$w^vrP<8Uqx?(audN(O"
    b"{tmiHnnqDE1^klTvzf1w_Pb=CDL>u2yWb4`bpT}DI<H&tM7)sLzDDs1>-RQjbX;^*BhI%2f@)SeFjYtE+ld+gR@n4cqVUne$y1}jC&Iy>s-5DT"
    b"oRx_xcnr2a%bLU$rWHr4yYm({i-H*Yd<)MXBCwK{Bw{Gc=aTW^0XjRWVf5A6SAGoVv*=%?M1{)@Ek&tfldbcg>fin~qw(W}Mb|`Rw)<O_>TPe*"
    b"8g-zH`%%-F9WSL4U=mOM4TBAR0oaVvaW4h_W6h@in!#Kvwmf}PU-}O}>Y2q?D{!P$ZP(tyX|Nk5MxTpNWAaqn@w5SdkdYRlKsN03rG*(a{;sj&"
    b"u9s-aU8S{4%c8X|PyMMPo|dY;7vgUBtfI<Buod4QAdzprTcgn*k$A$Jz$f-)j$kqGR}iWOaa0&l*57M3HJMg5x&{6=Hwhq`!CoCwUxkZVobg`L"
    b"k3?O1@fzjnM(I==(p8FolF_rW$3&Bh^A^+{?P4K<@vKy+Gm+j-el&y@KfL-t4J2_O$C?aC<m4_0zyBs8VCfl}c~pbv=nzq~KN3riaRqY??&e=c"
    b"8^Zuq=rL{^<Fx|^OLFVgp?EObGMpez+mj^GAW)i9)CzWTR#m_{tK2b`uBu3(k=v!jPV;5S|1848#Ah0$C`9--f&rBiDlcD$bSQ97(yr~~!w(>d"
    b"(QXOcxyDtajX$o7I?h$|v^|aH)o++Y>N?lzasxS-8g&}?a{lB<J2G7}b0ai3`f51m*1r~FzgE?#gx+7LxHGiM>jLsJq+tmNuXCvr8QFkKSmv47"
    b"^e&^fP42yu6x0Z^*SPUhxCUi#VAL)l3Dw)Dq{_uBWx&89ur+fV*VG+D1;x8<+&SBPI@ge0^x?;}5qf=(+~X{50D+YrK$+dM(|5mWD77-&+zd6E"
    b"In>~VT76;t9PN}5n`1gO1R_3dig&rYI5>AfH`QNLEgC1CJv>Oq_1Ltdut}>bAfPiFzJhS~lDSY)R({j~s8IhB=#%&Wl?!I<z0P-07gVnICpp^T"
    b"Ycd{c3inzhQzA%QR&ueX8CKVNeXkZ8njvL-<p(==w}9S5chZbmH1p0pb0yd4nXf~>d_9fXYKWe7w?GMvDPsw0n+gUf9}VJkvr<*;?IMy^y~m0T"
    b"($}D=Ge>7|cS`U<DDS+hxg^w}nI_`SYu;;G8XvDUgXL*Uo2(28g9Hs~YlXPXSXN{r0?(Rzh8NwZLrRS|K3B>iH$~lUwGp9Tp3st<SWbUbfg`MN"
    b"Dxz2AzEx<-BKnGMIj_0LIctm0`z&E2&c2ORi<|Own27#~$9?JKu1+l;FuzWIKZv#4O#W~4w;l*)Wr%o{wfmS-_R%ppCFhf|bOAPKB3>ygO&Fu&"
    b"%C6#VrNxdayr>fzQP&m~nT{=AovgD$O-K#Wxv}Q98VDzv&kfQ0d1`nCSFO@<POk%cm)U0RH;r{`9A-fhb4m8rl}5*3u8E?kGpH_aJE1ik03(3g"
    b"a98dhU3f2b$1I{B5-}^pr;4{cxnkHVVE0|V&M)o=B!IWjaU~X{syQAl+WKs&LrnkRsWQW8NNQwNb%V*yDZ}6pb7*JlzS8q{rmOA|W5JMJs$`?G"
    b"Bg|a8r*fTOT@9Bgras-IPPLGA73Rgh)nZ@F+5oW1Ta!%Kk@2^?R9N?ME3jXUQB{AVYxG-<>V9JEJxe=lSM7ypK5Hy4;^y1#VhBOYW4f{9g-hZl"
    b"aRSCvA>vl_dte__UgxO-vhE$G?pdTXB@1@1s=~zZtV_!u5U*L?W+r1P?Nfkh!ghb9bE{Jn!%}vIOk({kh2hy+It)vp;C|OE@<+j<e1p1wv?Qrq"
    b"-hCsl>D~kBN3AsS`POkiVE;0vOl_t))BZ)hbc(%;j14ic)v%V=4d_IurQ}A^iYhxI3*N!q@urRrVzz#Xdle5UNqv>H6CZYXz|mqT(Qpv)-T_Wa"
    b"H^yA*ag8;$bP+g4dpp-i@w+8c;j<R0VJ>?)xdzR2@N>(Et@#ot)FNfFuvuaS^5oao5|x1qJss;-M5Rm;AFV^>EZLcTpn`j?Nwm~rS3UmdWOWeC"
    b")<Kjwo`vDi(C*$#I<{D~)mlVr(=)5-r=@u1oi;!X^n><iNN8SyM{pdJGxd@+<rUN_cL9aW*?S{+)KmbWz<8L*hcp!R&}+CX5UyzORk>w!-Z21z"
    b"Sg*<{2Bq&IT#b_4(3B!BK}cwctGvVnD=9WGEV5-*rxRSR5@dFcysSq&FTmEmS`#@!M;2L_K>chN4wz(goNotz>3z?BADSaa(|T6;YX7m=u7grh"
    b"@mp(Dv8hV=TtQunHJ2VuRAN%A4OY!B)>IRpuUPQ3!uqt$x9o=+m?EL=59%N$A|EXc>k&c0IDmblgR5B9vpf=A(cfGwA~ES2-~yPsJHl(t+BGAf"
    b"N_o$+7K91t2gB?a4_SszhpO5Y3Q_!Q)m|>*wypH28_CBiBZ~mS$GjCYy(+T-cOdwD?Q5i__KLQ}-i5ccm{$y3LeDIL4;sqszmwWdrgrqb&0@*8"
    b"kvw~!CE+P;e@O;)z}H3u!x<_++99gALx(ET>%kVRq+aKwwFw-e*?}8|LSBX0wVkTU>>a^~l_pr5D8i+M>{avV5Swz-NX!`}Kpx;EAKoqtlO*>F"
    b"p3!rTr7ogeuJqT*NDZdVve{Qpw>c53XTdx;rd9TCN;!7mkbTY4e>KtIgX&!`Uue{c^|pW2yCD#;Mh1B8=V_~N|ERfHhO)O3B9+|BEg-U3xpyrm"
    b"Upq;c!a~VW4hP5t&+My1eX4<bwrS>lE0K)+WHsa%?`$C+bINc3Xg*g*r8{QZ>a@Y7D$sR-V><V>lN5<&fF||MpXD*MFf9JCxkd-i?v<uLYum!z"
    b"Q!)cfR5}gzd<XW4|2t9O)#-a}?LZ<My_!t#%Jj9)*0C>NHNLjl*>3n2OD|T#XooQ?yy?(DbZT~mM<_cMUC~ghfI8s<E#0`+rJ*PdR)`EO^ed5H"
    b"LFd(f%P>>B)gg48ZB@AxpQ|O<>Mptmo>^P}6tt>HUvTHGc#O)#aV&z!W)Rm~!oqKS(i&mMl?%dg>c^6nIXk)Ps?CGEo*i66H48Js^j;h~TJM!+"
    b"FhS!mIR}C5>C7aV#G09+jb~}C9gV}4;yO51tRs1Y>0g8;;(>kV(`Mr)_PzP<TA1csd$j{iYJ1wYBfXd%8JXLNf^sxR?64mCE1rj@$}}F3{53RP"
    b"7-~ZJSzV4bKK5vAv$ea$?NZA*+jX+Ho+KzT^Q6)t42CeC3U!AaJjC#;c4MM5V6nYjoh=MnB&ui@HC=~UTnAYdzu@c~=&uUvCb(`g@e4Cpihooi"
    b"<SmyDi`KIrZ7+#$!L)k~O{!Y@)6&_spc>Si;(}<LipC%{G<D2VgMB&-aw#y7H_wrkX@d^c<wmv2uwSr~H+gi9ISEvFAbzlX=&clFxk(JmRpa$H"
    b"I_2u^n4h2Freaf~@ztRpXoT&GQyVj_sSRvZ%~bE$t4q?5xINDz-W3D7xuhaWk?}PbDR6}kFl6Ufh%XRZdLfMF6kL2QmXj1J#RE6MRjFDjn)|Ie"
    b"(xgDh-(As7sUs;|GIC!>pPQ<{H&@xSjaTH0S~Ame(1GRUlznSB=_78SlSN7zc3d6VS#Fcdyac%KO4HJ4Fwx`GN{nDr&h35ux}eS_?wMp!^YAmi"
    b"r7J7#>@HW?O8>y#GJ3&E%*LxAD=E8X3y`g^thE*!Dh*L(gYsAt0O|hI(6Du~V@Kzdr>;b*s_>e_un`~mmYPYcFwOBDuyS_I#uf7|&WD-8lnWN~"
    b"7(lO!vZ-3Rg$|XWpL^3Px(c~DUcfy#N-TKZHRBeu#=N1$utcOHZTT!N*VmyUFYT4zboY8hJWtBP=NeB!LWQ2(QLO;1%_0^ZKY)4rR3GH{%_VQK"
    b"p<R6)u$0|Fl)l%HJ&dBSo$E{&!ojzg(QoG*-=%_VWecwIK^NohEYH2wX{oVZov(w8by*<H1CA=Ip9im4Fzw{SClN~&Z)yp8)YV64&VcS;C>`vs"
    b"VH&MRszh^17VL`>RY}2$VBnhdo_F+en^8t}F)1E&kOn@v8jGW1xZSa4)t+Ayvc4wP@?PC0){J)r-Rhpvz-9o)Te<26hM#dBONU(OrF#hh16WT6"
    b"u-po`?^h+t)(OS`yVQvMAnb|%MLAhREA=U@pTj28o&O$d@FacTX6548tGayp24C{y*P1M$v+MzARVj|sgIxb+?NlIZsoPgXv!P`}WkI?^jVM5i"
    b"%CThen=>3B$<|&haK#eK2H`8_SSp6?z@y@EKW%v|z4dDGUXFVo9innqVN7ussL5x2hK&o;N2!ocD-%giO_f!Uc-Nd#SM6Q8E!Bu*sCusr(Oy!P"
    b"MX?eesZ1*|kh?i5s_+s)_|{-qGb!kQOiJwu#O}^jt(c-%*=Bc6OYOA^2luc^huao|X?j%Z2Gmy3WU2YH<TLI?=n<GHo&6MfjW!jTcSt;q`O%sM"
    b"GHy>l5V!+;E8}&xfN7H|&PFa=OH}jjX$JUSx-+<fm`Q8M5|`qBq+(S4XDb*TPk@#=+fTf=)1z7r?RqBIa4b8ex@2s6i36(0?Ne2~B?G6-rAAf#"
    b"8JY(qcR(-L6N;kxB#_iwvjjJGnrVeY73JIA^LJH<qFi#~8Kn??eR^VSNY@7qSB(^-qXkWJGo<~l{)c)OdTF^{?gu{qyTl8{*P|0V5j4x4F}Bk{"
    b"0{3II8%K(DJ--AKA*y4FuoBEx`r0E;eCk>=L6Nyj)2jB3iJG@Qx$XlF#NN@J4V{cPy{kTuK-BEjPUR&xAiH>$XqC~D^m^%QA_;(6hl0P60D8A^"
    b"+xL#TZzvcua4l*vo<|$(mI|@BNQtIw(hBeWrU7Z*-K&g51>YRipE`x6ZEISZ_@ZB%C39AbYp!A()tpbkt$iST1GdPggeK!^0lgZ?r1bMctG|!f"
    b"jH$j`1s2)Dy=svXX#`l>nAqrQbNf$IPoZrUwtLuc@~{$x`Zu}riqN|0+LFGu+Uix-hH|f25El8Vek-Y#2Wz2QK|cv_1Ohn=XV4fCop!kO1J6U_"
    b"q&Blx>{_dlTuzgws;7#@)iG$4a>$T;Ex=Bv;aN{hk)&{Dy)QNHz515mW(al3Nk}vBLX>2Y#@=yrSYY&N<Uc!MxUWoL-HBpue2(@xD!2;<Tr2Tx"
    b"2g)KKVTza!K#ps4w3HC+SGZfHs|!;|bG4|tKB?+AbP9=o!S2g+CAD8Rb%$6}XRb&@S=VL5bu@z0AkZ@&<7h*-auaPpnGCkwQeG4iC=6D{0^*}t"
    b"y6s+Ma#m`(7KI8-@0S$6q?b;B1$0xGE4AV4w8poyeZ@6qo8292)F#0l)%a`c`wQWu_JHQ0U{!Gm>fQz8-=#4{;-xbRkXMY(E#U`>dR61&u016C"
    b"a1<sr3+4Xq)e)sj>}-SXg`s9v4Q+o@=FWDx)1)#X1mg|`{H{b#3seF|!`Ys;`m9nKN`YDBC>*mh)g_rqKxgT!956Z%8n8MjMv!VLW+&N|yN3`@"
    b")6xGLm6d>^JAadMs_Hg9sU(~(<U%lQgeD$gj$sG>o{iOnK}Q+X8c?;Iw*B)kK;h_=gTLxnLZmn|o%!?JD+<c@n-KTT>g*k*pSK<0sq_Nc(rw}4"
    b"O-+~DKx{wx*K&fNc6;$OQbkhYYYIByDoIiySd%2B2Dm&2@zuF-dWPc_W*4@ser){()`ncY6fouDPME}_L`o7EEXB|!&?a`s5!(=1#M`|WuwZ<_"
    b"{WMY;KzkPo-Iu&aF(dg!hbrG4dC>a4dzeUl6bo13Eyq^hrApE%-ZjfW7OrzaJWRGk8`VEZ#oDbYg{^$lj-M?igOs)Sn_`INE{8oTReE-<uxQ`T"
    b"<;D@wMyD-H1b`xCRxVTZc8c<O7RRdsv3{9jRflktUWCv;b4i49qtk>qb%G;%YwjI)K^=t{9R;X!;SNhFPu$XRXQiW=Ela$BwZJzpB((e<@qGDJ"
    b"o1#MY{#bgC%4q^Me*LakS~De@S8t_!p9KL{OYkfnkLW_SOX6PXT!gc$1WB|+&E)P2&Wnr00k<%%y@9aru@ULJ_BF-@;IYsX5Ee3Bn+1;|ql|y<"
    b"&H1#QxO7?lM6-bv2{WARI1WrLR1Ni<4r-f~Sx`d6aVn^-)F^hws}l*m9mBO#toqk0;Zj#)kznOqf>mv<(k|DHWN)?pQAes=eN{!!M+G3Wr1+_A"
    b"xKerm`wtR|d<AHo<w(~4VnNbLWZ7h58tf`dy-;)3yYhk{(<=PQU6yDZQo_o9R&(jBB!T+;4qH)KTM{0mRm&s1Iw6nDXDPgz&+d||D?ExXNpRy?"
    b"6T-D0R^g6M6}5fU@oJs^R3=AFaU0uf#XB8mN50GsAAgtbKkaSJMbEWbxHWM)3J(qHEaB|@I$bVBS=!#s!ydKV`;P=q@U3>?XqT-y7Sg5BUlK%W"
    b"kiV9qj;=40MJn6IN@H@jqB*}Rsn5z_!zA3+tph)$IWgN8^#dGv%%rNic2ceOnWQfa?a{GO&+2>@crKTKomcJ|^!i0hl#8LwR8`;IP|A50$H83U"
    b"yX@SX0b6n>uNK<7TZTbOR`MwN3Z^`(xHu6oNTscwd*sG7P)lt}t)dEDl}qP``uA%5ZA;*1pH@#=I2iBslT8AVQ9@m|h***COfVHDXa^Fwjd1Ft"
    b"{lJ15un^<cz-<+xR9A?Fmp%hWpgM^LMh9QeE|k05_3R(DNv;`Tg_(-@x67j{&xVbFuF4W&o=?08&Ebotc3@dnOS$4h+p}5&-jz#s7I_m8xP04B"
    b"?j;>)<cZjZ`BzAqtvSP=R}+I#R^WJS>AS`7=SPTWVb`-(t))4dnNb}sK((gz=1#}fVMs!ToSR?iV6d}_5$cDdntSiMas{Ld-Tmf}w$HhmV8F_j"
    b"iWS4IDscM_6xNodbreWl=d(WSF+>Ukjub}nt<aYfAgfh6@d|I%QD;+l9!+L%GIYm?69(x(u(r-=M0ks(&d#eR2~vs~(jc_eWh|Mb&7JwOq5!47"
    b"ytN=DJ?M7IL(#8N=YUP@Gzi$S4qjgk>&_zn9(;#}=v%E1lSo@nllfAIh133ZKrs<Tu?}(x5dyA(01iIn{3(5llbhLeXm=6CR(TPA%&<_*F6;fE"
    b"@kqoOQJcV}uvZ9IkjN3ztU^jj9~ya<qutw&zHBL#5mcJnI!w;k&KyEeVW%BbX5pz-yLJ_88D1wVe1sjZ4zxG6+Axd$698<5q9BJ$clFgtR3uEF"
    b"#T_lYgYx{gWAkXpMAM>f>RcRiyIbHLk3e=UxZJ8wc6a7g1=_^!hB3$F(*lPqeP25t$YiZqJ<|E=Cc=t9KW@`g_S~AC^DZxD<omJgSdk0;8WoCe"
    b"yAd*S8z`S=&H3hv#XnoeEU1^1g4lUG_gL)sw<B$pEwN+TIt7U1!Od})P#qxj(cTn=M#%ly8GjwU`jmuw8xn%8Lj$d?{Sv^d@b!`&qhp|hPMQ4E"
    b"TA+E}paO<=X|WqhYHj5tZH;*<_-)S5L3>G-x4sVo>S$~w6>6%gL?W3l3WrZ&AIDv`gE;%O-B)6$YvS%y?LP~TW2Uof{i)N%)^s{emYg6x84d(3"
    b"NlVgKY`+tj^gdC)+@1<g<3Ro937XEP)cseq#?jR^wRcv?()H=|w!(NINyX@<4zo}LS<Zdk8nqzP4n&%*0h4X#Ij=Q^axuHd^Dj1iT2p$;;hh?K"
    b";Xd2q256Ym_V~1<pttc`bH`cdS@E3FiAE5e)yasODC}D-+R@7TQ*tcKuIi6klaQEiwX(hBO_Y>QH133O^Dp0u{Imm8mWW@wCki}EX{|m5?KnyU"
    b"N2Nz8LBcF%#d6LfEG0ZZi{&;&3P{s*d$b4l0d>Vl>uWM}24ApSXX-kZmP!TMA#%7k)yS>P;aK&#PS&B-{7)nM!~ii1FK?;!5f)DM<Er)2<$t_w"
    b"RI9#36$oS~2E(1S8_w0nsoHh7kGMVkt71ri;a$p6cs3yI;ge86K#XolD>pRGO&4q$U*@xbVU(t%+JoGz^hg7kgv;3`GyS>pNNRLQ7X%xtvOB79"
    b"QYDn4RBxGS_fp<!Z)kC}iud1(H$_KZAzRtfB{>U=0dDjlkmhK+<AvCvJMddz?&xZv1E{~WrKQp{n~{k~KgXiVpysRdfwE~1?|T)Jkq)@OQE+ji"
    b"e2@O1J<hvV?dGn0A$GdtOZuRsf;*rG0B|!=`^uv^L1$m`9y)&QlQk?|wR|g;U(LM*aplPgfiwHFB!lXj0sNi*rM(HVh6<ilQfq<4Y+jY;G27Ef"
    b"Sa)@YQr(4F=)po1B&PG2EBLB6EzGt2KfI2D_&pHS^rhKhX35bSp7L1{k%xTO-X?nnM~UI<@C1mxWbJ5AGbJZ?tFy(6m+B~6fdAP!ecJbM8}<0<"
    b"gL|v=U`|9C<xi>Av+TfT3>9J&A+ju_O|-b}S4*Q+k{R$F8f91j)uo#n0CN!Uj@>98Vwub%W$!dH2*h9KVpfR+t@P*+2U>pbSIzGwF2(#_b<le="
    b"lwx(26S|5WK`Ai%mV!UEx4Xh<l-oN8oPF|}oyxTrv|a@U*;3I)u;1A%>nmk&QB=|G_DX&})_u0$sgpNL-kud*9q8g1*~{l4)}E`>KMNk~!_!5$"
    b"IG6zK_w6V>Ns5ulPiyYxsq1*Ds*}*-S)=ImKA_goQ2JV)(LYW~6YSl_YC!JMk<fb89;4w5DHir1Azwc=czChEZl0Bo2kfKVQt3osd(lW67(=P|"
    b"Qh46#4Bo3Ej+==%qeR*92VTJh)x9CGUQYtSC)>VcTJX&<raBZzm#|!FiMX{TaFw;Lsv?lzGM#9&c4v~r`8Bx~rpo5sp1WGx-lv`S^Iz=*|9%vr"
    b"r(kFU3>+6ERz4F!`|O~E)kv+MRKBpJj62WkX`kR$hH^hu?t*Rrk=KBQd%C86X_zYsp|Bwt)oTsaQ?|dWjKBeYWO08D6JVZCOSxenQk6=XAZ|d)"
    b"5)Tp6n1x^4soHY$*5LI0md+NRyqCppg7d35MV?IZGGRP)KYGQHG2RAv1Rscj-Hq(=ebu(xQ9EdB7-WOF{-`XpL?-1dtaxFbAc8&6rqX+bspZ4F"
    b"G`dfz#E&-6L98~asQcOKh08AxNAXuzQFS3JUfix=o)MOmUW;;?5g@)%*+H|RC2(y@M6KzmOfqRllfF(^xaI;~M)~E{6m3(IA+c9=@&8T0J}}o>"
    b"Z4eA;kbH3m301WjjIiw4c{_jlua|Ob8$ZbYdS!KNEvuhyLL8h$S==i`&SyU*M{F95-d|*jUe|%KOB%8AznjrvGA8SRlMAFqC6fPxRW*sDs1CFO"
    b"-GKMeNlD+*N?zgw=8%{SEvs)^>{o&3HAlhKznQ1THC6E>XFp5)xOz+xZCVZNKr#LMJvVm+d+y4SI0VMe-Tip2<`ARSL~-fSqRYwNshoaoYswQa"
    b"fZ91%RZnX)P9Me)$X!Hg#gk+LN;|%#630|c^;sX>^RF{&Yw=9MuKZLpV)?CwmI3T#Axra({qD>GRfTiSr{hbEDtxbd4XyASw6Tw3Jw}&Y)lDO*"
    b"xW*2OIafD8`R;3Iw*L6NJz{h>DEL5n?~=dGc7oQcF=AL@aw+brwGNQvW`>u->0X;JRu(996uhvp6$~0T4#3{|U~Tv7{LgzO5i5Y%JJkLzd#+&N"
    b"v%vC0NoAD2w85>fCB}$QrZ4<6Z2r2c3pUoM20Q{F6Y|tsLCslBPAr#ajZ}H6cu+(GWqvZ5<u?%4fg3AtikVRTzP5BAgs=3YO`#f%vncp*uJ1<|"
    b"-OE>pu-LW2+E@8HOIr>24YI1_R;7><`i#@6aKqCzbHX-p8E>E%Wh$I*!t+^rEXF(uiz`9I<;YsKF+WBQfV|ogqSNMWMOOi$nsqxicj=+mPnDrE"
    b"?_j(R$$ScwwLHgLTf8<kVU#yp!Am&1u4Sh#e&o}+Ic<9}GudmFlXVDYW|d!OiI&QaZ`Is<RqXy;cMaoP82L7{*HT*!l@Xg-Rd90YXq_ZEl-tKo"
    b"%>1rWbZ@9Ins&-rCKi~rmsnCy#z3KnVBeZGeEg(Qa1gPJ^SQ#xw;4Z0@3LT)^I(GarmFh%bM#`ZpH3<vIevGV+g88@@N`zkmnsM6OxA8M+p4m3"
    b"b9P~jQ-whr^>IJHsfr)4=~+==D+p(004kvM%JWS{?P+gknMt&kwnKo-p{qX>CL0I01b*m+Xckdy==^iQVg;9EtI(|0yy@JP+rawR!@XpiYfV)!"
    b"O?~Vo;<k<H{v8<;6*{b~qo#Uwmul42xei2%*p1>vIR6UCm0JHv%3!WgG=e=EYht`=3EmG;n(e7nb0^*n7Uk_gEdEIk9(=^sH}G^%35m=`Py$Gj"
    b"Cp}lI8S@=$`WW>{bou#XDr>kXQ<u6AeEr-zo*0sQH)XV?G#~Z;kqa~Syd`s84IN}?$U(*UpAMuj)sR~Bv*tkSkvf0leSOHeWG1eLl~0{lTjZXu"
    b"wV`vEQ9>{JrKG#Z`gO&n@st%y^yPhi(La6J*F+MGjkDZHFgC_C#W%_br;h)nba7Q*NP(_kC#n_(F{{&5PA%v0s>%<91ozgeDf&59+gtk3vj7V6"
    b"Nl(kuDpc?4PW=1VduO1h$tPctk2O&9(Mi&AA_&PX=b#FdaL}Gy#6PLu)*_hZt5WMRucTgWw@QL!7UUX^G^;pNF_9J+7vr{go>B{AV;FJohGGE1"
    b"yIS(R+Uh&nD`{6+e-eS2(X02Y7357z>HSo$WFUaw?VYAGLF1?7_92U%E2_e67f;e@bjBA%e7C>ql}8yc%nAPU^%f9+#F)cX8qvBj7BPS%QDUt2"
    b"q0u7$I;5cFC&YYXd~`6=65J{U;5HZp)rf<o2hO8bVvgd5B_JX1K1<#)@q|)=oKAeB*Py_P_Uo(SW@V*U)U=&)kbS~uTG2jfrrKns!mnoNce4s2"
    b"5j8rFP-kW|TF}LJmEF{NS6D+!+7n8=1OrCrxYhs@FM<X9<_aAREi?_GBv!SKv^Z{{p4?fs4%+%F4I@cTAcKbFyPBF!I4E{?wXzITw)avK1%UR*"
    b"Xi(J3djAHsz3q{$qLl=4?j78FufTo>Kz87>acC;*?aCSDH)$r)O*Xfdx)sHjl3Mj7HGTq~zBN@^ywwn?gsjq7pA}vm)n7Zy)45c9l!d+yEO?r="
    b"nf5`lE+MS}GH=Np)nZUKOCbNPp(IB;{iq?Goyu8~f->hU(n=`k>Hwg#RT**eO#nx}epkqycb~OKi#asDrHAkqV4zsEeQldOfP^%lkO(?Tm)xbs"
    b"*X)Ej0yhOyBbxUPDBIODA9L7IpSg8Vo`6Tgo|sX$($b+Q-OAgxxnFIr99dI5u{URFMGX79_(KITwJa8#LIgG7r0svydY-nUjfVbLqn_D}mRcJM"
    b"(cApvs_s{*0xV~<@~87N5<Za6q>u`=!d*QovxdP^TvbduQTI29pJY+Kv8hiY_utjd>T{{5;i<95Mo`>s|8KYdan-K3=UFAZqw`weD9^<O)mA*_"
    b"voNinB#S75+6PjAm~T+6XvLlein25OJi&~q@kE*RP03iy-*j%strOdnVz1$zFwA*WtNZCl)&pLn8!4B%!bTm>{B^LX8Ln%nG+zgyFlO!UyoEB9"
    b"&7MFR)aKPK-rE6)@vI3%XhZ#bulz?Z>b(?UnrW8rf8J}rA3pH}M}jtmE1f;z?lsP63qC}Zrrn}?OVrxOb}YZQ<C9ih0^9w-e^NEjz9;hWS9@c;"
    b"R=qkQPh0&WhBhE5KX2+mC1z~x#aH-Oof=e`q1IRND~iO>1lRXmO6j1TgKMqosK@&2_WM<HEh|7)-5O8~g#q>D(ZWrs+_ZC$&n{gy%U&uxR;7h*"
    b"D4$EUm&D6hQyOp4qV8y+mbM;!h831RtEV_tI4W|K)cn`eo#054BuN&%id`T8-Ix1ctn_{MtOf?tU6mQ(Zl)^23(==#{4y^4m!E2rxEZb%)Z-d*"
    b"iej|cUE7eHZw0kHOG#{A{UzbTTU0CHV<Q4$EQ@R29?i&O)v#op+6frGKfjnyj^;PbA`vJcRjuYa=(_8C{_=a_)XV^XSqqAdoSe?3sMzl_UBVz4"
    b"o_U?_NsQ&?vaaX1zxNW){Nk-+GWFq|#;=i1q8wT$0^Y;qcRgp_2>n5$N6C8j;uB74yON|_NFqxQ#6AS*@1sS>cY}X_7@GwcUhx%o8I|Abq>+4b"
    b"R4IvK$Iy+wmY~)jN<I9rL_`DxBwihZZ%Q`KjJ4-lu7#iRR~BP3$F=JE*3m)+4f_g*)+2W>W9>I{v|S~)BFTnDz>&L*2`kr0XCK~2^N&9=_GzzC"
    b"eOzYc_u}DO55s`@`CLb7dXw;6=q_g%j=iwqB4@rEn_G%r;`<v!(^x^3@$yb)&<R<N8(xHmEUATwoLSom{<<|B)|nmt%;Vc#^2eLY&cN>>)G^V!"
    b"{mx(MWH)jYI41sW%c3HnjFVE~oB)%|)x}+)yEbPlY50h>5yZ|1T+_T2icWg=WT=<MeY3!|;sis#o3twDcB5Wn7@I1k4SDERNP`w^pFq_3hRYU@"
    b"_WeFblS>kKS5#T^`(VP_ada5=w;rQFZNO*RS~|%urMXE<BqU7yfHH4II_LX@^|4I33MSDpW^X3I;&hUUi6e3LhzVT8VWCLhP#I6eSn^a{8*^ui"
    b"Z0di~YL!#JC6{77@bMR+?Dd4;HFjtATq>f9G>2ZP4*ZJ`(r7=+pT+S=NYhYP?=z}6LQPkynAB1c*d4r7CvmHXZmX~LdsvDtI_N9A)mrjod*r=P"
    b"a}(3Ww(l8KEzM@2j@%7tfyp@=yZdQEhT&=MYn&*G3VzL!wwF2m$u?}7m#Z|;aXfoSj{n?9ho*?IST{-hoP=ZxqL&xLg}(5_Ff{VylXH{#I>z4F"
    b"uX_7MU(UP$11N^vnQGgsDB5fvnAuT?<%z=fefqX~2J{sgojs$duuYR26)!y*bww2sVleGhyH*@jLlc&`@BJ{XOLs2Z@eF~?v&UBmU3>oSaE&G1"
    b"(zH_bC)EQRH{Rdh(E-`dFf5%d+3X*5fL#|y>WBBrzs%NrQdhLVh=EEYd>pfV`2IZVkN7+wL((Wo0KO8pQkhv~hOKT+G~H%}TPtu7IX!TL3!AW|"
    b"a{|NI$lOhSRYZD3&7hdSZopL&Eyw^e%stakua`xr$>Z9__h_wI{%)z9$orZpvqM^k-2tlTx+7?m=5S8R6MacMG=LJDuD@(=)<Dh!!wrve(7VOn"
    b"kC1cwVgGWnynp67Y;|{$)r1MG4MdpY{QqkLB@ga^-;kTyEjh>=9qO|7vGwTRX9YKni;cmxr^uC%^bQijlVD;pFzB&zuZi5&B5QQXN>DcQ`t^bk"
    b"u_?2|V3wZfppnT>RLyswPQ{Oq`0`_vszt1tzEL<cZTmAx^0%Asj4ftc;16^WxffKaaTVTZRoOqwec2~TjRQnPa3H{a@M}Ktkj+mn*{5BOk?i#s"
    b"LqhfDZ!)rD5XfPobo@mk1zaJYYxT;GXPiQiEZy{OJ|9<Fft^{Ej(CeR`Q+L^Mk<gV2xYB_$=zlGGAeb+Fvy->uj?0guf&}+vWA34FI-LMR!T+{"
    b"xS<R1xK|Y8&E(g}iSR_ClL-We;*p@a!Y7&>88is_AHkReino1qnWQLG6z%!2gSWug`OU#P%`MQr%T}AdRK%h>U!QQ-z+3kVcPpR-(QVmEr&$NK"
    b"o2tywk!D2^Qot>F)h?q8VuL-N7iT$_l763G<|8#+=82_Mrgt?)n=<z~CzfH{S7xiz<^qXL`%TQiW_h1uDu^1^TGl}N9Yrybov>9|2^p5}4BMrf"
    b"Gn~3_yeB*ZSNqVtqez3aKmFTstKL7<#nOP?-#npoOH^8`9!*iQzBCkzs#CHCU0R;WiGuC`XA4ZVUH#|*b`9P$NAUSv<9&KH=I1!Vgb<L(6A@~b"
    b"tNa8ATAby`A}JWnx&K-Q*k1UnA+eHu4WSx?l@TY3#+x9y)wwMgZPhkt8U1OX&Y4yMo6cC^EtKiE2M|9hC0Ws|#%W7TDa`E(k-<Mr&|r9urwWJ`"
    b"@dJQiTyiH{@2J=)`9s9sLq74>-(gfU)&AEQ&0_I;Vhg!n+N3WfhAk5i?wy7_@OKq4Y8t_kF2Uh1)bA12U}9_M3{JQY{>IbsI2IF1B$)_+R{R~K"
    b"wu!GHK7&gcBNj$HZJ^1!FH^4I$UL33+?o41IlK-^(+b-5t<;p69H`|?v$s<14&rhZ=4BO1f4B@I6IS{!9>HO;{3-SL(GuC)R-Jd`?nxAt!(tJj"
    b"h6Mbi+D5G_a_tRRqkewHc^Pi}McGd{^Egh>UV4v!twR3bjY|kF@F$?cnZc-J>dK;#u6_SPrYTq+kO~|8MC!q)P-1-fx{J#|PLZ{FX#&Q;KT?ly"
    b"19EwmIFgu?w0SA4O($Jcgzh9XG12zJ#%RK%yAlKZx9=!p!qDEO8p*IQV6$z3N=F(o1H3&*$;hL5QQ<Z{Cg#|scPZ9aJ#|w1W*sifv8p*U&3f8("
    b"BJ)L$Ut_WFBQoHOuqC@2V!@Yw-|JfLv^kH~&Ux``<lx=4$OJOq;&l_1+zFYToxWL`g~JR-eduBWC&j(UDZH7#oSgl%F^F`U=pSRzVjEW+g7W7r"
    b"v(cHR6+E|^Xx|fWbgC&}d^M`o1yO4By|xH7yJsne|GfRC#Dpo_k55CKQHNXiPR%JKmAu1A#&+j$(!9HRmW)y=r8h&SeEF;Nq1HFwi|+W!DdTc_"
    b"t*K(67XhPTHcF?FJN}eJN=8D@!BO3lLS40Hwb3{f1FhTq9BvuX#2y2bX%4>QO(<$XWa^Ss*yVGyVA<U)wlH)4f0c!LfJELDSKo6zGby--S}`r}"
    b"I}OZ1opZ;v1J76^%*;&2B*pnWrTJYz_!(@1T=r}n5?uI<0IE3vvMqfydd6~=6DO_Z2zwAARFy}4O7@dur(Ma=%QZ`3l~#<Rut80Z)<T`mlGxqI"
    b"Ep{@As$0mx;IV!*fRjV)HPYUAykZGxIFk+%osfSae|x)=!BqTF&i-PQJA(=h#q)*G$(bgL=lfIKf_743;h5TTM2ZWE8sr@1+h6nV6SFlebm*LL"
    b"k&-cI)FvTpoyGW4gx&RydA1-B+shJVI!PT#X!4h7ujcug>gc6$(i-(-pBakVMJRYnCZh#j=Y!wVe5|89(wR|Cy+(}j=pewBx_Ry8i!Xa;!(UMQ"
    b"?n!{+0ttA~6H~a%4THo7wfnxgZ2CM6nk3xQ;u`^8BMOOJPbi;0^x<*Di=P3jxocZqe?l_{WpS6DJrM%JGohv1VALBTO(pkC0-e)uD>wWA5?N%*"
    b"@;p94v^q0+U1`T*a^HgM08-puemLi$;f~ZR8o)o8?RUaK_LTe<%J-?>+Xm`&YfGW1@>*t0`ZEKW^riU8SF0F;U+#7Y&V#8d#{%2urouF%J_Xm1"
    b"--I0c%30*X;GyKk9b!;}gk3flyc+to|CTNkN#CR5HQx1Q@sBAp;Q2>}4CSXWs(n67M-6rTuWUo(B0@<$Z*cZ0#`6j88BA?*x&K;g$uroUB8PpE"
    b"AnD4BU?h9tUEdc@w4}owqU>Hab?S<Lh9FSK>O-kzvGgLRMEp;p%e^i{>PjVUn+$io&C1{!ci>&MzNJcFnc7PoKDZ~mb)s6f((-DHseZ3=KCD`N"
    b"?J~qEc!*B->F7v!jN<&*=U=KTLuxA?sRr0}?qGk>n{?$8Hm7P?lP{I)>L?9iviC6l*~$=T2tHsGwj8Y~D#)$_8}a^7?D`@^m0o|d!w1!e7&p!M"
    b"DUUOSYik{($>v!5RF9@~d%90zkeeJRdH7AW;iEWO0_9C3VBi<mT3>fT&$bQlQ8v%Mo*lONS^9`2S#AGi8yENRi`)e2zLu;*Tc~hxsqZ!!oeUNp"
    b"avf!9yBChXDeM5iQsa(ttRDY+#bQDIf!o4Bm|ok(R-jDh?Wic5ib165o%x^X?@sHa<XV5CF&xx(X^V(u3<xNx3;^&g8v-)><yBhUlZ*dPKg?01"
    b"nKE;+<=HZu8n>bAixzKf;ET!`GahF2-}{+df~BF9Ge$vZH9XzLT^`+2)nn9iO*TmY1e@G#P2%z^)!YvGw`DGTRB{SsBLtuc@)x32)hueMyN!5P"
    b"Q#eW{4u$)e;E*FW5kv>k%C!t}YST!Y@~(pv5bSdf17NExmpJ-{|9m^QISus=G(ZBCpR>3030Jqhvr<z?ToOUhHwD_}6+6_eVf~E2bO^uZI0bH`"
    b"Q=^6V9Qhb_6Z83SkEOoffKNp)O0_5XnLnh>mfhJ5{7HQNoAm3JoK0uf%Q5G$CP?3xhBKt$i{ru=himv_1yY7PZ21;7Gm2X0yWF)3ulQ-p#7OUd"
    b"spiN_*0-G7*ok`q)o9>G$O|{eML%CQ!GvinS(>-7KyMOc#UOQB3!nIsntC7f-i-VDi`IPZh$C4<V<~o6P+VH-p21J-sK@1c)rDQ$2_QogH+*G_"
    b"Rfp+K=!jPP_;hni1`XOFNy_OTa3J{NX~ZCeM3LX;1j{8VJ96Qrh!CUdve4LSd%4Y@V6(hh&&0jFrUNKAlG_KmKbyOz@^rO!@a8WJ^yCIW=}9FE"
    b"`ZSW;Yy!)2Kg<p`j=ig(JGVL?CFQ<T>;ZtnUYHHbB0<c=`uH=P?=6=gmE+!6*stP&`Rtab$;J|qrP;g_|4mY*OFk+$yngJQ_H17-TiQieSi!dF"
    b"q)pso_G%0ge=k>N8P0Hsnw}`D_Bi}-;ahSZ$W|vMgNFwNfPkz<uh|_?5T(=b&8l>dNCqVm_0GK=pDL9-__~I%C5uvEO^TGZL}1?*SD&~{o0|7_"
    b"MAL4`3mQx!M!*-6d@am1?gC1iLg84<RGn`?>qLu6!Bv&O7PC*~$jZA&n#!+=-ewFca1_9_5!xF%($mwM0)<&(ULsf{N{;{60k0k%Viwqd;R>mP"
    b"t#3qsnH>q=hwr#_c!?zVPFljBdpHqi%Me~d7GJn!bVi<0TG1%8q*Z$qE9GbGqj5M@-yXs69D#=7aENv@HgAdna%v;5(G4DbAVl#cfhkTN_8Qva"
    b">3_1!5*?nuCX%uRz6a{ZjNv`g_p2k!oC3L7Oobj0vSw0YeYY5LB*%~*a?6F)bKpII0Hn-IwN@nMD03+e#+$WpG6bmxqKZT@W88LYGnM$>*gs=%"
    b"M5+5pxV6WMsr$LgP~b*z6fG%?yUN&-@*J{F!~mroZd#ug?NuW+!6$^#+kEHPJ(Aw1pXAPmsYtb;G0929;f%6=w>Ofh+=FV(|B%!?WqxXc58Tf@"
    b"ws*hIGqMdS)l`T6p*YE~e;!+~RIBKd<PyMTALzmfPh^wSZ&w!spLdO%0=QS>U5o?*|5+g^`TU&cA796*Ssj0ng~m>>!k(mG9;*ypywzRQru?9J"
    b"Y!gc_<(sxUChYly;1x-S5ww+}N!q0kBd+(|W-w@=OG+O-l0)a2!Hl5aJFqSP>z;{s%H^v(UZK>H(Og)z2{r?2qnl4&#m49IhU!0a={-u}SZ)U)"
    b"+%-!)Kd>h`ckGr9JZmTS>y})J9DOO{(9mIc8r|=Shp{!Vq~=s%0w)j5zknBe4_j9*&@aG4VZ3?DZ$c~1Qa7zx=YLLTdUT(q4U|4t-EqxbA&%%G"
    b"8k}JvCH;}6i!5_rnl}g(Gq>9R0>RD_FIIjMAM*R>zoUlwzI^BS3Ug(I!bFD)oEtj@+4C0>@(#Fz$@GTS>YqUBcJepOKPDX06vyapD}&7V>-}SN"
    b"QDeLb=DLK*^^a7nF8$yJI}U!)kJTCmS;t=_hd_8fj)R0#vnffOt0HbrHgf92NcGp%Cb?L0kzM6h$AlLNrH%H_8(vUB4{3y~4Op_A@)iaiMxGpx"
    b"cK_HWE`Y0heTQOAUG#2ayoo_kPVtZVb}IvU!rCAY2B$_UOndN4?;^vin_l4hKILa{gpSNctnWg~bfickxmn^d$&J6u$@qF9lcKGhj7mP%jwc)O"
    b"D5b|g!#%3{+j8D40GO#)q=+fDIun+8xRq~W8+4@nir{fn^*S-?^E}@>&**JH^#TF|)7W9o0GmtY89zw7QKT2GN6oPXTR$Hb?OhNW@URj6Gc4fE"
    b"GDA1$o8OAkHhcSV7@T7X(xb_B(rnP8$}9|9x}@aXX1fq`yull|6}Qzk45&z^?#t~gBw`J$G+KT4)SLK1IZ`xNzJPmD#kK-sh%Sqs$GmusywGRq"
    b"3%(xTI0jRhUaZ=CTeSw72t>($j=br^em<C3{MAuXw#hoyo2172W5EUP78095!X8E+e;e5L<S1U>G~Z%r{GX+t7H7!F|5kHz1l!zS5J%xP)ljE)"
    b"yv#?N2@ETNB}QH(M)x{<E`ReKdd%0ey&2Nx@qd<9dlN(j4T`_qqiRxb-Kd9T^gsxhz!ej!B~|MSV=rGazRcZ1Z+>m$zElw>)RlRM>{nt~;=xC1"
    b"&ZZXqmE8RFq5La?(&U9Ryh^14b`AQ6kd*xId+XOxt+_EB|DKwb>y!&iV-?e~?}vx*8PE8x8t-}VZ$)AVb%X8-2bM8?Wqh^JFXxev){k_Kin;a1"
    b"T1wgX>@=<?>>1DlvAy$u58UYuxeI;7!Y{dVUklz*MLbrAT!zL^@6bQrLW=>gQ;tzvoRR;15Xk^%r>FWLo%o9_e@jXBU$p&y%7P6)rK}zW`Ko1A"
    b"2{l`L(=ojNF(B-OQdZ5buM?wy`96wZx_i>cQln^TZiI#|x;-VT&-zzRTyc?FY0^{$FkOHpQeezB#(OREd(JYD-0SK#CV*gqG;j8DP{ZPbM&VD^"
    b"E9)lRCR}}tz^GNM@5~?R@tGR$Hp^EGX#)n5xqIL(G#gt_NVXlV`LT~?%V>mfW$!Np1i6RE{tsk{l9-rr?1PJalBDl*5?eAX*bq5bfcxOD|J)Vk"
    b"Dm{eMSI&(t#!3H!Y}g$~MF;>zJpB^#kRQQWY6>GH3QWS5Wi$;_i3U#T=i3XmkL<%X=*zk@^cBC$8vdlZc(zeYPU`s|`Rf{BY0;}p7BD<N^;9~j"
    b"Hoi_eYjrVqCLGXpilcR(K;s(TeXF0aRNIqzR}wpRZNVUg4b5$eZ?K`|myXZuY-{$b&~584Wv3lvCf$t&t7xQlXeeUBnOG8Y&bqY@ZRoX(@LL73"
    b"zQcUlOSw1leOk892uF#tHMU4tOK@)y*79ENG7j>@@?opD)XY)w47;G3i~m0=Fr=jP>vJ+^oTW;W)vkK4)W~rsYs-^CDh5b>=H1Qm42ztF7O6N-"
    b"Wb^ksyxGYRLyXcJPZ6~S$)9YdqBk2hxOBpsVVkMii|=uH*fI<#-Mw4%`8%W$sS})_j33OvC#?BebSRi$e)FB4f&+qGwWYb#g}v`Qv(5KIA5~#A"
    b"^-ohS3*ZJ$JW#K5a81ibS-(0IbGq<B*$}_QoIrhf_lh7m%=Wi1OOy>1T<Ka26w2Tzxa&uGn-9xs)|kI2(WNWUtj5&C{hk!qbylW9364|(GsCx@"
    b"KS=d}sTf&O!p92vcg$Ad9D%(K$2<5GHsu#X;Unjn@JTDNj;3cMhkm_kz#~WT-fA%v%sWQ8398vrU5hxh=Lvukjug63l;j=s*f~({g#YcbFn$Za"
    b"?36Lec3v7A*KUUho>(~c6~ohCLNBqBdkDc4EySmT8rblYy+*{CM2CXdM<h=sOtLsxkaUC2=p_5!N3i2{z`JmEwGX~S(m>}jD(NNZn4H-6xK5GV"
    b"$=b>?B#fb9vo?6|31d;28ehNdo5Zv4$JBkSZZ5FsJ+v}liAC*nlP==67;Cy1oO&253PX#&=CWUDquuf6poQ*UDP*3Pi1quxyLOL1kCeLkgaC@C"
    b"{PPWMk*cL<kTiNyCg$GUpDGHM;|xvv_Sq=gnmRo*(wcxa3VDk~e^6Ukf;nBK$!0oy3i5sXGk^MnuHc+n!sYnm5ONLl$&>%>#e6BT&v#y+JqMbC"
    b"@fq`s{~0jsTM{V(>i$NXk}G;tYrrkg2##is3Rr#d-B)KYXCOf7lQw!x$O`i^y{`5u_?T@l0<<`?>E54c0e683K~!0yu5!M}24(6VS>dm8NS=0D"
    b"ri?zLCxpp^?4g&Zxz-E*lzq`Ebt;?j0YOp#9<#`k7x(;AqGhwCusny=SiZzrLuJA*89P&D0!}ku6{#Y)(5&yX8A^lxRz#NJHqq*m*FqaFm9J)E"
    b"4J=DUdWA-jus{)#`CWQ3^^1N1hccc}^aRTYXa7&)(d~de!j|r~%I2&o0<dwb!XUklc6Vd(-ve%56ER`cU1H~7dX^FNIiJ9NPD&L`AgR820z{>Y"
    b"Y1Z>@mkJWp3AW!hu&){qr|tVr0++{p<uoM`xC$v+N`31vF+es`qv-U->=dmfbwpf56ByZzorAn@jc5<+kvr77d_|1_{&?Dy>d;sv9V0=($jX~*"
    b"60gUfW)tq;3q{4eLnNrQ&n;q79X|XRaj#$W`)1BTBk}b?YGs_(jry6@O27O<8XExB0lx!q2zNZ9@n5COjp4hm+l#!7z6UHn94D`*u*Q`IXY1rH"
    b"pCQ!u_fg_po_1BsK$KjR?BpW)ew6aGDgY9{f(lj3>6K`-EZxu93VL`WGkZDzl7;16<n$7C|1~Mc^+$l-(p*12?X6$RD5TLW)iYn!Q<bkw+e30M"
    b"IRloA2Y!)TgfECSB)zovuL5-H^XLDk8{^3=RIJ|^Atx|r>mjZQ6OM`LI2kxC?EnFU!(WN=Y$~3>-FJpQ5=Y4SH-7w)o=#ARLejA}@KtIx6kO>|"
    b"{wtyd-A?J)^f=TkW=Fv^jGnDuwh4^#Klh!K`pLDm4#T*3JfYTGM&?%-T#bnIqITy|KQSQ-Tq^9AM?<dV6Yl0Ig}$?yxHuDYb`Sv^S?D=MR7uxF"
    b"NBuL6Jknq9(H??+AAhTN%JWB%Wt4{}o9uW?*7*M}HaFFJj`D2}NhPngl4vGR59m$n0y6i!Y<u?^4|Gvf^HXdQ?@LHwTNJ)*Vf?Eaf8v2Xl%`e$"
    b"#~%Xxauhyof>)Q6^2TKt&utIbH**@Ms=Z*u<`sL-jm~z*ASV#+K`V^mp%^_%pOC^xob9K2P#52lbezI!s_8k6%z4{pWqlRyb<fJh^NgOq;+=2h"
    b"Ft2csz|ENN4IuvA{$6l*?Fg%IMXcaNu?z=~eqOgh!|<c;*9475f!eZ{5WL{znY&61g`}j$|9%<ut^_M}!#Y^RuXJCiKxy$!m5y?|EG7;WQ!1X6"
    b"5&Y~Kybbz(+x!??*)Qw^1eB2VMs-mx4YRI9D1|~@VS*!Oh%AQM(!z{&W-rNrEE!hhSJ<JvJ|Cne$i-ulhEDPw<wW$b2EG8O14WP_(VN!Dy<!4P"
    b"20LJkcYL3ue}WhNnXjav0guagwM$#G6FYWv?%{9k<~>k{B__xO*(i6>koqWDJs5G*QvD4EhX0NxH7@J8X^z>B>>R4nd<8k>D76HtP%=tsM~^*0"
    b"{J0|rQqvvh;EKK8O^b_J@U8|I{>wIMez0;yQyV&F9K!iAxf%+8(%Y!24OfE9+5dl^bjcA7l#PwpT!4Jf!D7<6z0+U<5UuHE9)`E#WlWRHj^QwR"
    b"3Qwj+v|I;A|3PFOeQkBcoEJ(?rzWEZ3CB^S@4uI(&0us)4{V8;%OLep<{hA0DUMDqM~h-1-1qv#QX1))16;${##MOg`;@0pssIYT*$PFzPtmwl"
    b"sKk7VMaW4L;(=rwrjLGGIAPdHC!2x8FcqJC5^5$*KgNGQ0z>T^8{#g~Mgw6iQ+MH6*0CyrepV3NlFd->?6J#|yjE-WRl^f*f}b#Xfs_U7fY=^j"
    b"=Xm%yA?N!yb#$_<9F1>@F?ZalC^eoq2#j1-sFgUWTb${hQ<{u7HrUP~{M1FRoiHX<DVF2{`(0A+VLq7x9qDC!&wtE$RETrr>Hkt6F6*Qi(Dp<_"
    b"yYpA9QG|abc;Ay#Ohif$6G^r)=sLLq78xqzzf3F>rBa9+jxhkZBYzI_KKGpLwyDW$)Z8c(vDuoB@RwFrt4Tce5;UJPM8cT~Hb!&k?6`L3Be~A)"
    b"J0Fo$M_@akL5ssJarSN8T*RZQX$yeku7M*n%5^^yQy=Hl6w*|E0=$2?et#8|QW8g{oIEY8nLV9m0NzmFk8WPK@|Tr<CgwCcEAXWVC`$WF(Q@u%"
    b"Yk8c&J4(e>(~B<nj?9`z(V=JCdG<}+?Xu5z(gN0aE|o&b6aRvKR0b)({fo2EYRsZ$>x8+D&hYRmffmRYuik&CrcDyaU|Ek0S~tTHZ^3tmpg54*"
    b"UjdK!ICIv2f9~7yb0p7qs>q^EtfsD!kD^^CqF=(9lFxhpL7ACu!-Ai%FyFhEsi7rVZ`zdcG0u;DvReK2<*7-nrdQR{_7?C8p!g{bT&1p5NYj`N"
    b"K8X7r@D|M+9>|SqO7U_O@K$<rbTo^f5V*fsfE`7F;@1{(TQkYys=9VWhs=5+HyVk%g)Bh)1b0RYD;6~0$aY&q^Ru*7?_pBUaQa?JJ(!o>&foz!"
    b"{~iIN93i7i*`#j8;?$hePk`~|EHa$~RgV;8bgRg-1j9#L&T{$IfzJWjQ4z1Q6iTx^G-=PD8N$8>t~r+R-WtO%XrZSaPluv-MLa5|!2@qU_zWl3"
    b"7AK`-(dkRT!L<v=GgB%{&^6znnRv3zGa7H}J{$IzQskGa_WRY3pzPl-^gS(4z3M$WytRP9Vc4DNWHzQ{YGCu8Wg%cWa-vd0nyR+>F8I@!ywEFi"
    b"sYnE8nk`S-C45PBjZb9J;|Nw-)S|3Sby<p?Ezc4t`fG$bQ1<l11{n%&C98;$?LP*UE%h-D_#4;sAq637(BQo7f0kkv^ge0b6;k^Ef9{g5*vGBY"
    b"*;_|*(;olHI`b<|G6LDZrVsl}=1>1PD*j|+74I1i4~mw$bJ?QBt$aFN4<=I{L!-W;1&lmG+HoUoqq0_ZMAG?(K-8;t5GVt-Qkf-g-U}u{SpDUe"
    b"%1?W>MaxP1q_l9oXK@~)t-tX+rZ3?%(R4J<wPt6gh*pc<Ktsh;w%S}{Sp3B!vrE4B_~c9r{16jHMHuuwKhHAW+;qPr0@L36b25K|5E~zZ=KUNr"
    b"&xq1;>lg}L<8tw|ka>CdZym&q#VIUuBegU<;w~!yX%cJE6eOXkaAo)bEA%d5TFGQ4j{lX|B?-z#zdT)QQ^Vg>{#;KEhhJxy*~vP4s4JAmop#$("
    b"n|aRHQS~als4VSB83(cQcc4FY=wVzH+YR3=^6u)=cXC(N&EKuv8HK?st{X(FWOdRsYt9U&g3G}U0Z+(^J$f2(#@}Z8-yt2EYH6xh$mp4Xiis_|"
    b"y~SO~B#qqB&vhg+#5XSIzWr!GVI++sMn&CIi05PW=)y0frr`AL2UgP(GElSOGiqGRrC^Yo|JiI@39yY4-E&Xl=zB>IMJVw7v&$?`@R0W6+cmh="
    b"VWqr0HnqHp?+k9LhIb6VB6F4LyFbnNqREQ+TlDK>P2aC^C4>h3>-lbQ=az2aqG^Q0fTEO{cP&%GH&tJAN3fDq3D~AoSZ}2kT-3-QuivY_G!*~$"
    b"k}jq{rJk|K&+g-!mP+#+fAX`8GzHw?Ua)rV17p1Ni8}_R#RO2vSU?2nL#JyC($jAlI)%K%ar&KeU3F`k0E%OmQ<FbF**BieHZf5W2zDg!pKx4e"
    b"o4qtRqK|U|cby0A0lt5lzMF$PLTL`HB@(Qd!qM#HwOopbR0_&EE2QYo4p0oLhs*od?8Q}iq{Mvq@{x!r)k71V>d(?POVG8YJpZ2}{PlZ<d^Ef@"
    b"41SBK+jv8@#40K0V2dTwb|ZBI>nl68X^M?m&6~>**d>*WKQ>!{K)<F*`k}|v!w$m{{2dDhe@{=T@uofdS=(oYk+|Ih`JMK|#$4iKQJ&cii!TnF"
    b"7rR7`&vzlC715h)HH?M?VrsH4lzZnTc8)d7GnqbZ`pm{>6(??2j<ao~YV$Ao-K6zdyHuV~+&EmtZAu%D;h5vmlW~mK@_PnArhWjmt2ZpuY}1o7"
    b"b%K4{I;jN$eA@@8V8|r)xx&fW3e`B91<q|vdOkcGTThOv?;1E$5fZJZG-FHenxa8CM$Ko!oRuH!0dRItKDPE5*PbvlE#-&>c|J^ZOgMm#gM&BH"
    b"d-+Ap_e_;n9Qa69Ip(X2e+8yvXjf(uA?eHX29`x-oyi*@O2RESTU&bvx1wY(57(3bkd_CZY|k8KAGZJDsMTO9J2?pULuW3Jy@>0Z1X-+P3%o0u"
    b"1r?-`3ZxY=FJmN@w2rPg?^q4{HYQ(s#V6UQ7g3*??kt4AXU&D<I><0I%DeB!2x&%jVF=m|=^3Kv(gH}m+Zri>ctnXfKp~G+ea{mjh)?wDqLbt1"
    b"r2iG&O$h4vHAcWMWV;o)NC{!<TM8UEr%GAd*6L3MB@3fujufd9T=&_At4ZFt=;AJ(l&*rz=v5GC-O=UPY%xfAx!Yl>xOEnBA7FMX@ZI2`wt3&T"
    b"KA99nt45xwh{(ondCf;(l2<7~cbjd$ec~RViZWm-13Wd$JNwfsl(HyA#KMX-92_|$<rEF70uKP$Bw&q@zmsVI{t;W`d(DKYbI`qwK@xRE8G>wC"
    b"GwE8sG*i-OvWSy3IhBdA6DYsFsPmq{Um*>auvg?0r;go?&3g5fw6MS;cQy5KOthz!@_z*bVKzz3+zRCL#*OWpO*xKZqU(*H*05pEpP7zoc5j>z"
    b"i)$ZWdrDv$Jwmz5df>&EbhK}=cqEs8jkImh!8Grz*{11{mrb@vvv=pXycNuf2rW>5Q=E?J&P*^Ajy|7%ex=7IsOh|u>WC>+_9QZ2Y0386M;yn|"
    b"Vgf^wC{>q<{i#Dm3|Si%+jCmKIvKeVtbapAIXWo2$|bp*$C-K2gxM`;E<U`wTtfL#OsySr&I;l;0<%$W$g}P5l|l4pzZuF;Vu%?5PM%XyDo>7%"
    b"eaOdQ>lO2H(HTRU>T};wGx`3P>}D;$IKE8nIY4}JNcT@q>Q!vbU5Hv5KWhd%$a{1Nq7M7Y5=G$LWKa;7<w(5BT{HVPr~-2SQDNJ-wp5bt>yyVb"
    b"c}E&{E(R4PoD|uG+Kn5k#VxWdKlL~~&0@^8Bqbd|#AJt#YLP>X6|-2E%W-%lkJfUXKpk5W)itN&brprG7QGW@8q^xio~UmTQDdRL_Ym4}1jgqg"
    b"QkNx=ZALpD2JW8=C*0Prp>Nke8RL<kz$o6~rl<R127a$bncs?!x6w$O{iUQULIidcoN1NBGKi{Vm+^#}AFqG2l0~R?=yIFBvL}e=8p?oflo(FR"
    b"1s0R`c8Qz{;!GTHH;(%aUg3z=W(5Vxwi}MC`wZ^ZfOnBy=DJ9;Yv#55`A%tGknE{1%jEQR8J7o#Q^1n^4@rIU1PAk>#wJ2Fn2Fq-M5N`4#snCm"
    b"TayN<-Bp=m>?&D@o_sk88)r8Hnw{cdWC8Y}5rWiVtSD-mGabD+m^auW@YKRZ=ude~P)o$v2F!hiYM?T0z8f0d5X_*D4S<z|&pG(MDeNyhCggdB"
    b"DMC=+YL{17FhDSwLwqtd0mjvOKttWOyCPE6gx6?V&EWa;z8?u|AbvEk#L*1@ou(f_-SP_j!^Cq9E0MR!x8q-C$=#<vcVHf65e^r_%SVaWz``o1"
    b"G#S6tn-O@o^wg|ukspZf+(9#QMkFJi-zV3I7_|UvAquk;Iwz->Tsk1uIn!W1_^)RW_GEqc9cIZ!!TywhdUX;QTgbfUo_;xMdAW`b+OXN{5HMPn"
    b"Zs%W@wq&B9uW4AtN?(oU`$cb{l4HJ!BygAT%!;+nzhAJ{R-r<t7i3cR8`i7n7{n+g*JAfjvh<|Pvd>@PEUjRh`!=*a8W*8Gam?Gq^R4=NHP!*<"
    b"uA;q-SxLU|FP^sZC`+%_5EOQ8$$eH1ZZ#kD;o*o}o?|*?D7jo%avgx9&Y)z~4W4??FUW{Dw&LDM+L@vOtP)g7yzTRjQEGS?G(Bm;(xgnfb-`xW"
    b"uU1M$I-U}S#V3c=R~2p9Mw2ab^q-A??i`o?7>cX!DO9;(_ZTD{*)8l*Nz=7&z4TkQfbXb>?pY^t+<8yR=8xHdmHPzJI7X|FZ}2sv&rsCBLX->N"
    b"XUR4qrler{)X-OEQ_!Z(tWh}}j;ff3oj&*s^r6yKL_?Nt4Q}CUD3t)CXeHTkugS8pP5!m@rYblhn3|irg_U<eV?idp0V@~tH6s=XOcmLYF6M1-"
    b"Zt5G*R*;;nxjwLzf>o#T-I!8P0E#Cz-G}%#2HmRTHO5B_j55?~E9|R|1`S?6&*|(U%<9#a^$;?)vzvr!9f|v4W=tgH7u1rIPqp);8(M?5xx+Jv"
    b"A>D#be`o62Se)15DV}q)v88m1lX?6(a39s=J`8<ctVwq>O(U*Yb#BgiUqf;p^J{2ts+%HA@y@m}+$@IEZsaS}CN+c$vRgEE?*uU8v5j!g)K#%t"
    b"nxj9N-zHZY$Y92nbq0!Ke&L(v-v2%p&B2^L?14y|tkppgjx94$y_++4hMU6T&ek;`EXTM6_{vuAGe)$H<OJS5OVh@lwkT09Ge?KA$e&0i5L7Yl"
    b"_o{sWXm@i)TJ6N%C?9|Y3=Uj9XZq6Cyk}EtB{<g-w+pt#@HqU>7Uu33dt$Gj<(xM@?oCO(33+%9JO^e0qx3rt_&#w#<LrMWo*|?#Ej$(Pbf2%c"
    b"lhEr0P%AC&`>c*}>d;ML=W6oL1k97rc1Du4R?I|fdSqL$PRi23WKdCNkU(9dAN&nEbxmN>nMQ$%f)PIbEp4tk%ibTK=*`eAw+{c})}u#B!N4J0"
    b"G~;)+i7zV~>+r)%+;c_T4MX@my(3#-QA^X9U~3Zsjp1+7m|T)E{OvKU^TZS`<0yOJc;pe0hCgcVtI;<`!B<zhZ_a#>azn@sHK{8k=4)X$;qv-k"
    b"JxEfeJE?Z;1nt>)(@IjzbiV$DRmq!3T>FHnc(#Fn@mNNqFL%+XqGTcHDhjw}bF2}^#QfX=B}+IfZ7VIdk7^0ubPk)r?GXx(c)+|kUN)VjVw}L^"
    b"9XLlBR%y;{9&mp2OxKUN&wV|l9D_v79CeUH<HB>F;p>JS-Qs1hQg+_dTzA~kz-&N)PnG(@zdVxXnSlAQfG^e%SmLGY6pq?qMt(1()uJRZI0iNA"
    b"9;!N2j(gQUYdFLEWRZj>mxC&E=~Uo;?ZB~@8F5YMow=r22Cx?&jSdzb$vWXG5+r&U)Rl0bC+nqY9&krUBX|Bj!!!TU<%^ut&W_n2V<P&Tll<dr"
    b"lLbDU^eEv&xoeW6)YEzVmU5Zi(Nvy4M!Yh<5P_FS5bq>+Dm`o|rHeod`b)gR%aHmaYcPv3HK~dA*nS)idzz}4t{7d)`ZgfwEh#ZQhG7$18}53x"
    b"Ca;^<p4?QI^@}df4<7Mh-3QTiIBt!1r5~-aINrN-#&hCR^e!NA(|thMp0NU73$G+urtG&z=WVx`@4PAk-J2`Bu(IVZhFpKMiLv>Wp&;Y0L#Jlh"
    b"CBYB+oruPM*1=iymb=O+?m2!6#lrR%Gs0%T1X=1ZRqz>Sg@}ba<J{6<nE@VYz+K{}E#a27@2esUEu#{Pr1qq?F%6S&{p3>K&XL#VmQgpaYdak&"
    b"<}@T{ld8Sls1GUU%y&==6A-UA5FLV&746za=H?dH?zeJeh4P<B?lT@(YNoGpa{jeTH!=h(c>jn108Z9Zc4)MT%)I`V(f&KR9fGyM-4NpB$;XWg"
    b"G{a2EKO3Qu!(B`xn#a;NG-)}-NgSh!h34JrZ_6KXjt8&*l^bEIJ8{#uI^MYUN!*AK(khBf<x~}WkNIgAglO?Rk{o~SQVrp5oBPKuB{gg}Mck<G"
    b"Pc<^JuaF<xDJ?MzG;3?V|9$^S?*5fj2OC@L9xeY?+VoyTN}Cy~PihQ><b^Nz=lOa|ETkI{oN}S!m2+|gySd`^p-YxA`mYkPVEJSSiODm2yod?U"
    b"A4)^_<eD%JZup-Dg)sh3Ha*I|Wa6=g&lHYO&|EhuIG1P4X#~>@+UgA1Bym3h&s0OI>7Kbe;p8gw1gq3Q$$~8LkFs$2Ne#?F*&n>;gghckH~dp;"
    b"IPlJf#_?naMD`S4UeYv)SGlLSs1}GfJ!MiDUUg_JNB&Q~lp$!I8e{|G>}^JtOCW-$kgj6rn1l-V^nITFeVCOQU0mIpeFOalS8H4mbC&YmDM2mk"
    b"qk-t@nBhF1lo`{?tabknNEGK|f>vt5V`*3MJt}8Vr|1c6b3ij<D2z4U1`)=CgJj&QJKoS+MB&{pQ^_LCEX@wQO@!Dg9k0zpC}NV?cv}GQwuKpK"
    b"!SwdxLM^H8g@8EUz_qRk>1xHeo+Tg{kx(UC$E|-)O$+aX(k%c5Do5U*??~49r_B24gC(#WE!L5H<ZOM{>Jwcfra1w-sSin4ge0WZYY3gn^uPR2"
    b"l>yDXDe!FpXwnmWR&cQ%gwxjVL*=FJZmb)lIp>IH{wq$Noav?IKwfHe*O0>O<w1ks1l1JYbrm8u74@8qfu~4?A%7E?BBOF_iNU<e>-EKMky_Dx"
    b"Zi*Q7+2q<=%k<_{HC^=!S|!_$r;5xTT2xu(uW3}nDVk6FW1T*cbXV<teMKta*zP;#&2uE_5(Ev1u6#OJ_@eMfin-<|ROa}LAk|P{YRlhNM!Lw}"
    b"p~%z}?X;4Gohg;xas8N0n6~BZz~PgpPV}aZS(ZtZC($7J4lDIl64p)knEZ|uQ-lcSO1I0lh1YHUh!>+4M`eOZR+RjLU~Jio?1{Ru5JdvyHKf(C"
    b">6>Z>W3Gk4G`YmA#8k3|H_{VL+Ww@`?&(uJr}pd8JZ4obai_1h*Xxg}XXl^Rc?d<aMh5Y2YjFgaChQrvjxGOJ6CS3YPV#03J7$^hP61OX9w^-5"
    b"u*YoVg7|Kut$DpfR!?0s67s{l;h{z9)oyl=@Z37nn6CuwT4}{Cra}>5Je4hR@Mua=`=Qv2VJ;qgP{G?f7_{N|>~BXK{~r2w7Vjg;XL^=!J$rKS"
    b"vKw#!C={7Oe-zrwsCeqTTb&yc4qRtzzQcNPp6U4aNf|4~Lan9BFrJ~(CM|I;0e`R43JQL=V^cU?ksEPT>$DLc9IY_+PDZ8gq>T8GUTPsJzXmX="
    b"2Saq-(GeaaU86fA94e!)<2)wEkl=FZGF4EKe-}+lTgPbIgoLjf$<px}?R=6}%ocNGWFlk3y+%R}cs)jW#Gotng#XCYk&FsBg2CoK=Ufm1&Iz<d"
    b"1@Cn}1>M_CMp&|M*_#Ex=H}q*V^@N`ck&2Pdrx99Hw7NhUJ>JZDFAMokB&A}SYc~K`=*5NG6-#-@GH~qn51X5Dl+<{D40SNwz?wF!Vd-EFdc9!"
    b"lo!h<w+52k%0t&);eigO0UNq3(4#yXQu$OwN}%t3*@D(-ws8+ab%UKua=<nt>n-?8@~o!UVz{94N4_GKVS;VFekRo$1x3RwAi6=MH<x^EDy={X"
    b"W|{lmz$cwFp{Pt0MWjeQSDUxi<wC9IaQ6WC{L12u>qAaTaCA?B4O|Zt5)RlPffyJSyw{}K%vyxl`0u<CN?~_BqL6(=@q4iVy<KIfTBGWE(ljg+"
    b"&4G@^Fj^}wpPQcf_w?`1ahdUfM(UiL*`<^j;3D%-H&JKgo{V4_7lmL)#-p4|S?8_dEVR-Jr-vph{T&0NN-FmRmp5U{bCBoJH-aGGFUmS)vb7~Q"
    b"cd1h7i&<R%KA7uI6z1($E;)ZFdZjS7)}yxDC&Q<<x5!~;bF%ux)RuE)g${5RQGs`N?YH?ZgzAQE@?aFh1|^10ZbpA6l@A(%ip9?tL9E*0p3ht6"
    b"c9Xs{hxJkNgUtqI9o0}YXsa;3EH=DJp>GGDJf^Af!{)+6+Mwv3qTcEnGi>(sH`$4sP2*6%7?X>}kBB&R^>+bn&9JM`YCX~)SpsAOp-nfs{FOFc"
    b"w(?N;tWEN>B{N#O19RO{W&h|7`Hh?Z>aq8RzeaxMkom`n8F^SXM5q4$+s4vK;ElXTiJweG`Ub2j{fxIQJKU4vhz?_EL<igr$J{22uk$Dv*D)-5"
    b"uw)bh)jevHNvQ8y*HS}k^76(ax7vC3@keQ1DmvK|w^pYc#r=2PNvN@Rar0WwXfK`+N?LF8L6*vGB#-RNskgU;Uu-=~ORXntGR!;TOX<-UN05)l"
    b"?4Ro3Pjlka)4)XDkwx{L4QDyiUGMj>2Qt8}=%&eD;ZNONtwkU?Zt1<>e^jDeB-A_t=lZAc4y3XX#$S%I?i4M0$?vAOYq4Td4!2nm0P09zeSbrJ"
    b"DTjor3wr%mE+{p@Np`wSpvk`cEt4o|+8ei5z*;g8p*QM^y%2t$u!w&;ZX1*%;5sqb`G)aDPhZwTlzt^Z-5HmB+J9mpZLCWuuoJ^>7<9`LiRHUs"
    b"zpF&#eW;Q~>mFW6HXTNp9p+$iB;R46K{;y8YSU(tMw%)l`Zw74HB6K#%vW!!c`Z;;?~IN)J)0pc=^xE`B$PSod7YakrE0HcG1M8zMafZPqI%Cp"
    b"%)^_wgXYTjB~5#y%r|!2vCHCtKY%6AIfM0LD9h0_v$y(*>|6?-h;M8<C!!?Wv>a@{V#X_?eT3fee!dNIe4--Cpk<%j8W_t1JeN-DlP8AOfVkEK"
    b"M~(p{Bxy}8fIX;rM$;H_I4_=|!PVBm^N<cW0EBtkdrx++B)c|O?%AV^hz=~3b}L5XECYsKC3rG}Ifg*dXO;POS)`=t2a#=Q8ZBhbYqZ}Jc_@eA"
    b"+=i`Ax$~VQ?KwOqYYNP~j7z9yonBSA9TRXmncb3b?HmUb?ew{)`A3<UmF+TlVJ6Cs@Gf&_!dECoOt?#SaO#`^oPB|TjUC@#y=aG+6;3^5*!dG-"
    b"3r=_hILBpE6Yt%glSf0c1j1)v0E@8=_3CJE?_Xme{C~oH>1cXc8Ylv#C+D!=>z-g5Rx0r<)Y*Y-zgzW`#k)7cQc3fA_<SA%CQrQlOFSqax~R3U"
    b"z0X;Dr<d<1-lAm}A+zK$PO=ZmaNh$ZwoxcNs__(BNa0wFG%uN!`5#M0eF!lukewJEN5(%bE8wd+Wul053K!xI&qJTdb)1uAwKfp@VIr_yH3_q|"
    b"D!KV+J{CMYQ4OI1!LOMzydHv4Y=wVO&acvkGyfY=%V4ysSiWbIPT;K<H>$|JTug_Bl?P6@GKteo{+~wjTWyGB_Si2K!!!@K&^X?OKbACm#Y9M$"
    b";v{=+pAxQZ-g^N&R{}aqEPGR@>VC(M-{8`yQ~1fXb<O?7ae7Zo6q@Qd`}#(vTIAV~4mL!vqL>LuxKpG2h5xTN@rI2e`<WOEm8RWYf?*6*;Z;q6"
    b"YwFL2grpngHIORwy=R9qYWa)6fgF8}4>*Yo;MW#vXA56J@_P<!i>n+Xv}up*Kll|`!|%KMWs8wzvrV44Ki|CZj1RX5GWT+DWQnW;b--j1c=(4C"
    b"djC>S&yo|8kbKWE|A<VNdyw0U_d5(4sD)g(NSSyT^vr>P)aUTzBbY9Y##Tsju(`4Mbpl${pKG5C*3Cd*{Iom=Yh&AAlL1BD-;Tbl+oL2QJ?UFq"
    b"UVZE`X&%}vT}?~JhuI9oWKXSEs676;APbcAJ5ttPAegSmugSGylcRYB8<5Msml{JpgKER{^ZnLk{RC^16XE6-uzLjt5P9Q2TT9XI-Jk(Hmf^Nu"
    b"4Uh5)?)hwz`BgqT_184QOI{o@fTW*m>j*NCNe_6O9d)(A&aT;TlXG1mnjd1%0v>P6%6puXPX;MN;q;Egm}enId#IB;LHyRv*ZYC`WPI<*%0(&-"
    b"q7MmH$NsHl@s_-v5>5x_{n3w7->JjRvn?~DkKrS&&3|3;>{PbuKU1Pm3q1>-S=1lrGw;P6T&0>%D(*QbNB{VJ#RZ2BRt{A7;I$C<l!OM8YM_Pp"
    b"W(z8UdMi}zcR-|<Y#1z0+=N3V0>YGzHZNFIRxAz>umuiMl}^H^-d|$`FC>QXmh}Sqi2cUgw8i>!mWKJgc_cZjgu0-Q5*UsqoZR#qd0L6_Xwy#w"
    b"bINFRrR$wpGAz8|@7}gecdrzsehAytg6k;eb8jQ}{bZ9k?_D^B`xOtatRcr(N<Jzi=ABpt9|3=|nwCg42kAfKZhoG<PGrp=Shb8lsrLE~{18Si"
    b"InHYy&htM5wH363CLh=en9eU8Pw3F#_a!QU_JYj|Uw=mwNqerm<0oF*!`@Y}0qr?eOo~+QT>w$6*FP}PTBvb}SVtQ{f0V2{Apk910IAw`@6x15"
    b"b)IGBL~of)*W7|ez&=!JLMzML{FS?!Hf1I*06oLYM8>dMQfORndL1OtjGJZ|%0Q`4qyzWVul}I2X2&4r6}^X!55NfekRDn>@D+<UN$b52IYu_i"
    b"IU!vQ$-l$RR!2si1LphKr1|_}a<|&C^Gzd4b4*%QxHBX0MTjHWf;O2IK`DDglm^Dd5f)WcCTnQN-EEaiP{p=1jBtuB6D3V?H_FVeO-gf(jGg6C"
    b">VXKr?}pZDzh&*RfbFvm;q$M{h3KK5aq8PO8SXjO#JlnYfU6!8P)&!mlwO^Td&94#z9Ai``Av#<y?=?cH~(`Vl7Sfxo*acjZ_FrNI=91Rf8)6I"
    b"zO!mtnJ5yEs>rUt+XXTn6$VihTZ}k?l|{fP81~WS?B36P!qy<2NFDM4$oF~Y`2&G0U^<kRRE58=q*SM08Tq{~4$?LG&uhdL%T7K(G1kWe(@G@O"
    b"S8|!P%+<b@PK)F*3p78aufnp$*<G~*KbZ${f)V|(0|M4)9ox{2yaFmmP0*8fa+FpCSOF8+%#2I#Vg||&wv1JuQ{d2_Y6o=LZ@zgFSwg8tcg8+&"
    b"G$JuPLCJW3^c*xk%Pg#XDRPI3i#Dt!l*~>8C_Mu$3KQt1^$yp}1U3v$gt@J^18?hhMcB0(?SAA^^KJO;uk3YOAKpEuWt|S1o3;I3E>MN>T7<^G"
    b"NK$HXg_7i&GaJV{?6|cU)@;mQmoT1zH)qfwnoS$GMqXrYJ-Ovy#aQ{h@kQ1V<siFOyfSnVgkA&xHxzDWTnI<-fk)%k7R(Mm2hNMNa>NbN91<lg"
    b"=6dE=+zk7qn8@}WiP)AqiSX#iBDfTvz_{{csK08H8QSbkei09k0@h$>26%lW5&ud{FD+O|PSeA?{`dEYHXNE-DA;Q-D{E-EhU;D@Jl7;;)(5``"
    b"^R9_wctBTt^UzM35<!zqN6rTEat77#9iOO#?iPp9a~J5Uhz1y12CQ;r%}i&TxuO9sWSAN>Mwhv=k0n{4j1FM=tF^}h_Pp4VEWv(~FIbCW;M%~R"
    b"Rb#)#79{N7pJ$ZhT#eqXWt6*1vc8WW>}!IbS}>Ym`yxw$hg&U77#LQ8IO|xb1K9ydXk6C6isy;n*45$GH!DD#`{Cm8itPphy)ZWQ2DYXRO7P#`"
    b"0J8Cm{HCWkOAZ(J`~*KU3i3!5=%i|$9O|vnO6Qq(uO3k|Yu;PJyIbeGN$x6#YY*Ug+#^o)H{yGfc-T(`cRLYl4VWx99|y5}|EZC%MZQAZ7<z|r"
    b"??f3r#$l6X0!9I|ZUamrR=MfMN&_<t{OWUUA@p2m>hEV!cKQ>ZKmBj4J7Vjv1n!M}%Jyp71Ak8Y`4bWkVpb?N{I4-pi1Mo<qv0^7Q4w7}J%P4K"
    b"`j3)~O*@+}Emwi0&tE`Gk(P33?`gmUP8H<FJ`04t<g=s}p%0wsEhDq2BhL4R^_q2^eYRq!1d;Bme`*n~KmxidC7xQX5F7rCqXEd*AB3qpC)m%8"
    b"y-%>y8d$w7+t#N}6hYi_<@go1m||paM<SSQjkd8ui}N6~1ACL5Rv(){iRYpJ2T&!2HMq%ojogg%@D|H@`~^~|q%`L_`t^o5rZbre3}BQxA=xF~"
    b"L{RiT(<<U!ixZRBWtl|Eo{TScO{Kf7>lG^e&O-+RStIvwjeqx28T0Od1eWgri2T~c5L?a)Vyeph!Q0ziC`0~23Y=e#H$y5!sV5hWp_o<kTQmta"
    b"NB$E7OUE{p&C64uW5JAm8Ss*L5u{>lXw#Mv+vjnC(x7%9ejd{*p`dFdYM2zkc`EOx&89gxuX1}6_0zoBybjQ@PYMY4b-@{!HtvH~scH!N+X1-g"
    b"->*3SDm+W#plsjIl@6!`9sVOs4VKfi#!smhBvyccV<82pd5d>v)cj6`??v8AI3csB?kmzj$WWa%7I_A4px-CK><=tRWB<D6_5q!c99*mePB)!h"
    b")yIKbmVwKsi95`zs$whq;-tvB%hJh{ph*hJB%FT#QwNFUeF|1mV@VPHj(u{(SVlpDV|@B5dmi@r-}MM-zV>MI+cTEaJ<wcpvNnHVWeXNRbI2C9"
    b"Tq~yqE98q~u{9%sozKGfiy6mcjR=7;g00fv!Cy>!_Wg`6rQWR~z&4~y4G6CWSos!=-Be<3`w8X6z>XedS^%Oi0FTG)HcbL4E!bI=9-Pp?k^PK0"
    b"gC<8YO=4r`mdC90P9q|tRXidSb?FSwoIAi<mj@{?KY!+Yc!zHBRJ3gWGIeq_l`EddOjk(A%z<h`YOn{Jxous*C82y5_V?TN9#@4fKSlErcC8pl"
    b"Ue*+Pr>*WmKEe8f2DOxZv6e<k@u}u3%gRewkcBvb?+EbdM8XCn<QN)BJT9fn-%KFChf$J0!m66#*?GAa+RzN-``nG>shObAxA`;G31Xh0d2F7k"
    b"n4Kuucj#P~GM1mVn?}?3&=G>&Y<<CA>D#=J6yRS_+hu)bC|Lx!^J$`+<z^lgw@`#yY`G9S!LrPTrJ<w`jI0KVfP;ZIe$Pf%MkC;Ft|5aNSe-2n"
    b"s7!!dRHr@PB~$gB_~={0A>)B1_0iW>Jom&J+DIAw>*z2F^N1wfOlN2UoW_?*y@lLWYjHLxe6w25rM3{j0(*QX%J)f6ngel?eb<Set}3<KqbZQf"
    b"Ci&+(UdRyE!t*GacK3_7$KUQ80W*rbH~?^;y0**$@#_NqAWh+WOW*N+6R<=IIw%odTh^ZiDU~)*2e}aY9xIL+65V7Ylk$iw;qR1{CImhJ07mj3"
    b"H<9`QQQ07uZVh)GVB6#qcaX8N{ReO#Gb-$zd1?%7TGa4)OKn<$5f0oG>`#si>c7fg*UBMZ)s9H23;4cxi+1Fic};Nba8H)-<+|NH!TUC9>4Gk_"
    b"<LF?@mTAb((6a?|AKA73<<PP#=*j(_%%<;YzfNfZiErJJ;ZW`vlJWrUxD9g|jH`=}sthXA5k}R6p5y@a`h1^)jrswJZ2if1z1Gw0{xUro=L&<S"
    b"4WVbhet3NbDYL~b_oDs60QKIFWhqI9sNawp!I+=k&ssAh<g4fw>PgYNh=&>+r{_LcSzG2~O)ltw5q4X!+r=3rATH~0^8$m7v>(syk19BhFLJpC"
    b"VsNK>2jNZ({v_WW7XX=iTG816#n6Rh2+x)mThq0+*^}C{)jKH)<um9z<Z~R1s`1H;AE9%O63lp_mzLNUDW9kixBH#;WFMwOApSogq+@Z2)obxW"
    b"I7yx+tQ#}AJHrL4@ryzE%jIgTW2hbsikktW0PJ%){?2Scwz$msjeJFVq&|NZGrP;$w3TG_9qfZHH2UeD?1S8zu%TcgbogNQ80`Q`%Q+jLcI-@$"
    b"KbINL{5>gnC+EX8K@6U7BgujP==W$-68*#g&o|3>b7t<H`Kec&8Y<oxPS{<lY(pAq*Ve0)Yfr|5lOzr`>T!C1@11aNTlDWvAZp`0Ryn2cuoNuV"
    b"J|gn|H?XnKO`+B9vZ$dVjx8C8yGpJ%A5_7m^+fI81Cm*;qQ#Zq_85HgZDcz#W|IDTH0#-QLM%vi20nGtGsHI+#(9?yoJGxu`e#bMXa7ni>n^*>"
    b"3=)xQ+Mx7Huw+DQX5ub8qO%#xth~9)e>4?Mt}VS+%<9hDVj|xmXM7906Ba4UYni27mdr8aex>vYzv<}_py7%1r4X-Q3GfxFaRvbz-=3A`K=JnO"
    b"gzg35=-B7Kfajs#YRmDYLyPTJu!>_&mnUsQ#*HJ6IN?dfsin<R>C=6SnS8zRS3#&teRAQ4V<)!{u|t3GGs<n;LeW{8+U|Z2ugm9hl7MFK!lhKG"
    b"mh)K;o`{FEn5(l!RTrBWvg`R{&_5EJN`Y0@eIMplj&#TLE5!MqdEy%L;rpIIJzLzF%dN%NKFKaIwY(G-Dpulosd5488Jgt#ms}PTxLyBVh?h+j"
    b"Cel_&Y(wz3&RIs0xk}wTPr()LI^9S`UPgUvXQ!ZdvbTozR*jS5Kd}U{<KD7WACMQvKACbDtadBK@~&Yt_iZ7bNRbfH5B^4U{5~Gv=zbJ5o}zZ?"
    b"!g>l-HK}f)Hal2nl>w^Z#VmCe8l^iJr?JYLOYw=zR}@k#X7h~oia%&-%qboOu4WJ%!_mf_Wgpbcdrv{1rn~j_p;PQBG=sH|zJ?fVj;VUKnzG}w"
    b"uiPU{xXEM47U|7YmI2;W?wv1p5eKSvFi$1wp|derE1cR&1ST9W=NK7kk=Znm*dI#yX9kxnkuqVAqCi;7nlaU5K)<5C?~ze$)oU~=lsI`~KTLc&"
    b"m!M6TRiem%r;kW8&uT~n=)Yn+368Tep%B57vmPycmh55ZKa@Fp=1R4woH8IL<?Ht^kw^9U6|71i#xt%k%_!rqQ&;%=><x-Fcg(%%Fm&(7I@*sS"
    b"$b7TUEQA?d!;^3!i+^ZF)#dev)(y>bHP9^s%mJ?C$KRzKF69R%Nvzj=QTGU#Jz5rKIWCI3V_%f)D``zlAXkoWKZ}Ufn#qOymOa*vW>x9rCfQ3{"
    b"`=k0YC@q<Zjjd@=zE6h@hO9YTy=t6VjhNwtkz9FjFWS|pS!NU%lt0jD$$@1OT^)no#ePHf?ibQ~s(?^I{#_e)vD$4~8s+-_mZA=g0GMYK!jgAQ"
    b"vD(Zw{d7E~t*nE$i9G(+Z@W-HA%{xHw;Ch!jz<v;_Q{T;ocg{pQlt`ekI4*_3ZqdPg4{j0Yl?Fd_%k6K83Gdk-FzK4a!<=nv2yIqOUz{~!X{Ix"
    b"E#P1pA8KLcnx(HZeoI7Ov>jElJAEQ-g{L9ZU*%Myt5hR<ys=*Ut{F7TSbl4S^e|W0tzSaS&6oEA$uO2LuocT22KEl*<eBw)uz<e0&WYr6nptRu"
    b"FN_$a9ZfcjG`mpY`XbH}Oz2QKYRywKDq6so$y6~(8Dn?X`bh_3fa3Cst+_{A=Hsz|(qub(pFhV<mc6aP6Yw_MlJk$5Vx;EU=5hL^Ych}Rz0i(3"
    b"{H{Fp7Ij8V*X+iy#8FV}b)QP17KWB4MU(!V-dzm3?j{0;%UK0%FN3U_r8(Qrl;A*ag!X22UGif4B(-N$F7Vl2TB^~m2p)hNXNBYHN_w^D+NxkE"
    b"l#U$|r(i9#&M9)WZYP>(#TJVBS_WB?9vYLV9*XwtO$tvZQlN$msFJ9{c``wDfmcaA@%}r{{4(h^L2B1>t>_PcLTifcelkG8xY}nD?|JQiWo{QZ"
    b"ZTM^{z77Kmo#;$^CTe^!TMNB58;v^5N<ohPdUUMxU!M6UDkMuuP1*gny)t(epXC^yWeWHd{n471+ic}4Um1=)*4D!~{NMkPY{I#qgq=J{<I$r<"
    b"HlgO-_|yA;jLpvR=%&^t>`I*D8sWB$2;IJ^{t_&w`}lh{tmrfnbZzdv-y4+TE(`C^^VWJk_)gCycA3wkumE!_+q|gA421s3@BP_xcf8Mhtb{O%"
    b"P$adisAn9$@3LKsF>d=rWBGmDr9sk9*iX4lO-AjfPl{z<rC{hbk&WuoT$DH>C$j44O>V@mny+kfmdZ?{lz#D0Y@MPhJvcce;%oyx{eQxQe7Mbw"
    b">Gi*^rJM)TvZWTp)21c%WwM@?w2^-tUm|vGkGI@b4{%;@W)-neE&+7nl-Y!{ii@|X-Ysu<G{Q>q&>WCj#2h=TUJp&xY<1=AD&*C##lahVEnKJj"
    b"wU2vy%_(>#T)WroFI&|Ag;thEL?7!A<t)F8-f(67g<+7FdsOd=Xt(V-IUWy4@zw6)#}+8#V;St_+RAp~4T;hH-eZTlR3&7&8cL_z^EYXrlOsN1"
    b"RNG4Fv5kDf9=(HvXPr~1?;s#8aEqsdgmPiGyGHnqaqpCqJ}hWm+0}Qq&#ktdMFuZ4nwr+hKQd=5!tx4)t3N-MFz0H9hd|UO+n%Z6&K}YKj9NM<"
    b"B#)c|_6>x7O<J$>^npH^;iHRJhc_3@wf29Px=G5T*rMZ;t6mPs6=CNXVJizWwy=lfyU4n(amM0592pwWHMCsTYirXF+j1JlshZ8p4@~4v)MfJL"
    b"1UsUX2sPa+P5Qx(z6P@ZFI2WF?6Rl4v+uKe66oC~@&9gbv6m)?UJ;dKJ&9ZyxMpX!#srDIRZQ7_4ZFjGZESug<1>2O|8ODZ9wliRo7!0L%&GYT"
    b"1Jg;9eq0WWbuvI6#hp>tQMmMXPkGUvfsnEn$fG}IZkTuYZoqZ6KsDs#K3L6qn~U~b|IV5E7<(Do1&*VfEOz}pCTEEqlFo9^e6uHJYCJ6=n#v{@"
    b"_1IS8;<3dzTb|H`w0*5QB7evz#?-LLzOS?gzd#xqqQy4!P=89dHkg-Zy43%ZIt$PEzH-+au{68&vk!&c{=iXZFv3m;AL;6I&M915`xB#%D$%Kd"
    b"<NeSSsP!ly%5yx7+L_Zl65F0dDayDOpSH!T6|ctU4-iPY;+Lvyr|f{cF>1-Vxn;X4y!=gsye?y5g3!VA9!lX^KwVY#ckv$KuezqUzp#70QT5;v"
    b"YW>Qx2rutkE9`G8aP<3tg424vq1ky*uMl=?R_U|1%M<>B_a3d`q;=^b%P(;km+$RNi2w7FhP#5INIY)-Eh5yjj+=ywlQTDxqCwR8&T&o@_x-PH"
    b"M*G`{mVH4CdVGh57-v=S8k&WcB!w~^6v}&<+*t_kzD2HLgYvTJWo$$r=Xq_Y-$aC4FIL{sNOpJYTThW`{Fwf+j67df1xu03*Yt*=OU>Yw@{~mn"
    b"VdRrP{|So_tl8jsi)ORkO)4@cOGUQq@ySygNhBaUD`U@=;2Ec5QFv)lw`&xKc*R_#VwD`9Yr&|?ABa`o1xs!G9ehR=E1C0G)(|e?Sz3MT#>H*4"
    b"m#9$aHxcMEVe5WK2bi!I^||?=pJXkJ&UQ0bnVnZC5f~1LCpkOFSyyAPsV2ps?d4zLnVV_?vwy$wMbRYZ;<mGX8~z&<+-1_FpUU1%cz`c+&iin+"
    b"7|N0M)+lUh7v*S|ijnO1rwjKg#zy@24RSPJe-Z0+MWg89Dvd8-ShMKgo}%rR!`#?udz9hn>RnRE9Y(9T#g0>{iceN$<6T*i6-JOzXRh2aJYhO!"
    b"t}%49*qQV#|MGAkuNX+P7B_OC*RiDBrj#fWBUFUVA7#ih=9Uxl#HfLza}_s!+jYHT-#kk4FxO(JTgt}N0XUSNjP{4p{VCGZYs^i{=%GKcN`1=5"
    b"-5_{%QCHSU8bD{ih-zU2+;c=zh~aDf2Q|YiQ)EI!N&6kcoXuQU@YwhIpmgoiv&p>U9R^lYqAI$jj!_!ekBTxJETiolhYp%>YRs*u%n`ilA*mY7"
    b"z+p()`DW&(ELijMF^88jB)Bg-<+=`bAvxf}fH=|L2?9Oc=lLJx!vIyQY(PrC$)+|#QR<HZCuw`Z^p>SqJ7Wr{Uj_jxwLOXJ+Em2)F%{HOde<V("
    b")_&U^$SRb1IBM}pxyIXR)gU5{1xkL(uuq;NwjO<>-msXlqf9V$6^U7L8dMI`9FwDWOih<b`<}{d`&&DcH`7#j)j}YTY(={p>pB|Z8x1Z-$uZOX"
    b"GYI^`4@PD?c|V|)^ba|_e*LwVqNo7?71wE%zZ6nz5@8A5!uTAlzS+y~jY+(9p*1sdOgPb!g4}Mmqt>0SJI$&s7*PtXt}3{?GP>^733SY7u5&YT"
    b"*HTH*9*uShc}AQ_9mlU2zoT#m>6>F63gilwbWxyh*DQSR#!-){M?*L1p40_J9qjg+E|TvJ9~qVm$ag{^5X%|L8o@WJ6grt(!mw$oJ=z>yX?w>l"
    b"Q!oVtl1+(PN34Wxq!(AHG(fdYRy3+_e&?h1uh)#Opu7>d5!9|(OB!sf))%bd#tB=gZyF#!VM0N9$8N?f&C)|K$uz1wmv&}(FHDr#+7a=}l{M(k"
    b"@c%xItG-`0cjFk&XIMKn|8Xr^huKe1f!Zt0$J3J-fQxDNZpCIE8YxYFhFvc{a7!cK56R;_q)4UOF$y_O^k<UmkEh^ohGO>z^=1rav`D8`e+73R"
    b"d26yLHNB~<oftvqUJ(&-AXl{l(ZTC=@>SK0xcAN;Mf<J4pd*?I(~m+v@>s71Gi=~MU(w6rAP~3o2Z;uTlatOaI;QZBpwtw;S9{b#bW5Y;JY6H{"
    b"JwxM>#%JwbMP}dZ4h?9zMX2qr|9ezyI+tP2m{V)O<y<Y!uPr=S=k9rh_}}wxp`(2zwc+TRKH~5yg|OJmM{F+4>?2as|I3M}y1<%FU}btubT_Fc"
    b"<wsG=44=^(VdZ~K=e#r%uz*?KqOz>Ke$v+hNfiL7KE(6i0+rukfv$T(z~46AM*nz=P$^GrlT5C{I4v^XSsZPkG6=Nj6MNUBl$?oy61PWvR?R9&"
    b"glzq(X|Ow^STXq_YA4JhqI_r4R=A7J>%RZRq&R-XjAo|)KJK$@3wmlxT|ARF81Nb}X35nh)MJ_LrGSg0`ROuLievKq#63s|FXusxv?S|HNTGOJ"
    b"3t7F92yEW9s7J04@v4^s$t@gT^Gp|QMDe1ssm|m(nWghDq`G(i?<BajgR1(kF^R7HiV!hM=%CmOc9%|On0M4%q3_kAD&F1!fR>B>TAvKLLjhIM"
    b";>-O-l;n5VCWq{gYqJLI-u-F_D??JE43XN3?Gbg9KA|B^re7+OduRwuca}?Mc+4wTegnN_SUW#{asK^%n|R?H5rm+8VLPd>Ya*QqNua0iqXbEd"
    b"iOQxY3qZ5viY<+;%0ad<&P;YZJcMM<vak>Lcp>p*u{vKyfn!!DgjvtnE3D5A${WtxI$BqW=&Li5E?svrsVl%YMot;83|+QmlsNLU2$jg57ZV@3"
    b"M|Ytsn>y;~hxPF<$#M#l@0vn|3jnxl0a}!?Do><EIxWZq5prsPNG0!R819xRN4R%|&651?YM$Z^gv&ikVUgEL5S}B5`=bC?DEYfom;wrUlqu69"
    b"j&d5<F8@Jf<#pyux!u@gRVM5jkRzm%sUio&HZN%4v#lvVi<t2MFU>D4;xO7w98IG=%OgEgZk!$K7Lp8EEGpsw-=t#|9ec^5C~-ehZpkO%u*|(s"
    b"R=+RJj`1Gg43xxCNXw`g?vZ1^1(URK$^#aN;BAY52vOp6SuGiJ09zr=-0O~Ps-tXvma)jWc@uzK*0BT9yEN>OynQE?ZfCFzkkZO_cD7!_fd}{x"
    b"l%xe`WH56;N2ceZ{2ALiRo_Hz&++$<Zb$mpdPeklKn9UI%LoL-cGrfHg*e`uWE_oEe{t#GHZmSNmEKa`z-gEJ3o>OP70FK*{VQJcxJq5!CcZkd"
    b"g2;EH8ayvDzBXW(0$}w`ya{F0@5lTs%%pj53+Q{OGK`2CZX^(1df-O7v4s`&TfVfD2GBoA6VWIdnn)RXiXLM*I;M~zc^+>Py8x%1k}3-kfZfxB"
    b"WVBaYfp3T-!yWgtt#~5ed$jMEuxA7I3@$ksEV@ch{vI8bDCE{;eY15lxr`2NUyD;}L?b}wF1O8q&jOaJ_h;i_c*mV|y|Ie|0&~$>5iNovEDy*O"
    b"j+zKByCe%N0;(p0fOY5<u579s#<<uE1d$d(-F$GTy<j*0ya(ENZ~}Em5RS$^1|{aLiIgFPrS<-fdXIakCyR|YpvFI&2>_x{UkHyA&Gdc6VOsv0"
    b"@S%U*sqJjpp6vaOe0}@T-MBQ&%A;6*^*!(|JG+7=Qj?deLR6K!i(_-KvhblOL+A^1;s)e>+umwoi93~gs5HGw?5*#7xf0WmTWG=lyu$@1Kge(e"
    b"81=Fer9Y8Y)`?Mkht^a9;AI$7{+sk8j-dy7Tu)0G&ZYa<SkW@?)qz(<GSM3`NikJsCV*+mZZmR7p6rxrZmWu1>aPqw_p+X>=kzXQ<Q<xy>h`MT"
    b"v&dOP6;+`qjPySxFoJdVZCZXcaPSnc&vN<yNQsZqEw4ek^lXlVnpcsEEOg*g2b9BOv7$E!vc6F;APAe1V|ezX@z&ZNZ@mOn9@Njpepd5ZR}yjm"
    b"%nS{ZX7O?iG1Q`nS9p%#fbUyVP3`t~X;qRUOjw=)+z=v-C~+w>mxy|Jv`aAx4?efPqxc&oV;*Li!Ir#x{82ks%*ZYLsQ>O59N}A(Ss`>bpZh!g"
    b"%J&iQta@1PdYygXMwabwHt+gYVd>-K%k=YvS#<FTI(mu>(rc|-v_kuH!;K{DbM3F8g3Ao%1Wgn!s&|QHbNFRWo&NU`Q3F365?84QYj{$$aX`1?"
    b"C@Ih@RolJ^!S<=t%qd?66=A%0Po4uq^xJ3x!+cKq=a{h~57^tb5*@dCfyMtOo&Ys~2-||ZHw+z@f9^a7aBB56>FHxBt3$B<x-f~GrablYsP})a"
    b"51Ore%;sk%+Cs+!cC1fpwfIBpUHF7A|EI=a8K`ig$+NjE{qe;+SFTxg$y+0YVEybXFGGTGnc4VkNoH}j4y-#xc2#mLp}cfB-A8zhBdH#M?$TVF"
    b"kcsE-oTyjfZDD%7#@v1G!b}Xiy+ivDs;$!|{|}{k@QRv`p3%ee!)=y;tLI;l)NZ;HBDLM)oQ|VKqT?B%?lqFzXCw6e1N=y^E5sV50Nf+ahOyNl"
    b"dam4a-x2usVw=jj46MT}s(utg*E)F282YNO%54kNYpsO!_+4*Ncih9CxHr=b`%W;dexxk79{QH?Ak0n_ZCt~=@EqUe4|(WHZN=~u+ID4kw2^-+"
    b"{TUbyAVcyly=!&2_SGFEjh!9W1&#g_-(YfW)S;;KE#G5LCqBd|R3g~?>1U!68nSQ6<@~Nlr~DvVS+euhilad1w^H-S?zjwVa*M2V@44xX7iAcp"
    b"`G$Fo3qWM?_?~XHxk*$&^>>ovteLl2$p78FHvDW-QM)_<=HQaSq>Vl16n1XD7KM#vvUF85zqqYWIGO5XZ4fjrg%KmD(D_m<x8g}4tGLhyzV?t="
    b"e-9{Q*Y}goaiO_a6{ENlFH<6Jaga>(ZKSRze+AdtQC@90Lrv>1h~B<V67Khr2rL4j7dTDd<pprJjq)t9f|E5gh<}Ewmp1D5P=VuysQl54tpRhn"
    b"l+N5(<&b!sGjw2qn0J)!Cx<*q*m~@L+Z?sxTaJl;-99zA9OwU4?MWpvNNX4xi-0z;ES&o_pl$%En#xBc2AMAHs<YC5#}ZH*`Rji7PfR?`(gpfG"
    b"_tsJ(JBj5%=ilppFh}@i"
)

MID = (
    b"c-lPO3zFozjswuG<OVvzmMzQP|Hd8;RQJt9%yi$b%JfH~NDu)3&GR1jH=k$T&+p$k#<h;)d%pSmci-3ht@Yi%fA4kQ_ZZ_H{&t?{${)^gUB7?V"
    b"^<Hxv*Lu$T_dWOXy!SijJ&*k0Gr#qo$1%p|*XBCby3X}`@AFz`{&=0=n}4~#`?!zmJ@Rwoz3=avW3H8t$j=|wx1M=?@3?;FI<Nbh`QK;y@-Nqw"
    b"&p%c^WuEiC^8L@sb^Flgd$0F7&-?zJ*EPR0pEUCg&oS;}<a+ZVx8Hlu>lt|juK7ETYs~X|e&>1QTaR<Cd~&{P-s76b`{aAi<NWeGo;<zJgF1$9"
    b"8($t#KJPf+_j~fp<}d%Ahm(KJFXz|tG!Fl=`tkSmz2Eib#&d<&od@;J>mBF$d&kHZ<Tiib{f)eX^}XkF{>I94dXFbp{JNq(!#n?*&(2*x`H=5i"
    b"^PTSFx}JRec-HUsUGJTL`hNFyzR$`#^T2<3YiDk}uVLoN<_homc&~W@cRv4kbM5Ez8{T<d$@7l)agSqNBUk9{9eF>;xW@5)9!D-9%Vw_oI&%M4"
    b"p68o2k^4XM)<%9aFXQ;eZ{_FbomV$=xnt%z-6Qw*tYxh{>%O0vEA7o)-}U*Q<2v$dx%GG5c^2>Y-edi)ksHc)dw=uEe}3-q<=Ou7oV>$)YnRzr"
    b"xu@^W<&3+}KkM(9Ze&=kR??THaO9Dl`G|4MYmN7JetFYb6>mQH$Zh1OzTEpfR^F+rUiqFpBugRhFSj(VyrSdy&GWeP4D;`IzW>fe<|E#fEB|Hn"
    b"WRcvtyz%++H}{b3kqtQB>2tG-a-ByO-<2mYESw|%;g{!>ugU`ONb@PfCq7w2ekeO2&-gyw`}K{i(>wRPjxLuwOXqvvH(TU)=7r{yN8ZVq_cSg)"
    b"nP>mpecn%&;(Ly1E8P1XA2Ta_9><fby|QNfWNtRkATKm8`N>t?Hut}K<^|-Vt%LK*XW!quvV5~KuB@Fe-;`IoW*>SUk@t1y=kg&I%`?Y)b(2kR"
    b"Zf3K5zbp53=VJ07&aRe(rtJO8I(~lh`)q|=)hBYD2~E$Nr;>m6+RtH=WrG~T*OefVWwr96p5OiDrgLF=R@d*ES#Wu``SbndM&7)S`@Jo%Y~^g6"
    b"EdH#{JjNq`$g9e2{Sx`E1h^+lG`F6ZXqn_*+}xQrmVZdp7}iSmU!HSbUlzpg$&1QYC0;JuE&KfJ3p%~XeAvAb0COn`8Ts6G<{##hi^vE0(L9a3"
    b"nXLW!<vo6R)VX4hI$JhZ-0++Ik++{<A|T|RavOOL0$D=q<+(q3p7(RDy#W*K@|Hc{+mg-dT!}u;h5e2W?>UdmhR$x8x#JucE4yOld1a0K{8kQ;"
    b"GaKHU&hO-;5M2&Sy1)21B;GU6Gg~iF^qUDni6eQsdARFxk$K;_sw|f!CTB0_CckrJ?d5aw$nrs6fv}v1kpGbXn{&u<k++#uFm2vMdSP^(SuJ_h"
    b"qjB??+4w@(X=Ueb^X_*z$Q?}o@p%$ce_3Ez&c~Up|Nh=9;plSs9Qn>Wd*4RR%F9jvT+KIg<b7uY!fX9!ajry<F9G*R^vUmjd8PT<EPOB1y36He"
    b"hi0wkqORGMdJ9I*#@zLp&&{*Vb!5A)eBmveWDWX~++|+t;h6kg=lCprH=HvtFIC{kvdI(6M#z0UIg0*GuOjOyThZ=%6IpUzzVCTjVOb+~OrpZ)"
    b"-6TwA?PjGsv&UWDVXo1x$Ub}%Prhg6G|H|`_|5@xe@C}WzBi%a^68dbUQB*5Cv4VkKj+9-PMhNQBxYTAU-FT2=<X>zb9s3g<H_#+a$!B^a(kA*"
    b"lgFIv6GwCJ2}VPvkzJZ?eq9L_S-$z)l?9RLo%fLgC+AgO@67f~aJJd5Yvdtk%?VpMDI9PK4|xKgh_a5ysgS$O+V^u=pZQDPLxNDw+Wb-;U*353"
    b"cfxN@pF6ub5B72Ed2DYM#pr>SNSUw83(ilkZs`QTMB;oxUQA;Bo#m07CadeTpT68f9(^8NPUajN;$60S4hvt`lXl7po<o{r1?L()*Q~GX_^hlv"
    b"frRiZ@|;&5b{<;(G-N@!`@G#mg}jVx=!D-KpoyNAWOiMWgDjjpF6$ugA`c`B@%=d&vveOvaUM`sMUIKQ?F7Lr;WvL>Zz8D^GH>hgVMAz0Y|NH9"
    b"r9ZC#mq?Z`&9cw?Z3z9BaGkY~mv%cWe_7}G`jKFiz5n@4Vc>6j=lT+`59g4#lTXV@)3YPF)R%)LFE{6|q%Ntbr!2TU3As++93IKO@=y}W^8Sw8"
    b"SaO#fGP$MhuB>10Bs-$<I!AlLs-3p76Yocok-$1VucQG<LRWHutliwoaE{vNM?#FV?Q{%Wd1hI?Sqyn)`M2DS4ED@R$g0d+&BktqmPnav%-u*b"
    b"rp1yV)|ZvHo{f{Yl+fx_d1W6t=}*6yYs${JMw6nS6ZGqA$o-t2d!kZSlN95<+|*tUuQOYUn5)hKoRc!~_jM9vTjT<dq(AQ~V|)8BpMH2!gzSQ>"
    b"KTG$QIF`TXZDx5&3iHNu8J9;hR0&DFFA34_%dX4mC0ymUb0ImtvLO<J<!;h}Jheo4yZ3n-7jjTJ+LPer)<pD?Ohfvg?@pwe*G`JES@NH<uahL%"
    b">e&q{jGQb9k_jgs{wtjj;FI&dvIa+UqD$^5adueZd2wFKBbsGl*q=wP$M#P!f4Uro;zhcZm6tb_U~Tn?;mJ`>nb8~)-u(A0z1&b^T&`~lk;%!j"
    b"FLHk5djz^1d0oa|)>v-InR0r3NfZ(>a%YKcdGL7yGWjgy9DTWE$H&UUTTkEOsSX-mR*v(WzBv=7RsTwYQnsB^192)>mPME_nLYYbEje2bxqbp;"
    b"cCP!j;Ic{I@9_E)zJ7vns-yf{7ODd(hgSCI)%-b8E<4s<&W0V1fLuf#V@j$X$hV5C=}R7XK0+pU_3bCxWH&iM@-gDPwEK15I(Zz@S6^~={3p8Q"
    b"q+UG)`}k6aB>m13$&=69%?~)Co5f0=a|k~2oJ3s(gip<FSS?QMH(%~W<Z=>L^XQi+EE$#CPai3;oqt(S&VXkp&Ca$2*GnXNo)(+J?kPLX2j-y6"
    b"8<2E1dp{C`k7jIH5h)IGQ8^wH(DIqNx+DZn`8Q`$Vn|A$gv+e@AwuS$NwS&*Iw|~@{hANShD(t6IXm*)5~GyDpYlaux!<ntBy!m%NwTwMlDLbb"
    b">uQxO>I@nCAt%e<vZg=J$~hxQWn*UHC1}`>Q<0ebG3mp<&u3&^=1FA@r6R}{$|JV&vaxde4j*S--eev{(hnJuOfPRS6+?1FTPM#gHzep^YQ*F?"
    b"jeEaD>zvt1Nt#t;zvnEKMcs;qrM!@pU(HssuyPUEu_+akP9%xW8px(_Lzc_1V6zK<3gA}xIS;akl94<rf!kilo|DJr=*!~1d(pYLoZ7cKO7-Bt"
    b"5?EAti2x~letC$A8_9!m@IA>Ba_tiM9Q)$E8a=W3J6q}|4-mmqoqsKhQ)PTj@jn?xE-`C6*O}8hn>g2hI0AoD&5)4L6GuqQG4;yD@)KE~a-T#7"
    b"N6xfHlA7io4xvDfD^t#kx@_`3g4fE+-yBs5p5yIdmZ0)_<$WPONS%MRo|YHp)JqJ=gHY&St=}GDGl{Ru&tY+X&93qt3A#ewQM4rI*MRDbp6^)>"
    b"K$zzHww+{9>U4S>xq|#s@{rNOFVQMjdde)9bld{YJNrrdvx--r%|CTyHgkez_Ci9}DM!vRef8(^1{0?9VslT*!>poQYNB8MkVWzOisalXx@4lc"
    b"*My!OfmHQxp1jT3L>y+2TUFcHDh{vPt4@7&wP;k$+ENJ*DGsvKRyS)R!f~|Dd~>^}`ZQ5ig>BtsIb>7bKgFjfoMm&jxXC6?@~<#Vfsi-wrgY6;"
    b"dxr`kM}Y^Nn4`o|lvsdJth}D}gF>hx&O%?gqLIX2IwR!f?MlY-KC+p*wci$DPP$9}c;_+ZGxF9Fd*s=kW<Dc3JrTsoa#=iySqV5P4zqAZkIJ*l"
    b"I0Z}oRVH*OHu8BznFhQniKh@dn=kvkJc(?mgsU@Ol0zs@BZ2jR&-8~+pyTYT9`dmK-ReyOGQ`KcpPaj2Lsc$V_Bk8{`G_guP3@r0o*S?{T9+iK"
    b"r}A*3Jq7Dz9$rK~I6>o)WeUrZ$9wM-=|-MTK1ka2!XG^Jyt~yy={jCG)@r`w;*xA+S){}|U?|0Ca+TuM1?foU4hB*$HdFD2b6y_Fq8uhU^%79>"
    b"P`@HiDbq$aQVWILN;XdZQt0CLq*G=miiskr60QcCWG<iW)uk&o&2HE1fuv^H5b#%65HRloJNm5zfT=kBCFRXdefn~g!#Q5>R%<|nCdSG6ld@)e"
    b"c8`DXxSpHY>mb?Ujme-ApygWGP;yYknv^F;sS~tyM(#g}$lbV>-yG-8>%L;AIgSe`dj)x(V<&YFEFjBVai6e|g_-!B&5*0Szzc%wYR<QEi9g4L"
    b"e8Jf$Ao{x+4l<ShH$d2V9k5e}^N`W59cb@Q@}1z66$lNRNl+}%3&46v2c&pOM)P<QmA#iPhx}sBhQx3uO7=2j+4Gj>%S5t>5{oPYRa*91k*BPT"
    b"SA~)L%3)^jd6!=4SKLZPoL!nL%vtMiqG@hE2}UAnzVzvFo{Z#_$}C$#_2VT7_&H7=0IEzVNwA74S(6g^_Rfm!+6++JtmvG-%IpO8v#&%@kecSG"
    b"x?P^qx7#wg`3u!<c+YyxTL9MY93fkFDeH&jmqg6%+@o1%a=Tok@5{}}hc53tOX^h0BoD~rkTB(T+-Sn8S|6N$I0=8syQJVt-LXXBTa}S)Da&60"
    b"C&f>k2EK>~#VZm=Tia(n9dPmN=^Q&g=yOF`eRA`;L65VcJx7}NwA!fXDW_aHTY@JJz`PzyU0s=kAR+j%&LkK)@vffyO)BIOE8mulvEa@BE~nGg"
    b"kUxQ5DFTG<f3~Cx%+kqDTJoeMBYE)!eeyA|GhsPr<qZ}{1kQWP3pl!`&K^9UDAu=g$=Ba@AI{co@G`K8GCoH>d>v$Zc}C4pv#j$kI~&MdCip;o"
    b"Q#;+TB&nY>*EVq%>Vcu69BS-@tEX{HCnIm|5t0(84*3p5HR(|{QBu&qMns;h^M9xTJ_z?Ow|YY_Pt`wgDq;I-UYR|Z{60b7!#)ctzi*Kw_a(kt"
    b"1ai{Z=-gnKn(aN>Q#xTmSu1%Ss?NmpDQ8LoGV=Uvw5H&<=qs<u&HIF0eExCcQm6Kn65cgS^6$L)EXa|hB57eV)I>-H`qaFVuX;pz;IlFMd3O&<"
    b"72fW}b@bfN%5nncaa#yExw8Ro;6}2{1<HPaTZv<NbVBQ0oHbXHhkX?EJ*_>*Y*L}TBNw86%3`_O9ZEuyQ#em;N$OHV9-hF{A~LyR-kn7GbHf1e"
    b"RAb3o^$fDJvwLp+G^vG}TkYZc^Mt&){I?u2IsJ6VF8#MW!K2t<o<^R!!&bk;JCa7|MdZ8kOr}?5i)&OkTtK+6!lmr}C)8i9V-iX8_VZk2=JGAk"
    b"QO%XK>hEaIdcLxHW+L6~NS4__9hx@&^FUITw=#x_<ri&(yzV5%d9dEo<>4kO-YWiE@1>Ez<5X0u))JP$_gM&E9#Ud<(cuAsNPuk0qYKv3E<vI-"
    b"nZ#`fxtBaqc6-U<yy&xGJqhz_hH^uOoELBJE@>b%@oZg~#PU!=xi4qH1kGnNW}OZxCiH1HFlK|DmFtF2Te1hnrE0OVm6EOyj*$QbvB@6HxjlMx"
    b"JF=GA(v>E@WHDL=tu6p4@|LFwl@?f%2Ki4fKYxbOxvb<d34fpNlKm&nYe<eP!^9`xg#`@=(cD>T`BTZ8^?J4A3cDQuVRc$w*#o7!3V}Y3N6YX{"
    b"0@fn%XmI@GSGgczS>JTDlM2az$b*9mkLC^i9!2O<{+(WSp6t|m>rbbYRT5bJ@L)gb&`25l*`}7S#-u*gQMla#O*GW)%Z9S%v`eqHfW)u@MLBM*"
    b"!|Xu`<zv<7+?=}>NL-U&NKnS^KI>;+emLo=GYeLg2RC<knXt-Sr&G1%*|5Wh7y0NgpG_9?jNjHj;7?r!8@|yp%Pi$hv+``9MBYn<mKrCObneqn"
    b"xm9OCp{YC@AzV<hS(nF?^mYo9z@cJuS!kg33*M`zn_5VHEY`fcTFa74G|A=W{aZ}_ceJH_3mPhTmzN_a?@ZO3Gz7qv@3~x4zAj5FAprxSZM?kC"
    b"PuZBrlYare%d1mS0kaZy4?CogsLXUua92_d33Bf0EK2lA0-uIa+p1;F4OL4l$;Qjkt3r^rJ+0wST{x*lHdCI3x;Tf6Zjy$ozMxDsdn9q;((bsM"
    b"WS!Y4d644IvaVdZCuCiH64$qlH`&GRP{~&EWip%QZC`F2jI`jvJyAAVn;TwhpVpd}Jr#2W%Qi~5-h2u%Rf-`gNJu<H&7$9WvC7G|q+ifh;^F+="
    b"?G-G2z+bB$d5tY0FPeIEL+c94Eb9Ktd6I}I@qG(&d8k7&_`932s+xa|{zvNpm6g*sTQu7|Phm+jvVVUvgiFKc6e3*CC1T_R`lM;cPOvO7Xl)Lt"
    b"97hReO@^B^=k=~;823>;MCVSqI1oax658HRQF(h3WukQT7XO0I-uZ-F?NeYg^`pWr-<WztJ4=uRz^&A0&DSoFV-mTImk1bO1X!&OZjRy?p&_q3"
    b"hlD2ix$*Bq6Q>E0^faX|*y0qCvZ-=$&9hScUyiXR=eeQjjb6L@$hkbg%0~{z=ec*R1O?u0@{2v{&SW9-?^0sUMjZT=<VA_3Ip5^G`9T0UI?l7+"
    b"y+pH~3!PrN2Cs&2&X%0B(z517PvQ0#G@cKh>fXO#lj|*cAXoas{Q*dQvIp5|UWiOQ`Em&^z=D<}r#u=6rLNb(Uy|2?i3*@RxE6`9t*hyGveq0-"
    b"`6}g1Ay*spS_PYOQ;!Bp`4OkElq7O!D3_9un@qa!z-bT^iVismv|(@Dj~p2}sfq=3XI+l43214ao1LCu1$pbzhkNR2C#WZ`X8$#q<-O!I`7{lt"
    b"iW@5U;1O+RfnB)#o7>7CG@+GPTDczgS1b;0uF3KHgTcM?qXFlU9VTKQm>iaLcBNPUwMXk51ijo{q6I_p6F3H&=8&(30%sL~^4`X=>?`@LCW1DP"
    b"l4ydt+IDx;X=a@&nbnM4!XOlTH3$#h<$y;g0AGM(6_jNU@X5+7rsWvO8LNeSpPQj!`zAmo@9hH92oV6k*5KK-=PIbDFYC&)7V;F!E_*e>g`w-%"
    b"%frE+HIxGuf2m9$6;_czuUa0qN|Q+Rz;kL^ckNz4k`wVae^8r)_fB=wqerDBl%v%NjsvGZoCETw>V@d(C?@hi1lkn(<s3=i$;*=#AaiIw>Q{O$"
    b"Sru+h!YR?-oC`JTtKDx!Scu-%oO9P$h$x?~OR5l2P;kC}fXSoKXciBC*UDNLyPpArN~)8hYa?=b9UHt`XG@c>6_plB3OS|pu2f66c?wBjwdG0^"
    b"-M$Uu=iY8iv7aopX|EDQM*&<R!8>ymO6bGFY1_FGG)q9HceX_-aIWIyPFxU0Sv3W;BuO#~7@kr$nQ>0e<EP02s`<)YLhJ*j?)o!t^07zS?nINw"
    b"EevRE4pQxYPYrAW*a6W0bgCirhodydkY`xLs2#_g%r@g)${@TR1z>HQ9DyrOHkpB6TAsVqCI2JuQzvV3+`6`I?vV{++BJjxBzfK1t>1+BN8^2p"
    b"`iUM1U&u5+r|puDPvC7H?yD`lk+<B344@c(K2?^TuM;a0BX7I}ty^~`36LkN5K`YML_Doa&+9$^y4c>xTLK0Y(4M~~W58l*PR`06a9IzU-Gz&^"
    b"g)umCf@krjYDEj%<p7FOzEk6_cjrVdYMsT92mjihOHfoV<?7l))GK{fNuVupfLsYmhsN@URw5E#&94spv@8s*i7b;Ya|qr0A_$-=9IGAFBw%V5"
    b"m2iS=cF89dPXyO^2j2_otGoc~Fk$pW(`&(5Hbv3Ua@(d>S~B{njnH>@7OGQTWp9;8@W}mhv-(as<8xyDX4|QXPFMV*@aUEmUjWqr;*n8-Wvg8?"
    b"h<^4$uH^jXELWVgeVs-9HA~7JCg~ByCO%+(yCl@RN3shpGt3n`MRu!E4_+(QN9MMNW)1iV4G0@{wvBLkQYccE^S`gG%WRwT-h7_q-uhG^<Sd^T"
    b"xig_0YMC4=PfSEsf+vpUh7V!-5|*cC(7EGu-tcM<7y%@)+k1MO@M{0J-}w1WY~eCFrHj3vdt>u$3V|aa7>{m`1K9DF-I<dlY1~A((T2!Ixgp*;"
    b"_Rm6XR`vuVDw90;8^KGhpNbpXQk@E&u|KqNkZ#c9ewr=FbABl2>d<}nfPNE<25c<F6-qC7<th_cX2WP!m`#@D(>y^exPD-lHz&6O8b#*T6_7@Y"
    b"0k>wMgiZW^kWjQ4UA}}CUi;oH@{t0QzpQdY7J?$W+go%=?-kwzUv{Xs8-78Veh`)cWO+AH@0OJf5&WMsy)gb?c7aKXKyiF+aA>;&*m8(U%K%ad"
    b"%fl9wk!pPF?cS=fsWcx*!aY{9xbIS`@_MpYvaam%wg`G~0RvvWiKI>7g&fG>&F3neZZ@Nr{E3nHkCNnMfo*u8V&{Pr{gjICeo|`Frx~+X0}r|N"
    b"xBV81qStgZRZ!uoh;fBZB(|%(+>$t&4kxop37AjHYEl)7#;#MSRsts8dt%SANgsfdf{x#-rH!)-gg)F?z88X-BLYSGaz?78U&Uv(XU>g*;Fb{C"
    b"3>u;Mw(k-808~kQzoyh$aY&Ox9h2Pe!q1r)FXHgfL;tj`^b?&!J%zPWU`zV3BGrQohzwd#UcU%8!r!tfTe|0)vp)4OlFgJAKf1itDS)89fi_h%"
    b"(e1hi5>V!5*}?B7GywZ^^x|s01xTiq22y@^M_}n&W?5ab!h&K-sO;YFDi0ZEi%<L;;GZ6g&egmvR57q%-kkW<L_7;kQ*NLijZ%OmZ<mttkZG$W"
    b"R-vGImKR*m3|}e-Uh=h^6{Qa5ecM?VYIj-u2{a!9=qPNXgH|f89g%hPY*IM5>p`phb$dcA%TJd>>ci>B<L26^Z>}=?`YGo8BtuNalvRP2QW|HL"
    b"IljNGc9!Chiyb9oZ)OiVVw<};tFqZ~F#b7gOSWw1D2E}EL&7wk&ZCc_Y+N5u`RJLWnF&PrL?(0@p`&!*E3r++WcOjmVNF=SSYT~xw~_21zMRTp"
    b"H3H#{!jM$}QGXQ14+6|k5FN6#OS?uIc_LT-<ZyW-IcCq@96V$(TAJA%DQ5t(*KVFJyq8nZ5pI)O=!Nwn1h_-#h@tXHs<AuY-RM@PABZYrmkUl-"
    b"r+I6OA|T@ABMV02ddl9;3q3Ta7Cst;BU$iaC3)KpxSkF9w+|MgQ;gpUGaWt7b!6~)(Wf^AsYjJC^t7UEK>eImiGL-q-g$7C4rQ>qffwaQFI>yV"
    b"_R4eiF!iPJ0S^2~ZJV!+$BEK^Hsr0T^DbM`h&{_x(*@2|Yn-fNT)D$fr{w|Jz)=q;`FC$pZZ7Pi0+@*FlC@KPuLNw4@1O_n-A$&FTfUXoAhorJ"
    b"=NOO;&7)lx)KBQoW^?7uph7`F5*9I8AFPJ!D`7Xw18#RJKld?*0+*bt7&Q$7&gZRL0Abv4_bOE1q%)Bfh_Q)wQn`f0_jgHvbmd>?l|tA%f=1wT"
    b"Ch`4j>#QiWx3j5w3fr?y=nwZdfp0oIDs_PyPOBv$A1H4B6j91sIkOMZj^SQX=BK5?y?59k(E&F;{dq`(o|=M$Bty=lYLSqG2hTF<07gCIy`Zb{"
    b"dTgCfldSV@4Kr8MrmGO9)G@i#sx-&_lygyp2QYO}NK7f%eg>n`AY|PiX47i};k775o!3nVa%a<)o0~8OCi;pxTt}%Z`soz`B@^gzsMn@H*9NGT"
    b"-5Aw4EeQuG4Ax-tIgMMDl3htU9iN!TOZN+a_n<rgnzM|r#!uWh)KGGXRYEM_5d5se{X^u$w8j?FlKsw-0yI`JXTNs3@u2mrSAjMiLaQ;4J<HK%"
    b"*Sal196OgHLw)|Xw{o>t^hq%jZ-0=#0(g$}OT**=y%y;hAd}R(CH$g?!fVtKIi|B}Rgt((6A_ol413L`l%L+b6*WA2?W{TmjTrIlZCaR>(r7>a"
    b"7~L0whG0^_AI$;0UIO3;Y5A(ByD9>D%No;0&ud$9&p%4zw|mcc3e&}EBx`_7>*%7na?P?uJm$Goc*0(u%R}Sgi8}Crawn$tw3jrNni?*pcmWP="
    b"oAwOaUY;K)!6g-r87c_tQQDsvIzjN|gqFow>c)+zM{juOQw)uf<ZyW!NsE__t1m{IaR0@V-ND3VE=Lt-EDJ-8U~AFD4IJN9u8o)YI;!L$xMY(I"
    b"=xdU#1XZnRqk!dsACOW#rvn~|1dAD^_xK><|Fo~{0ZK&&4Blie5tfR3?g=|sFc)dH5OpClIagB5ksk<-3XQ1)nIFSDNAJst(j1Sd0j|?*KAEsp"
    b"ICqI_U8^36TqKdijVV#(gvo2N5T0rWi-_M^(g;aSL=zhc?+6U>`w(GJtgdf!WuyYLi7gI^r+PWzl~H)-Z6Ff#G@D2uYyekkFV9!rNq8n{*Ll)F"
    b"7lkgc4J{6|0cTuQJpKsIXE~p~ldLo!AkF(>+8#SiM~lnySZe+AYk`92KCmgjom%^dWLP$Jp7NFwZIb<o6J6+4m+B}Gc@{)RU;-QO?Vgtb`GZBg"
    b"3cP!^S>YVj8t)6K`ZU>XyYpIUIFTnE(Cb0l-#OJ11a>gYJ9{<9R(p3U6>PI_vprrN22fFU$|2#)KOo!5hw|DS55FuUF$nMvoOqC#vnredNgna3"
    b"?#eQ{5fT{7O#e+iCUD9?Z%`gmW|Au=j=;Sx{TDPW=hH`3+G8chOK#2?tO4{?H`neWh83O>&RsqY+qoN9x#K{`=pBvOm3`g~bkaL@j5N4a!_%sy"
    b";hcs?w=GHFxn)Bdkk<6q(w#Wz!vfIw1tjLn0l&?=l0;1m^=1ndn&J#1Y=1&0xLiO6@|^`<VF<~Oz!iCmQgW)^?kW_Kyu-w93*>2qsFG`fl#}32"
    b"Od@qqGrb>CSsv$$n3*z)9JRoRyz&^wZYfxz$oL9vVYj7jzH;4#Hs_L<Ro3C~$a;7+RTCYHTbDwHbV{vo?Dwj!*)S2%0n=R1{UdnRa>wihCof`1"
    b"tu`llX-(g=IiXSoEvwCx+p?Nld;2J^{V%Dv))L(&k%DDrBS26-sNSgjF|T!%cQG8Fujb1yf64=@j+gudW>0GUOMFWr`dRw)ip}})mYiGT{u7!C"
    b";8_w$stJhOTT4c#)9s;sHsn<%ms8W3a8@SVZs#C}RVDz;bAF(1Duwi{w49zFCjTS1KKE`{-Zp~2Rit`Av=a#q7I9vxgoe}w%(fIAgxcNT$UHA`"
    b"$k`Byh&$nIvvhvk9LfJrnMop2h7sh=w^v33Q+3N<Gdm}w2B88ePhI*b4?i{nDRa(pnh49VHcD)<3?fLaWGTE~RgqA#Y;4hp3U5}ESEWWZN3%qc"
    b"q@opN-Ifjf2vc5iJqw~^SCsWyje+LqDj+zE%I75>Rjm#8u2}w>qI~5DN#|S>kR1o^8qF{_ha1T&k0n={4RV4eH8Z#9m#Rd}ltX-1r2=omLw@+H"
    b"@c6zr!)QSNU)lXZE3j<@zM(Yf(j6!dXVK<LZWAkDV7lMO&QI<l5)SF*e8kl!9X?%2BKM(+6UQe8ltW}y04|x<<WrQ)U-`RML_56#3%%!AJw;X)"
    b"jd1k_*(nX!t}(m5jtI$Epi~GnkBIR$0sTq7@X=afm2V&ql(z}1i4yPDjOCnYLw!G0L^+tVN~R>A;sUaQN2TMnfbA%Qn*5b{oDZ(k0b-=abG;2<"
    b"TLcK!0IBfQ<p-}1)&||0I&WZgPf8x5WW5~P$hv;=ujK&n(-}Y&&BIph-Q62t_jlv51C=o$ZXrRS4@hGjYq!dNl}4?c#13y$0wX$M8&~_mH_|yG"
    b"PhQLjs=k|Y7RhTaf3yMP@olu&%hyLAO7=|yL6gqH*iG1`ly)?bI~xo7o)Rs2DwzM!32Z|*j}qarZ0W2WLNl@!iiHBsJ(v%C_|i|ZWBEVqrf8pp"
    b"gtf3ZCI3NqgzETD8mcz(Y5(40s-qn#sLZ&VV75}qI><dyb;>PB?k6A@_DM@Ay}EQJk+AImN2<_TzE$zyoXy%7zVDTECoip-a8-#@S{i%>(1or*"
    b"y=9>_$tZJ%Xs!%1kJ9FGoIGT+gpSArbal=(`}wAZU(}1U`8b(_1b0=*@}Vbw$EH4B@Al+4@14pw^O=PlCmQ*rPY1lvfH5jrRYRuCn*Wu;A8Qb<"
    b"Bd8=V#9U2#l(OJ^`9<WW9$h6WOl6W~N~v{FJde5?(DV)rq1ltQeaf$TUkur^WVfr?GFa-5-<qRxk&@B>osL4)Z$j5BHInN4v4wy-07Ize`a2qM"
    b"MekC`Ymu?R!GADZcZzg!Q*(8h<;3|BJWW&vhs!Dl$gB9iRwT>$hwl56`am#p*I2WZ6c?oH`Mo-KdOpxN7!Tsk(k47d*?w2Kj(JV(7yhI3%%12="
    b"AsB3@zYI;VH%(>Pps(f=DLMS`r^QCQ=|zdysmpM##w^2MnzDO7cN39k_kU!(f~mDz7JjQa*98*>Mo9`E%t;hn9yED5z>z+O(&gGLEB&jPCoJ;Q"
    b"8|$_Ow@z?I30r`pfgDP?=#Xq%FpHAx5lZy)!0_3rGG)fJ8a^8*LSGFtx<}-%2nt|77o(UuJeTr7Yjt6-Up>BL{2RK1w<)l*EdajHQ6*WD8&Vz{"
    b"FBkqRrmTB%HSm`JaclDk*I;7O_#9xX<-k&qRqt+dT~sG65hdHAxtyaB?b@pUw%Hn|oO=K8Zp6jD(6T$I^lWlc4`~W^449#)={CwiQKjwES(PHG"
    b"y1`Df5@p?>qslwEEiKju8*2)S{Ig3xbn_AkX>0_>Ea$aqV~_=z^Y_J($tM(rRMd<LG*W3<@%kg`Z-{q-i*rww<+S|O>E)<OM!{*@S1;B)g#`mO"
    b"j5HG&?-5aOsJEm=U5%i6mcJxh*mxPLz~lKQCVf|v_`BH-c>)uhQT?*pKE5WEnge<3IZ*uNs;pj)Z_^%aey_GsbuK{dSyI(Zwg4vUsrk%Ra_(6a"
    b"lV*^{tf=$c_|q&xb(ANLXR7SODbB~05R^w>t%;OC5p``EIJEDq<w@D7)aKHov-yFXBwPRaN?@<VNrRf+fo@RoTlnp$VA!UWG@}(gxs-fIX%_-y"
    b"8QdR2ewn4mv5U<^{ZJJR1~!8JCBh-m-ZW#h0Be^j55pdWHrfnI1BjWHdU=iuoO*243sK$MYP3X+<*DKpCJ^F~9L?XwVfjI;(#b?9FEzg>Um>g@"
    b"l`5kaPxP&@IcLy(>&}!@r)C+rGWq6r-wGY|nwwSTP%p_y*^<Dqu(J_Dq~zaKSAs{;1|HL`uD)xEn+e+MPYARy#vYvs@B&zUl-geojbc9Efmn|g"
    b"j`^V=sMK}nc^$u`=o%7v!Iixbg~9B$v(WuEgrnGQ4H9_h<?Zw9caZOpun45$J7XG)B6;?SRVToV-}GXzuhzB6vNi`v%_^nkY51KzDBH}{2G!Xg"
    b"Kbt6z#7mvk@1jDXX;_Dz(AM|rFLO`Is-{fnTBtsHZg}}3tw%^eK*_>deJ)>dKT64M(sOQDnKnv?O<HyrwfZV<{8yfK8wPj916f2&1d_!++&J=8"
    b"oV-R^PNU4M9*YQ5ZA@Nm3zGkdf$+(P^OX)YP`dEa&4~kl_V@w8B{H=id7#yT?kB);S4b#8arkxu<4D66EWy#wJ8p~c+#+wHEE=*N;#DYKU4J~~"
    b")=5?t3K>qpPrCaGZY2=Z<Ke1Cw+>hggrpUk1a0twI<DPgm&j!OwQ<)h_A0yj+a?}mui`IUK!^mRZG`f|vjCm4?e$jaP*&CgUR39Lx=hXM+Io1Y"
    b"s0gL@D=dK(rMePw<kejzZ%KvV{t8zOvzOV>U24?$6P5TSt}O>4Lz&sHhb&9hn1kDVYP<58Xq=B{yG5)r_s6axM@5H8>2>O1O`29&N+4cf{6cDm"
    b"6>F>av$CtfG(#@##Gg-d+;Q!zzm;-wrrU0YPJnFn{HmE^!h^Skc3twI=ByWOF+BBPYc;D&B&t3*=A4^Q1<EM}+h5YjQq^?KvIG;WE0y{=))q4I"
    b"x4U$z#ofJ@xJmVTBtQaC^tU2<IQ(_gf4(+P{i$2urzeAF+30*#aoEme{TXJ3oR8i<+XQA)ACDqf->Mi4$-Gv8v$in*>fd*&(7QR=wPAaGf38=p"
    b"M!s4Cob7AZTT60()j98Vcj7G%GNb}7TJ>k?lGCf?AH;GGOA)HZxTEqaOv+n|+v@wRa`vx-maUU)lNyNG&0uW-{$hFbul8G_!ojgeXIYzXtu3{J"
    b"tvLgqO|#B3+bs{o1uY^>meCyyQ@?A8fsGGlskZ|2CV<8QfDG!89O#;kh=#4jkVY{O<vTLoRY^TIK{*Z;&D965UTLSi1@F;Sz^W-PreGwgOua=d"
    b"zR8f<R~$t!tcaFpof?I~XVzPbtwC1Bcfj_Pgg89VSg&go<iCD=BDlKrP$k~BW4{^}0>Nh;{!#(lm^O;YANJfK9oR}Lsaq{PE*UB^(p8GUXuB<y"
    b"(kzBbw5nr5(9Ydxjv758tQ8u@VFeC4WO7pQpg@9^jJc+-%?u%g{B%^NdVYP6zpm+zxx%r9)VaqTM1GgS+Ox&)qfOAaj7<Fu)={~e+F@-!!<NvF"
    b"ugTf&NBA?K;76Om+3pmSN3lr!JiZ%8*%2;J_9SPOk#CQVH8$STguI@3ATB>iMMX>Q;(o9aCr>q07!lY-RYl!eymh`SD-Wj-wEtVBDvduIGR}la"
    b"n7)d)9;{B0p|V$6228)d6GI3tF)Y{feoZjj8#(J>a5Oq0(;PTGjg+J5L{lkBP=w^K8cGMU+~cir6j54&EjvO68(d(%QXLZgI6(Z#KM!q?xBelR"
    b"O{<xK3QN-(Y1)}EYE3}9pZAU&A+<fL9f5y76{u^OU5HKf2CCgCr<SsbRTlRan9~r!)QBvVWl&7*gJMETSH0owJ%iK8apbr8{Vus@bR`)#?Ei1M"
    b"dy0dAI8l?cY3ef4Tj1HK)+$>eD@{(b-dg41ev1pM6e=r^)Foex6ps+K9rmCaxH<QJ)H;^~VWx5R!Mmd>d^W2)!Aa?l=nq-I(oW>QlS@JGaq+Hg"
    b"JfR7viFJHC@smNwdX=EV@ixnWyEH+LZ6R@&yId91)xHy(5U(2hjuGlYMN|e+f65Ya{kdIqsk#OJtCHwMGsCjP{%TiC(MGzPc&xqgf(Fity>Q|A"
    b"(0a6Ws<WAhI}zh(y<S9jVc}}F4033X#^DC-IJS5<>$YT64FYWg*{2K)UhmZuSEh_eL{yeJMQ<3_&Un7o_uzwDR-uL=@W<HPzKS<4!-lJh!0AP5"
    b"9fAX&^W7E3_yeptqdaZVcimJDdACR`7l^gnM>97{J*hh>bEsatbW1b--eAXq82wO~%R3vJdc(ct^FDExpZZr8A46P!Yuj^|27R9!cx8#Toh_-X"
    b"aFmnvAfz<$sh%1Dtq0XMpX%Z25=VPNr9dAkkZ-Z;k>sEw_wZk3D`HK1sI6)=RM?HR_{=$8XHh?2f6i;`Gq<+(K5I_;sg1!IRqRP2&<QFQt*=x*"
    b"72G2w-o#ugAFSG5t{Pb*=6ZIXKO2B2v2ybap@%ZSGHI+mD4X6bLgJ>-c3gd?@Fex+m<If7LYfDOdqoHiPOqMtmTs|fbe5}@Ypd83KtJ`dm+0{d"
    b"qi%x~K)5IKabo3=^;RzRwvcFbDI)|=TrOWJS$ko}BAuxotlm=raC&aO5N(YLMDT-FY1!@vw#id<Q4O8Cf@b}L&azq^b1Z0z1~~V`f!Q?t#713}"
    b"OP+;iN_glAMoFav=K_>4s(&jM@1u-o)N5H*NlQ0z){Za>5$tu>^WtmGj5&oWt8kPPo=+c<KvCHqUh3~gV3A06)4>3herL5u09<7oO+25^Du~%j"
    b"a^5H{5_<RS;^8dD_%(ym<-YYnoUb%h5b8_%aN)KA-`-l2wi<5Ab(d#AMgEkoP&AYS5!$V#olC{TLXnZEa{@p|+-gWhN-FQ3aW}OE=;W-Ff`#U6"
    b"5kc7muz&5su~l=8jbxgs?Es)pt4!S5r_`9OXhtp3EkKF*RY&>YpDO{MHgp_e@8%)UZPCb4jH$zCTg9!H7wO7b(ran#UpsZ+M|GJcTB|HhR@IrU"
    b"N`NeJ6r*`>LMoo>_^wTQBzb1}%TBK1ik$|uKrMm|-h-3-#z{$3|Fom+DE=z&q3&~Ky>cGn^c^)L7+Ku-SG9vm$kbwKtYUfepevM533e@E!zx++"
    b"1>Rnd)fzX6K?~vYtdcLuA>vVO9WFK<6`5R{YTu43q3t2#o_}PGA6XO5TaQ>v8OkoJ)CacARA@!@UKVCY_dJ);yfAw)kLWBj{UB+0k<q_)O}_p`"
    b"2Yr;8O)m(((oY4#y6UQV1SthFD!U3FWY^;G@6}>&3Y2G!lC{c@nnm$7mJ2LKxmu5uh29W2^5#5<^mp)DIEuq_G2=cu|Mak@v-eq>=%3%mhP|uf"
    b"T5QOuG`8>@7l<aZ6v~CoP4m@d&K~QrI}<^U8e4r5#nvE~^G&u|h82sHuMn1l;e~t8u}iWKo$B5PfwnWk6L;gI;4ykG>^1wrGTge{3+%SV7NU9;"
    b"*if|Xl@F*~8+#a~&0M8^>qC9KsYk7+FZ_pmmu5T|3yQ)DqMo%V96UvTsG&7*u&XpMJq42BJb_vk$%Qppp!52Uv&k$Yi)S1BUsv5BgtOY<PLBz8"
    b"_Mva{Xaj7K7v;2HK+-bh&|ZpRefv-oQ4~E1_Bpzm{_B~3C@|KL?p<xc9n{ijDw0{9>@0$RYp226ht>8LLlUBnx&i#28V9hyzi9p;J927b(@|F^"
    b"KB(t*uGW-Q&na(o+}>UDB8eW#GYV@ch?DfkwCz^1x{u3wR3a54I<A>bN<1#d{?Q}FX95d8C;3y;6l{<lgL3$@M?+RndCHqm_q4zfeA#aiY#u!k"
    b")^>v$fKZCWKZjDahdA24hOYz^LRCg3*@xQiy|;#p56X61(NvU))#m;~%FkOX6$HKSlusA=)l6B%yMJXMO1nXZ3NHLqsokpKTYcA<qMh4F^w`b{"
    b"$EN;~b=3{{vdfYSrc$cI>lWO<M~&Oc*XPd3#2g&V^t2+nO4+!P^9Gz}p)zv77kG3#rKOf7vuM6CxW@B*o3Em%pb<9!;~|}#`Ifh=5~$_f<bJ4p"
    b"8(VY$y_l6;*II;Zb8M5?r*yS<Z2>{8w9nm(D9?bW29@7a^92Fn*~@uSBp;-gpR1QgbDDYHn%HsId21ZS+~&izIqG0>|BW>$hnjD#qxIlrD-Tih"
    b"*3Cgf1G|IlqXtoHZu5G6b#CFsI8P+9sTL=aA43h48V!!4viEAWwWe7%A83!Ict{ypNsjuJyTz-yMY{uzTI(xMQ+wff>kV9y@msrp#GYAeB#WXV"
    b"6{T5OR~-p5s2cJmZK_VPp-MLI4XUa0-cOnWfu!gBwOYC8Z>pOuP3j>Ro@MQIdDca$>dm=JWK%6Va-)ZaLtdekWA{~s+ria7OKv^yUpX9O8@*hk"
    b"!X`M&gOfSS1?q~ss^>$~T!=0<`WPjxAf4f#y!Rdn@hK$t)~gCZpQ+_AeY^JX!6dI*m0!IEziI^K<v0$wqDmvZvTfC@>Bq0RCO`I)ePRt#Yvhq6"
    b"3+a4<cXf@FmNGC{+rH+X>`*%F-tFGTsv0(cFx{ozuWgC_ds*t^5$yRLa&vEt5SjQj@g67rsYI?m1Y1$7Cn|_tlq65-{MyMJne<<39+q95sHAjI"
    b"n(Om>bF?>nZI8N$)>d{Mf5O$FiE~H_wGb?qwcoYgsGimay}Ve9vI@eN_mh)ZQLdFyouqXJi@6bUYV4>h4~e<kah{dfzcnrY$JghTpHLRtDCEl8"
    b"<eJrO(LG&mB@v)VBFgXKB+Pra3$KYX$EbLoyReG)!0g8>VpTH*j6G4K#!CNHu38sXQeA^ns~T|unbN9I==L~*gl)rMs~IWaD{-(?Aeq#XTZuC&"
    b"9A>pSWj|bw_ADj)cv%drr*n)qC6rT{T=P0k95)bs&i}+;M@@C4HZAjO=nOb`Feu2-h*<AEq-48ILzT+R<t+nPAo)3(eI3otSi^IJp1XA6g!38s"
    b"@Q*#!Lj+l9ls&n}UG6wwHCunyoM;PGj*3E6E(NeC`8trnyc`=zTZqj2uKj5bLj0nG+_$GMZlQu0hLa;q9IM+Ul=$A(a+~<^?9P#CNMGkQv<=NS"
    b"r=F=5bQuTKktx5Y)~V;%0m@mD<T8Pz^I$M&&hl?$F<hXkJ63=*7s4exI!$R7vHQMblaOTlq{FLSG&?nM3!&>VVCHG;QbuTkma(m6SCE$msrCTp"
    b"c6IGwoUw^&_t{=TweDKJpFOOUR%lG#8ukU)X|pwI%1_U*4I>RF(zSuk=me=oL4nN;oKX7K&4kTYp-n4J`p;v0D<6DoxQe?VUHTyk6(iu8UK41;"
    b"FXW-P@70*16Ey^Bb@3t)4)la(-N(L)FZAg(*A3?Q6-QP;UmKyW`!Te#5*lsC>MtyVr%PpATeYr3oR?IG!=Ii80mAA;9Ll3ZGin3vS|r|Cm4UOS"
    b"xL@sZMY5OUiZhwu_1Xh0wB`ZQVk`<FLreUGAB+VlFjYQrgx2<>Lp!m){sA-S`B0yw^mm<H+IS;7l2%;=aW!FO=YQ6b3`>Oc;8|Onzgw`lPB5yT"
    b"XU^^>6p#83u%iT0y|iN8CK1}ntwE7P+Ow@w^jo|Ct8#8#_&U3ZHbgqLBXFF`#jB7neSE(4qXTHPl*1<3&gVtg?@{r6F$5+Udb@1F${lcqK3ES="
    b"Wnq5@+*=7D(6r(;ekASTk`>qo>PhK=a<djEm}Di*xDUC2`9i-zb!v=;s<K+XIy>Mmv9nSKb?QTp*ycY^<=1%Y1W8wwu2Sp5tz-_gJj^T;lJ)S_"
    b"$D=MbXC0KE3bN1y>XBU`!`^s{Ws;@`pGb+Avq`^`<$dR(q%vl5u}9yqooL5}70dMFO53t>u%D>KOsAopc2Jy}iN%R&D^i5L|5=+7KARy_T_Uj*"
    b"FkBr_P^F&kZM=0#LB14TgJ~q4INIR3D^B_|7U09gL050|YC)&kK7M+dKBlfeZ`u5)IGP3n?#=YsWnpbfmFIqP;xv=LAD4GI=uy_6G|1+>|I;m9"
    b"HB$n%*K={9J(Q6Nnl({FESV*d)hCbz*->!;0V@r7(>dB=&C)^w#yB`%O}=6ah@f@%@%{T77NY#O8_Jvnr4(0W=~G{^ioj%Adf_GhUfL8WV%wJy"
    b"zu@MQ#CPOkn0j_b7ST$>ZZ+Y@TWSNOyS@|JL$kgr&6^N-VOSMTth059YUdwy4kNsyp1Pune!<)MIw=J2R^U7vSWT3s_0_X}w4x{T*$5A(xwn>S"
    b"1d`9wrth!3+qN`iS&nHqk}lThu%T<W3^YUtD`rO$J<VXA-PPoEwq1qqI&!mA{f$Zp2^$LQcSgdqc7{?3#99AMbG}L(>EVKE&te6s9R+08S()r|"
    b"w9J#PKTqHOS)GD?hM8&}fYxHIhSBhf2TOY1f~ahm90sfs=C(YTHMztMQ&=cM)?HU+%Zy-+S5i~!OHq21Q*>9s<&l{fB$7c+YUTRuE`q0uv{D@~"
    b"Ns94KFACU1`zT#~lPmSK>OsxVl8AvpL3RoxMW1Q4{lHrNt558OVXTurYfN<Cr8j#R6l2^8Hm`vmjPtS19-YNso=&03eCMem@9AKr>K{su*tS-9"
    b"$7+-$0Y^obJ5kz2aV@rgTZaeLfn@c?Up4M9>P>I@#Uf39e>5)iWY>{$aIPAPf6nu3+hKt)4R8?7sx}lz@9`(nz3<MM(@F+>8hua@xPb}w29bJt"
    b"D#NR#WV5oSqWBw(p}{a&MX`r)cy=VwFvRWc946(N!|?)^p=*5gh0o?ETEXvKf5Si!B7Pn3pd-7w^*<C>%8?FNA*t6lg$g0Kj@9u60=eX9vbok!"
    b")h#x!teh;y1@|@%AK;Ky^j+xm?VGt$-?wdIQgR?6wJ~N?BcJ%7E;fMjehaFX`FGZut0$2<EGxf5LuP?R$>E&#8J+J#Ui)sh`9(D~s(|BE^w#IG"
    b"q#?6Aq%!qvGw8|9*B8zSEWTr_(Rwv+94KIKu{&)u4kfrAZ*>Ns7hP%tJ&dztbNrLu)Wvz+dxTxq-36RtF2mHBerV(VwIw1v>-?dYA0zKpYGso`"
    b"?otD`1@u#Jr&y~-%2C0#PW_%a3LEIO!99(@*bqbev~W5bwH{?Y_lFZD84>Aua*{i7lB=RY^8`0t8T6r|NW<<X9T-TW&RYXx4REC64_*ZG;L}xY"
    b"%Tp_Q>-opeMdxMH2A<B+eDzPTS|$MRtHy1%(%v#i{Y!kRHMS)`KlU16{)#D2m5;67xd2U|VK^XcD#Dszu?>UI4xLP0NE{F;>UOwzc?@mRHX3xT"
    b"CpJudm-+mM5Y$(1Rx-!3W$cCv)f6t$vz3S#DFEyGz#5sNIWjvM(1ATS-cUxfS)GR^c5IuIb_$6&prAF*S6olo*$Y(Whktdxn$x8v(G9Is(A{0X"
    b"%6a`^I2g8b`R-I>Sa)O3OVrjHrTY15f^l6T#k0iE5(2S2<p6_OpReQ4w0R0k-u!u1&r=&>57g~MK+VO++)$K>a$u-q6-A~x7U5nMbbSc@?fqu!"
    b"kF62@stDwqy!OVX;-O$H6#uVq@Yg{l7}Oe%oCDuK|00O4NNNJww=K=B0~0ZrZmpKH6oOUvy<3drfM?Uj6o_+hn^CJXMii=IPseidPdKWRg}gEe"
    b"`L^e2<Nhd_jiqE+6_?TmU$1BeVYo8=s2~t&Q|*<FeRcT3!NTM2gdSizY}fl;?P*`E{-3S%W^iN*8)-DHFy_s9&plpXfeY%KRI!H1H_yARc<|n9"
    b"r@m3$i64ZPM748uir8I$s@Hi5$Y=+we%IR2&8dK{yu!BM|8Bd;ng9CrCn513FI>+b510!~l_GEH9A}O2xWe!#UVj1xRHY70sR_x^k`HZTJrz!B"
    b"`||dj#T_wn4jpy;&rxec^5?YyY3#H?a>)3+b9SEH$zN4TqGy=UX=Y@;t>*X0g<YXFqJ3)}jAE!Ee%B5=4-j-UH)l%H$9cZP8TZ84Z;xm$!1dfU"
    b"^vhcTnMmR5Kvwk<zpZ~BvoiSEIiF8^c})C97bJ7k3VN>U#aXII>W})ap0(mp&TD;lh!O@lPo=e~7P?y?uFWemovHIfs+F>ANHg2>;UdW;Q-i1p"
    b"YDYx;`J&>J6D#w82N;O1>gl&L-R?c8!s@7|s;<bh0BL(g9c{MN`@%Yl3eR$<n*5YD?}y^MUM7e<z#85?vJm67nIYQ~9nEGLKDB%9(4o#}gdNhF"
    b"J_h8KZ$LN5P~)!0HxULJZM$L);I}eV0yNLz+$Il-p1El)NG*)J!FdxlSymUd#H(E{dNe0G3)3*RHQ1Kt@=*>fLZ2q;o*Je$+pn?JXsOnnaM)3d"
    b"OW4#&WqLe|!+yI@Hne}xkGxb>lR8<4lyyR((@ss9e*+{tH{`0m?l7_XZpO5>`59uX)*1WtvV1{0qxu-c551smb)8*{rS|-}@Ecdy6U65~?GBp0"
    b"F{)?W*824%KAsM-IqNlC)%As$#)`Ki3Ys&Y9m6&%^c-xi{-z92yCKfjLmiLis-L<6gbXuieSdX_#gZr<4fSHn)bgS-j_2Hs1#c6z#8j_u&jYBy"
    b"wscvFHU<Hz^$y9w&RcC&qEIqzINC_A#s=2>nj&y@xZ_i~g}FA`oU4jq069yovAu+fvde2~xb@bh^X|~VJ-W-FBa0nY%_ehG@oLv`R-fek9+=&7"
    b"Rj3FD(dJK`>_hq8U5SrwR;?!DuXF6=aSciYSJ)Qkj%Cxhsm<*)Zt1H~drwd?z8(?(D#UBlsg?SeoIs_ek9%!Xv^w;fg??`vD6RK*?R1|p=IR9Y"
    b"qpj*sCQur2#|RQDVjY(8eSh0(jQzH35l8iGsR0j!G{ENeAV*chF10PQU7)D7*fJyMYk{F?RM+=*w1?UVYWeH%OSs#fqpl6ry!ZT@big<4uG0wg"
    b"8&r3gLZ(4h&Y1qJaXO$w?Y_EyW@pK29{iBC%0*%|VV}W5QK6cqj^>zLf@eLd!GKUl9mGz5sFCHys5GrU8T1}($mfyGyp=UNQ?_G!;ecrFobtA@"
    b"1qp4HmfKY2)%Pq^+HnB2DMC7}$y$Ae*-#Oke)Xd@Cu=u(%Teojyz4_;h_jQryRPWJsy0}d%lMt+-fo!qe6vm-1x!flYlR`B5IQ?Y>XF2M^`?>D"
    b"1BHI1O%v@8R{$SHJ!~A%vj>#%J5*qG_wT%<Y~v21l42W+P>g##O_W$DmU4(yf-tm4*CS0_?GA6@=0%|1V@O(2`Z1e?Q6n>rG9$R;m!(#AHWI=$"
    b"(qmcXkTUOiyXiHkqw`b~*)HO$hNH5kJ>k@#(y{BTa!Lpr=k|!RYh*cwW)yGhlxpHwuciYiH3Xg1(qY+>@XTt6|7dNx^a^lM&|r}7)B#JnUo*kt"
    b"B&*Wq&Ru+c$=ursjjd^_?^@d-xGkzlqHyjRuc#Y*cWSYMVUxq$><6>AI<?L`&`q%)bs8w#Hg`#Mja_?F1v{g1?iWO50=>v^lj9(G9@pldB9HSL"
    b"v~-trY%#)`-=0#hEw72w>Yi)piQn|w?HWYE+Aq|NMUMODL4no1Se~?NvanLnP@G|J`^*z1{;t#DtaB%@vTTP6r$`d+&L-02ovkaC*5%B3ne7BP"
    b"BHR8x)m)?gfTiy}U|596UL99E-!E9+n*ylXqiSJgW(uKWj@k_t*%w}O>8ihut;jJP&kIgb{+mxBaDX}q*m9~F0EuWqL2|UC^5XK9!og_#s6P}z"
    b"nS-=LH@1<d;_TS_|D2tJws*9{mD&bDNQPF{>d|lIw}2U6FNGVkz33MfPbd7163NyU=9*<F$l|JK7Lp|D)uMqA{;;lU^8_h}M*5-dXknpksq>C$"
    b"JGZe!t>WvKIY@&s(`OrVX8JX20u)@8lr%w5PV&zY(|^5PE!GZa?q5gQ(08SMqtre%{U{$Cll|_E5X5<3b;~ankmYGkH2)PzAH~8^aP8{>b`v-q"
    b"H44!AG#Lj$x7oOilyQ;X7zdL&UGFcDTpZh7y1>I-+U8ZLMl|oasUokWzJzx&YKJTP8|&S?WyHJLlhjkAT<?%O+H@{GNBI`p>63B%+l!X@%}%V^"
    b"j;HF0P8%~#O;IPHSS}kZo}<Y7TPT`pbX$r+T<*F#{;O1(&JgZ*%OVb@>_liCr%I3AX7$=5m-XQ4r-uf%>Ku5NGx?0~Z_dnS<<9MacjtnntgyEG"
    b"sRw(_OD-)l@ErbZyN2un>|<#uo<(zM8GY4(M8i*$eXeJSKi{Sq>P4?gnSb@|wd$&F<@>_hYRd{wvND2^D!gh`zm9S-!AuHM3!CSofy8?dwcLQ;"
    b"5;iSztK^_vt4^RFg{yE6)b(5w%@|<w$e>U5CW_1G-fauOv!|o5ND6D)a8<IeP5*W(c1OC^R!}`di<!{$)&hD1g0qhFkd2N#fpp#YHPW_kM;-y8"
    b"rN?w~)LEmn%9=$VZ&eG2IVEDj_BVYx>SQ|+)!)M^>hR~^U1^1!=j*67&@GPR-|2+5Bv+-q{Bh>vx69(nxB-xWAXLquxT`j)D4}*5Z^zAc4C~FV"
    b"q*%Cn<$BA+2*7`tle&l6TapW61Xq+k6>_6^|KxyG-n0U6)N?=Erjh@&U#FE^4T@9_kbO|xRLeXlDEG{`S{-9D?XY6}&g_JC+zH-%Sm@Oq-b4&V"
    b"Eq(biDp*%(`)!?_$Yl0_?2b99={{r62~@jtd}+GC>jJ*3Bcav7Z80(F+)tt<_SXW;+yJgvv<J8wc&z_E@BG{foU_BsN@NCHt9#C;B`K7rGpC9c"
    b"e4P%o1<D=LWCVA~IT}{qZkz##t`0gWJNely6|NY<y(SU$#vbCT{oygCu;p-whr?|KPlR3RRc}JZo!l|k&*X$jFKj(EY;$FuO^y4IJIocIrbB_n"
    b"Eg%+zyci76gV7msvPO)x8eR(w6!v2JYuW}Us%sB6=BY{0?tM@qUhQ4KB|8pO_tw(2s!&iVJq;XzNY7#lNH-3TcaJq@8+d(t3L?=mQ2(c8A^C<G"
    b"!)%d9_ESD^BXLH`uwhU!w&kY#rF<+V1BLA@o{9r_k1=Ddqr_7~S3Db!2F3IJd*@u1c)6PcrfTB#a&JfVhqqOSPBcY9v}~1ch#086_fie2rY6O&"
    b"#Nw(gtP1c|=APSs9xd?&MPe}^%jte|kvryg0b4!1j_q6p@pTBw11h_>KOOii4~#(NC3VpPVNSixaNm~3f<R3ciXE;_u7o7kujVZm-mh4nPviC6"
    b"z6_G!ukyr0^V8htA4;%M0;8p;arWe&98KvVuC96*6!ivRZauZd>rk_^lhVqF&TiWvYu%+4Cd8+HrS*xk$M86X+}PeQGWD}wbu}<?mxg`gk(M)G"
    b"9-x(L+Eg(LYO>?lR;uJ{R4g7WLNPn6f>Bo$B`k<{8+7c+)z9um1K9TrNz?MaRoO7w-?Jw&JS}r;L!}q{Q`NHX)mEm{BAg=M9j(4dA#s3nq5*Jm"
    b"G3%K0)yh|9Hu|nFbES^E2E~sGcM8;o)38rIn}^nx^60?CvrSTp1aWiT8(PX6vmr_%C9E`6NApac(A9Bwit4Nd!t8jkYOTe)PTA_5b`6`3h3XiP"
    b">R37tL&8+c#ZHme?vl|SWdqc;S^2wGXU>;~tN+LBS}R+$W+{mAQh`972-<+s3qC6}9b+@loH#9ijOA(55(yi|Z*H9Zpdy2}B!-u4ub-}qX$K+i"
    b"7<sX3KK`I*J!L(0h(qDkA7Tz+S!vcMkR5(33%@&1w``VLnC<2KT-`c1T;5xww89m++S}Riq+{tonl+h%A@8IvVjg8aYx7!lW2Km-t)8_7Fp7)3"
    b"7Ny^`l5(c6hOM*xvnrQFjhu24U)~2t?F8HOB7fD0>l79K+C73~m+ckT44Y|X9!~8esnPPLWJx;u+iq7v<7T?LF9Xhe1}ZVGwZ2!ifcNHH{68k;"
    b"NogtyLr;ecc0M9ajS{G{<Bf4)9b4r9K6eKo72_B+{<*dW^Q=n>D%e>xRG-=;=Bq8YqaHq2QNHi(1go0cbTbp7eD#oK^IKf42ns=@WETvy^-9kE"
    b"j%r18uYhKA0Chwbij`5NIP!AeT$$Wx+#S%3Uq1KPO<lsR15(p#YQjx^ZpwtW+i30Io<>2(Q6TPaTjuQi;@XyU;7oh0rq}autKFk*oAY`!AzwXW"
    b"wNecq6sdU=6!Yg8ODp|R*cevSd1o6E#*${=QmWHat^#4n(TN3}h_wx6@+k=Ot=P|wvNE&uDi1@o<zi}!KtFzHFtq%->Ry3qb~On#vZuDHtv@zm"
    b"R~a)wyh5yH5(fd}nK8c*niNSxr`3bv7+;Xo;K`2=>90kEuLpVRbl$sdtE?5{inl06;jjuK;m?>KWM;}y_{Q#U&@*TRH{k3vC6Vyx^wJ(8Mb`l("
    b"I8a_6MD^`FL&LDx(lJ8I@~%N3XA@Yc!{RlukoT=&m~Un4<o#C}KC~;4^*SJN9Ps)jOuaS11ImbwihJ%J-))Ci2bzumlc<WnXPsVPP#wl~TW_p4"
    b"+S+FJW!_KoP=)s*!fn&v*TAUvw0p>CCl%E67)yv#|13pF5%$z_mjA&~6Q}w;(R}mou5+Ix#4EeJk6H6fQy5t~je=}74qX-1;+k^M_&S58>gAHV"
    b"Oixh~Ngw`|2E>xDO)X{}BEVO4*y%Sq-T5o)`C)u?HEdKS)?r@tw$-QeWe?cDo#lCz;5<4u&W}UnI49_sk&3n))v3Q6DufyJE>{uOu%UvJRj$)h"
    b"qma96r=E_@fr`JaJt}Z^_&c-@_h9bn4!97AJyy9H*yFA3IQOM;3+r%z)z^9!Rii^p?>&90=FBKu5@y5H3X`054AI=95ctYAE0m*0+hE`3K6F9F"
    b"&?u+v$Dg&6>hZ*oPAYBn9ma-N?|5L%)zjgp@SRN~Hb;>I3%pFgGhdNMnl%Hr{1_@4nP5V>cO?h>{^}v%`sx&j+^nTsrOt%;P%9U@V%*GO7T`6R"
    b"El5aktq0$~*6!!F&N70gvUBd6&ihWgxVOB{9JHQFUrz*{nK-gAA~nUqXc-!5uBlditBHC$utgQlcJ|C#jqwO2x<;6QReA-qn?n+o^QAbK*ngXM"
    b"ZBhwTYt=>p18mk(WGkXjl#TJaYGgkD;v{?fU5$=<-!Ow=kGSbYZ>5k<<@RsIg_~|`)eyGL=>KMr*2e_>tDgLF@nf5zX%pfE_+ouml$=c?IY|(V"
    b"Rn0Tr{u#Al@8df<U#ebgC$Vw9?>(zKU#-?Vi*($(wWJG5dU)+|-ESuq7NIc6@K5P_x7zNIlWS|-+vsflH23V!Yt{Y%Sf-=Ffl(_Td?#~Zk-aLG"
    b"yLap3EV4lk`?imbzB_m#vF5`0CSEA&ft%Su+h_SVT^`)RIJC_=Z{Br%F!jDOAP~JejN-(mp%hRfeWmzawR-z##TM2p`oLYxp{fevLcaXn!mZ=l"
    b"1}u^{>t9++Wo%YvmxX+_Sudb0<J<XEfLm8~d5P@%eyfi`26U4-40txP(KFXxZNw__+uj(pMkpks8(yO&s|1yYFr~HJ#f)3t*)~E27j^FDL^|sz"
    b"UIoAwN$y<otBCHblH&10Dl|#Vhp4C7S+*~{|EcFD>aB#~yZ0;<R{W!ba9CLqBty4w;cA5}{r+iM&dxk4Hy2srG03_KqFJjx5I1*!z4ZHUK65#D"
    b"OzCtkJ<09<hj^k3#}wgbg{t*e^Ea;ac=Jddx?ab<hbvpu*l7QZ^4R(koKDiHZT~Q<sd&p$o-GWFE-x9kvlN|I&u{ym*K20AGBmB!Dq=EE$%mwo"
    b"H>ms4y~6f}=4MknpC<PvJdR(d3Q}6+VgA}eV8`Xa!1h2E^jh00Ii6w~v)qGOcncLQ=e9nJJnPsAamU<#WhP&(xcS4ftY-FwHr%mx_WMTEYfE``"
    b"y8Iuj-5uTMwl}G7&~X+T-)zAS32dTFr3>g_e!oXH({9be*Z(?>?vV}RHXCei*Q#b)vYeg#po?YTE+a-F<j&E(a7{}VIrprdN{VOAB-S2k>sAa4"
    b"k^KC@T#TQuMr(AHEI_J6JPZ5peCwZGLS2pdc`nJL<fNmst_=+GM`lqpB0R}ZO?vUJUI(ffw`n5~R$RQ!ky0!_9sdd+1SZYi<tVBCtR&?JU~T|@"
    b"cLRkNP<=mZTu_BJ>f_jMqz4E3f}X&Jn=Fw3k>l#@7*^fF2ijW>`qin0_4h5)!-VE~Y>CF05M<fMPj!(K?fo_#u@gqxEBee@qsLlby~~V5e)R%Y"
    b"T_C$P@tDtVTi6*CD67ToHACznY$%Q3A99L$(8*xyxuEGNxhTH@gknB`0K|E-=S0Q#PG3DvV<N`3zM$5^BifAQugKRP_y-Sr>+h>!4|y*4k;z^e"
    b"YDzn^aMY%zu$V5h`AvwZL*Jr31SHD05)W=d+-IJhHCW`|-C06MXC!LZQQ@<i?eG|f&?>6WqrU!MtJc@5QQb#Qy)5CgCiiqYbB@lkdkJtb<w+T?"
    b"qeP~oD|gk&dX`?!VXw*rjXQ~=WN&sB68xb<w54FD8NGFn*^ck91E}}v6{Fc)8`yxEYJ}>0N&+;63ax;~Z1Lg(TwpYh_DCCE4BQ)a6V!QiL8D`;"
    b"PYi?3bGz3+?axxv>XzK(eYXdp?_DC~wTB1oJg38Tx3!fZ#b5x845dSb*c{%oQ;hB0W{MWhHdUuJHSW9F*DQJnp!#)e4PT48Bm>8*blipcgP`2r"
    b"4)jX{|0V477|QlJJAaN*)gEYc7FjL9rSqX#%20<k(Y@-+Co`)JqrMt&94+mu5V5i<L`0DT_q1}1qZLtpu0<M_*{>ik!fbIZ*pu08dnh|fBQ?vf"
    b"l?iUewp#5V3~x-HNQ3Zp`qv*n^D1O2vo{2{wqmeTiINljX|uHQvVWDVPHep2b^y2=w&2hPor_vnm$kiRKaN~g2QbP!%ZY+Pd26_g=C{Q(iF>f5"
    b"plI9T`)Oi><smsW9IQaNn07b<@*?qYbjhG$9q`IE@%fvA#kB70PR2)G9Z{y^!at}=3Q7a7-hj2OKqB(2)}Lm74?xwEv<9?c2IBB*ph=wvrOqZ7"
    b"Y%l0S`@qHZtNw1SYwN&CW4~?8(lOfX?%OaZ;mF`=xULrBQ=FSVY}Kuq_D=hNg6QpVlllsO?U(R2tgUK|pbU0qZEehmStjyJ&dS#|s=<9*+k3G{"
    b"ow+i31o^;&$8<-7@^MQJW*!f_o<6qUvMe96*sJ@l4a@qloMozhWh<UlsMPkD6F3t6s-tryJp`nWGfn<iHwz50yhKq8U{lgr&G!kRH3i?!x5<Ub"
    b"@c3ZOmMD%F<K`f}9jWwKzM9eppTt>Xe1cJZ9kXVBHOzQwQY!PW(c^Z_#qZ?CPy({a*Iadu`Y7|oxT{G7ktyzf^&dK_p~+jRQt~SjO}X^$Sz|5W"
    b"bow#%no^EVq~%Vi@T<|;Zt1GU_5bj99_#ltKc~kaG?II7`IA^7y(q>qwWlq$j2A!+i~E9c&W#kq5Tk)18^*Vg#9y`Ey|(~p?4CpAK<u8{TPOnR"
    b"OfP9{HqE`-7OU1@as5@zmatw%?jk!X9KsFLYGHRr%ybqcM{(;~=ctcti&l!xhrHM{<t;#`!E<tc*yvNcLZi(aw0~Z^Ms<F>=`>2fWt74pq4uXw"
    b"`)(z<7!h*rq4CEa&NiwjuM6t7cYG^J(=cbMWoCB$SE{^}kv^R%B=<4d`><5Zc;hu?8i;y%Y|e5&hDrcOq0zR+N2+Re2FRImaGPq61zw#cS8;~S"
    b"09jP$vBol~o#AG)me=SMZ9iEX7Ba+=i{!b<GWMz__Nwt`;UpB&zD^L5@s8UdA1jtM&RZYa=G25%N&K(QPsV(;f8p|iKbqsyK}dD;uEJC4yJ<RQ"
    b"O^uGXH1YuiAaN*#l9uMH6ZQbV7OD539IUH^ibnQ>j82kH2l^{`gEIzTJ8PM=CnJK#Wehc_W>={v#i`B<DhKbt$bymmY?(Hk$Ne{Xrd!hA=G)GP"
    b")!iLURQ@;Ts$LK5!)rR&As!dJMqK9@X}TpJz|=J216~_Y$fub$SB2Q}(9Bh<UnKfBx*u5q!gIn0NZ@*R{c%@8_Fn%v^AkdT8|*j7rF|I&{d<FP"
    b"p{Y)K_A=2`cXG)>q4VWO2Q$)%KeWel?9PX%#T2*WmQA44Yb;Z?b60g*O0VVZ-$7nar|9aid4Notj#>$@#K;=rWQcd$K6t$W`2XLsFv_eOcKEf0"
    b"`>Tr}ph`9X49I#qYK~bxvY~@`H8}HkANeY40u#iZ1vpZ^4YY+<e{}S$0X^0oT&KFDe~&+Rtl`n<09E~RU>tLrYGY)Tr&u+&{t>S_44azPV^zbD"
    b"D(Ta<KOw&zIK2gHM`!z0999!MGDfWxbY0ZxS&q2r3asTjU!H8}tNI;iBuP?t^%`COS;yGA3ykjVKWER;VTpF+Kc=@j6=ld1I$-G4eqo+H;f{`o"
    b"U;v{@MSEO^e<$t|$PA_%3iWquOv};l6rR1@mx@JB@fLH(1Rz|j6r+{OKHHh~ADt;@)hG<U5(sMhkdI^SV!U9vQCF?Xe$|2R==oo+|8<VF<3@Q^"
    b"m*>$r(nNDtuc#D3*gqpiMER>`@?WdFtyb>&i5IMwi+4n7X5K6n*wNQ>n7&aj2(vbt+3}Y$e4<_A65hb?&RPy0(Acl;lR0P**VX*`@9N$xyq>^F"
    b"YCfS>Lp&^?&E+y;Z-X)GF{^&<#I)b2*$9s@q72SEEIK-dzGi-p_H0&K&q&^8_l~Lj8aor9Ey)H3)D*olJ!XDAqdZOhhttflzmY-*-Yqk2`fv)%"
    b"2Xa@3f7Z4YAt;a5EcHz4<e>SRAXZZsl~YHi66nmcBf+1$xyG^9ZbR^bUoC`QT}%Ma&L#l~n`yw#p7j9}{0=RiEWQR}k%OT+{#t`n&spKE;!`WF"
    b"1_qt>>Y?*eGxyUJuM>y*>=0ktl$^4+nUKGyWk(x(olyIBq{h&SHL?<F+!?VYH)#q#oy=g|l2If+sg+-k4^Y|<-%(c9M*35NDZ+4b`;Yuv$>?EL"
    b"3Pd@pH{rkEdnz$7+vW3r!u_^N3l*zBo1{zmP*6q{SX4F`(=`JJ1YmNEcN4_*Pt^Cj4*)}%ttyc?Xl?86yI96{2H4vp4-ppvewn7wQgr(_n*2(?"
    b"XBfNgkv>P>R?E|G&r;vy$F>@9tq^!iRTUP!1WhtN94-Cczd?GaN!Q;5p$-P}BK3I@wXIvYfR(4h-s31x1Ug`u?FfXHg(m>_#TWXsP-LKoa!c@&"
    b"eA<YbZA8ZRe2*}Zi|8G&o;mCHiPW&g0i76dz<Qy+*jw8sxS7tV$8&}0Rs#ma(OF-{F>2*@6en9QN!nT69CLpXl5S0e#J}Ftz#FH=s&MFV%47BZ"
    b"tW3iu98=iz_h#OFKOw7=63Z7m8cm=CzYgp<JK}LWmT>;z%U@3>hGAeoqD|&p*V@K>Tt3W^Z!e1;XFCscf{eNdWZl}NSE{nQ>f~FqlU3YRntru9"
    b"(~hs-xhp+(`ZB6!EVJrIBX)3nFzoZ_aPK`m@7j2jQR~D7AS;7gI;O~()S;jq*T>QA=oRLCw%)u}{d4BIucgB_{;gpmueI53^>$1HB6ZLMrUHt4"
    b"g_juOo3bP3d=@`9Ql>rSZ%AUF-cfPP*+#)}?s**@v_5~;{24p8=PyYc+cT-nEqLYJ7&I#hJV66yno3b(<Aaf#%?>l48~;N0(*<v<m-jJLZIA6C"
    b"6Oja!bn!v`zCWA?TNfm0)sp++Yq<eMyd#kIhoqEpVAW5fjrK}&H6_4;I;2dP_B_b*>Rf=c<Ow0oWbZ$dCzcXi-fQW=iKcD&j`?~zz2>QjHADzC"
    b"t|!>jNpMUol-Q4{b@yz*YD%XUNBYRM488r>YQi!;+njo@-RsXz)4k(p+gT8X0qsYE&@M>tVJ?T>&bx_IWDdFqCgpWlE!#a{b+N&Aw1F4fzlqV0"
    b"vu|xHJv4_MCO(*WscM&Uq$5a0UqYp`HK8#%dct)-Kg%mX?z`%lqnO1+FLFiL^>)(p4SAG|6?Z39fN@mv+POGAs<kE$@4gbfTZme_x;jgG&=@nc"
    b"kfV*wTC2dybWDnRtHZ9<0k03Eg?fU@<~p9ebuiPbj>gnCL`>jSP~Rmp)sy*L9mdBM1-<4FqAt9`))Bhd?NQGfm6a-oT~>ZK`x5@lMVjtTSMZ&k"
    b"@vT(coRh_Mbnc_>uitpK$#J%~#S*GKZV-sYa+V)E3hBI^ugHs|=3LqyvVbn-(d+nA471Mp3O{5O!dktH*7VF3M*X~*e0qpPE~Tco4T#1h`vH_9"
    b"ww`mdF%ZN%58&IwUF4#B37&PM)|cR1tg!9yPI3dMVu`GO#FDi={{T)rnMF7CHC|jt4Xe_107Y5`8fIc~p!h2k&(7VuM$w6N-rEri+<0Hx7J6xZ"
    b"t@fFkglcniuY!8!p1UNOE+NAy0jkp`RaFXNO-OK@uqc~mET;9pT60??ogT%e40W8<%}!UFk|=A;AgUuc;I<P-YD{6i=~wmksN}tlIirgC=U^=C"
    b"p<zeXE#NMr*Bobf1`npk{Ae~?ya~l#z`LnRNB3PL&af=&B494eWYpTsjP(Stg$TM7UFuxL?e}YWdHnTK_4fyVWdh71;99+a$#0vobd-0^j&5xA"
    b"zjeRIOuuc3?%D0AR}7%nUA;C-1pcknt^+YFW;)F#r3GR{wmM!qH%q$Swn?3Rew5xs&t_}`(=OE|Ckn)lJ!~ER##8R9JN*2s-v0D*EUWaLt(4Un"
    b"4r5R2vvRkH_a8D<y+-`jvz;Ib2%0YG@&Ku7;tDe+DTDN4wo|+RM!CbH-xf5icN=~{tA1q@bc!ICQ5{yCu1z{C*4X~k9;F1;z@8G;h)LcKJveqh"
    b"LyD=}XX-%;!wT1*>a=u4dKAub56igrbhS5u{!eX}Ym~B(hAhD5By^St!-q!F>SVc5^QSDYyZrS!rBo}VJ8RH-t>pMKE2>&Y<a9f$HIfKBz#Ftk"
    b"Eb~k_J-~hvRB%g6kLG9hTzi5#<p0~I<wq@?@+8i70!o1%9cc@x6hptZM&G8$9r5~Z@pzvcYHJ(M=O4twPVfHZiV_vQkh25)z^QNT1b~n#x*9)s"
    b"GAzxu@JJBY;jv{0FE(!=QnXj`OD(?zuR5egHNe4;wvBJrZ0XF1?UH<UMDTXv<)C4_*I<^+ZmClI#NFengDT=Q<8%DtuY|`=*DbKUhm=ZIx4G)s"
    b"CKzVKeprAp6uo9~IZzA%>;$BveX~^{j`9hbSO@o42Bc$j>`4RW+R{Q8AaUbM0e{Xy!c0bL3RAe~DL<!!6lB%6;`NWQ#a3?*$J$nqrV0F0Sd31j"
    b"YV)Fdqae*!8?=1{-8)(p(f{dMxBXeY6)eT@$L(HJmrYr9weV+k0yPYHx1ZJQ3=NI{uWqWPPgNwGYJ;;2?3BHg*ku9@F+b|t-z2T+@G5{%#nTcm"
    b"+ix@>&Y|nbs=Kr9_G%lBv$M4F*<;viX9@&sU;U{jO(s=C$1y7uxXW>&bJdjWT<!U7J_t&FwP%~%eRrZl&!il|2V<kI6oH1$7rzorC!$TXVjYKK"
    b"6=g|myK`qin*&D5xMzMa2c-c^T#YCshZ@?~@3bsh)+n^Nvu>~I9NNWFN3+DfuRhcWaO9wbrcFPz4b1hpsxY{=*?`Kufaz@6)qzi@S!ji7)Ld)x"
    b"c56EJ?7?e@N(deG|I@%eI(zu4C@b$@@!in`cH&Wr&1|m`hycLX@Ti*}boB1DAe=pb>kli2AHitTllNE0TG4ZSb(5gkXQo)mLmjNi8G79n@vxR2"
    b"74ILdG546@_5i>Y5Y}2BKaDdAY08$eKr~Yb(vxOYlcBp+r~D?A7uUB=Rhyf|qRr@RzAMV={K33dUEHVBaelQ6HQ=;En6!itdrPgC4GJh#v7a5X"
    b"J4>rxvlBwj0#5o=$Fo;_T^Be;{z~I~4UHLp+KIZpJjJ+pxPlNSR*~ia1Ae8&)p@%#rca4nTfe{$#*Dd-nOUoNT8DE_MBNn<9rkzp@%&z6B+r_y"
    b"URqC_|HjsBid)VCMd+->4B}^&16daVXR_`ZXR4uBxkehOAdkPv(I}#KdwnIyqnVg@FnW!~Xj-m)J7=|MR~@0wrej{xSq>1L>s2A=*)wrFAuOZS"
    b"`Lbay6xgdF!UO-=T2el2b?lUVoz?P#^c3OWj)O!dR~cIEH$sa#Cr>^2Zb5i%Sq<a?C>w~Wo6=AVZF8$fTSz1RZkJA5eh<*7i4jMub#0)lj>Vn%"
    b"J9=k$aIN!;euzi-LuNQ3D=W&m)o!()GidaDX%$EA=neNN|EnV-*C{xOG#9DAc+gWmqyu)3C?E!Xn{w2o;%ieDXqKDIHI`mLiP~NP6h+Q-wr<B6"
    b"R!P5|FVv$}=qqEeVq1e>>$-?h$&BmV-0@LB*g`-xkzZWZp0*1#D`ons`g1^xqB|S#R$AE`i@LjW8ay%mJe|<H<D9F6t!7m%b)!7rM<+AOzQBL8"
    b"PK(XCa66992)?Q;Z&T%WS9|DyD$hv|;^^G3Q5EUeK{njyTFdjblMvxtu{_pxk^#bEx3Rgyk%Dq`oM81~tDe5(DR&1gjgk^D9eb%p+@<)*5ixlU"
    b"3d`6Kn<l~qz=`_v3vj-x`=VakN}xTKtcmA7?*7$TPjS*OLnqKm#P%tA&EW@!`L5QPX#gL`wWnpEbv_-T$>!DQ`D6XRb3#IYRp7Ao7|xsyM0Hqq"
    b"`Zyc7mYnC`oYjTg#W-Ocdvtddw9LkS#5Z3(yPopCRNPzz%<cHBVXm!`;tHBfBpL0l>Rp{R6F4g8qaUCrgDaV3th@7PGH(bwq4Bw^Le%zSlao;O"
    b"kZzu;TuIzea{!<;y<BSl)nxH4N7j!2I<^Hbr<e9qhTyf=8;8hYdr*2x_uOd0Q}Lq?y~1jbyqJhdPsdokZR=H($ZZDI?$_y^*>K#xY2B-KQVHff"
    b"A6wq@)jXx72258LCVDBi!nuoUF>S5;V<&yHRIM+%U3h7_<Dv6Dz1P;R+?&@ehcX8Vw~9lSh9wT%Pri@yeRi0=$ptTuqHV!YEJQOLs+Bi{%L^vn"
    b"K*KEWxEuN_<8{;64d(=mc67K>q7#V+WmFqaw(eb%Hlqt0(G3Ph-7NFdB;KQ=b9nn1AKJ{Awxp(Qzxw*tC0}!qV4ZDxk4C6C>KzB~ueys47H_L{"
    b"Yw&&@1q*<GpFQtL;Qx2)5b+1T&#D@i?^l)NUEMV#(F6KQ!hTClxy_pYsvIDBB2TbX_~2}crJCBTtLxqI21fJlIjDR+s=j)f_aG&;DPb-T$*v{B"
    b"1GSD`+5$YI5^20jz#kN@lhIk+BY>>RS?htwlJ=^HcQWV33J!B)V~uhxzA^vlC$g0OOaaeo$<K0|eE~hhx7oKxeYo`Eie)kPxa+?#&d#Le9=qw3"
    b"UcH$&kUU)v6P{OxCG*EKrts+0RkLT7gX^p>2$rR6=aXvJarbUl3W<j;^Y2;p^;ebVY|--WK(qVqz(je)A?2iVz;041wPB`HevZEW4)W33=s>AD"
    b"NCNa8Z>T)Z{V1!x0I+s43_-s>`Y1};h0cF>Y*X?2>YufvL1Hmml)p;{j<27fP)AXpz>%ibV+4So5;D7qMIHokdtOOH3dq&=j+O4OnBewj=3@4l"
    b"b296;Pk{2YZvoTnw9&aG#9UG^B^C7=6^I~uF0xP@fVyM9bqrhRWQ;$gYF){kagg`0Lrp@yI%xbUEgPBY*>3ubFg39qA*)7Y9h&!jo5uR??eJ_D"
    b"?0Riz&t09yu7qFPv0$~g@-^*({3-(u$AEi#E1=Yt&Hsmo8HA@3`&N)<ah+cclubEWWrTDN*uT0MF1+L}A<6`)WdGKo(C=L<-lR8Xke>Ar0?rX_"
    b"w)%SR-4~kgwySPIy-EVW;W!#cs>O8#?m-c#06Yks-l`viA&1=Lv14iCO$CAW+&%wjYsxohelkeOSZJ)u7u1BrM2z<9eSPim1vuMB1>K!`-zlP-"
    b"C^t*Y9RE$UJ^wr=KyYY1n*eZkv^;0EANBzcxAJ}v#E85h|7X<(UDvo$>P$Ww9l>jo-q^GHj@nc|Yg>@6%BJio9d0i~g^b6xDvl9ctJXqZXdZIz"
    b"nIcM-tXR@8A*`Z3He}{8Yr$*}eK^6nyIxE|EllGs$~&J$bM*x|nO5`jPjiq41$6h;2%f3%zg68f2K~3YIpge5xMIwGu}~ruXz0Sl@!M0b8Fd}O"
    b"kB+wAPAr-T9hON-WYFlp8l;@t(p>v*&xgdkCZWb{(uyl`PD0=<5tK1z8nt^ES0_fEon+3|V1DgPQXD)_nU)=J@DzW!+M2c@31;t}!?jK5AX0d2"
    b"^$QLSLtqbq;n})AM4wA3?w79ZeC^4xYQy=ZOkUOW?X0fC0Eyn)a%?og@5!w)a!j54#NJT_vaA#@<k`x`7suo);(^t#BV9W;o~>J>0M2x9=$B1~"
    b"1vUL=TCy3yx*aF-J2<l=l=pl$Tn}D`5B#m%piTs?M=+jtVgEf_@z|v9=j|B5Q9u<1kb10O`RZsP4Wy^$aFy*>08!P%wY8O|UX0e=S6xY9qxYWp"
    b"e%HWXi||^b?Fc&h4xH8*5|Xz1xpV~djUVU|i>QPM7En#~s#iZ*eLa7K4lxoKa{O@f)s-g^!imXq@0=>%)7dyVqIpPS#LzK+XFXv^<a9YPtZJ#m"
    b"Ug2%abCs%YPL3W*+dVaM<awYJrp#pYdu<x=1ZF!{>(k@()l=95&W_I6t(1^TQ8Ud#`}Q!ReVx_i8SZd)6y~>!yCy<}zbrJXuHaoE+<QJ6{H0)k"
    b"tyrwo_Yr1kYFMf8SG^hAz(!b_70Go(ly2;QZ(Bd{E~5agW9=N%(R^$H;w+4sJq4@O&#H<CY+dhR5kIF&8T0>oSYZBCh#)YMt1^$(vFni4mg?r&"
    b"iiTf#le8S1oOM?<21sTrR4>-Q>UjJsq^^VZ=lI_tL-m$y7ibfoRBL*x9sHuzg|p$8+pemPaFrZP_Xr89Dc_$x``E2so-K8d{PxU;CGoE3hZzqA"
    b">d(%FGkc<wKUXvGO_REyYiQ~nZ~T>qgSRA8<22IViQ5Eq=*USQ2@QG~Pc`110)JJPMVNp!dCz(>%}pXW>Q`FxeIP}1Rd#&fQKwiZ0A5Ec7h^Eb"
    b"Ho_{fy;<oxu<e}f&E6?lqbOU=g<A>YI1-m&>l4{Rr0pEmhP5(6-)9Ji4%d+lGL@eTvnY=`ACi`^AyEafx__(vw{rD6?Ilin<_&f-N5}Sp_Hm7V"
    b";4v234<$v548A-vh5M<KG>^lN+9C1n=esI|$ckY2y4#DjKE<%FSIsTyuPm}W;L>p0KE}hf*gEF{ePXdrd@J7q+lwe3=ZDWHeZ_9%YB}0*>^#u3"
    b"y`QIWcI_X|J<rng@J^sYyy}xQ{&mm$yCBbE^KM>aBec%#tm#f!+slpWciO<^sWP}hX)nsY%5oTc+DDEHfZ(8sSj}5H#udr8jvqDidON$TOuKBX"
    b"%>tmbx|$IGb5Xc#qn2Yj>nv@5e5RhwsKxRG*6Y~(jKREkiOER6j)U9dF|4qoBQAP#w72!^ktpks<PhJZb>;Ew18dlCRl}E`JzkOLx*p6`$yO}}"
    b"30<>&60EsVpKOdIsl54e`Cl~<SNi~Gm7d&497M()tZRb>4F`@+5=G2}_uh;usY=RBh<tAAD~#o!8+$VK(?&wsdtWzC%_%%{0eaGQTGjnAO9HOD"
    b"*{s?p7394={MqE%NbTEDt-dvY=}bqIH$#-L+1S6pS<a3qJh$_rO+yFsR_;k*fEKS9#e9^Nx(w3vJ<hB+hA(d#PQZbH(P1qm6Fx^FmTl#UOL@M3"
    b"vepC{z{S_3=BiO4NlY;m?(5V<=p`lO-)4aAYEaagcHV75-<mZZ$8A$s2^L0!Of9l++bLdKhQ94~+dGC3&CO*L@C?kwo<<jTej?JD*~rBa4*oQ%"
    b"SwV0NU#pR$a09g;JIAb5DZ2W9#%dZ!lb^!BI_uDM)TH#I>c@JzTF_&N!fV@L?wF&xSgGH!sYhjos6G~`)CS1K$GhWBXLsfJ_V6F}`hWS`mfddV"
    b"B=e>1DVH#MLx*3w8HQ7*{D@e5b`;Uk?y_0(kNTDem9~CP4>PGa7H)z9DB-D6&qBUxZ+zD)h+D`qj(7X(w{cq=K2*@_uDp~3rZKJ8o?|s@09zV4"
    b"1VnL5u5FIpac%?eR#!$&wt@M-p6)D3lH>@I=vDFpMdbT(|BJyNYcys)W`IUlWk$H0=_10yJSI}=FWZh<Vy1~&W&wBCY!>hVF5u3m!8R<1@ydzJ"
    b"4fSh2i}zY66c;MjT;?e88XDm53tIyE!g_*dPbB<pA>Ks&kDrh7+i>_a2izl*^4h?$-Pu(v?GDf6gc_pu*lRwr0Uod{^zvCCsTp3d1}%}cYmq51"
    b"`QVb&bj1a9J9<){Gz)+q*~3vk>~wQv9rrIo8da{S*&Z220m+;I8v)mjjQx|WMKF7~8On*R$TqmC(8u6lYVyqB<?L}RjQ+w=APb3nwQBx4DSJDT"
    b"iH+Nq<hy(T(==t`_mitg`R)yz_BLnNto_zAwsWoAdnIpppCKZysdpdhfo2mxC3mST_t0&K50^x+sF{4U-;d5*eX%T!SH+YD>%eGz!LKC&mK4e^"
    b"c@?3XBJW6_X)xc%rV*r!EL<2y;_bUjmg}XVh3FKx-(*2*gI)q!i@O1qNn#<+5ohmGNH_p^Q}di{CArDDmRoZ%<3G|Mm&|VaaDhoUj2;+GiFjxR"
    b"PL@t<jPGUQe0}!OY1>+-phkC64*>P=&tQMFwc3mKHza-08!TZ<G&yxWu7AoN6*8J5_Ds#n=o2lG&Qi^Yq3aQ2^*$W{Wrba9(Tzgwe6WU+&XJ?Y"
    b"^r(Bf({%ue4U_Re1w&>7*<D7bc6@t(h{M%*krb=QT$-^sgeO?R@K@Z2tc2m)kocA$C#`c;6w_EiLG4la*39`H3u6WgC?ihdIK3NiweGxGbM=m8"
    b"DQjWTEJPo&^6tvBH*E8FP?2ysMji8_bFbno)F=3G(%o8bUT(RJod51p|C09odqRa~#_+A3WNOa%qu|Qo7IJ_*1i5<zBf__>u!Cwb?FVqCfP)u)"
    b")ssXgtF#oO@SRqNPWo+3m+}PwuX&#66(hU6!4zU)$p4w42^M(Q3PKZmJk_JsXF(sOod2uU_0;c^bbz0F=Yos#%|!WTw#gmwusF!l>V#4vR^=dT"
    b"Pz5d^C9$~_{E^sWPV116VAsHa-Mc4YD)}Sn&dm(nMh;2uNXKGEUt-9N$haXvz&xl%*X)C);xWGppTF(-fHz7ZMGk>}-s9xw`x@7+K9aS3D;v4c"
    b"Esk(iy(8L@kf+7SnaMyHB_Tuf&7&Yqk}Dxs*`!~}&u#K>Uw-ee?Kp-pkfib+-RmMb!yNpXX?n27w`jP3xrzz&u%#|T!MIrY_I(ES=Jw~m^$^x}"
    b"x&tiNh9OU~z1HYtMI2)u>JyFEcI>-o)cQ{ZVImZnR|oawJ@Xw0_rpz9h9=iIEt8{CP#+Bx71C9G6J}_woxh4fd>eT6TN(Dr!YZ@dTrs^Qge+ZZ"
    b"ILAg_bF7{v<r(WDt_YPsMs)tFvJLG22H3h*NBmhoa4F6T%Q__5ouzXORWq`K9YY&O;w9B7dC)my`hul%KO2D#c~2Q#Ak+j~f2YIa)_<Da5_AE}"
    b"TF;!tjvL_We;u6pLOB|XZI~BEFh)bVQcBlpuX$s$+eDgK8&?YpnxXsmpVqigYYq((vIK6FYfIO)PS9sHJapgQ7PKemM<ZpSe_SMt_GT?ab|`VS"
    b"i3SdL8s_hid8%=3CspkoIXHyeIA#%mS&5d$b7sY3CjeQd)3MjJobV9bJxfcUzs>V|)m@uFrcCoFtwkJVOfk2$Cg?M&zBT7}h2J%(dx>S~kzQFh"
    b"NKH!060YeQ_>bT#xto^UFv5hMIJfgf=Z{jd!ww4scdM+WxT%qbZFt}R_f{VC4Nb0J)#i+*zn@3hL^Z9y!zWa{h`V1qXh-#IIAI3``e&4%na=BT"
    b"8}ohl4_DbT5g>lN0W)3=Q5q-ZblUSl&>b%K(6gR&m^<LX?%Vt`?XX1c*H4W}ovk%qy18FNK*V1%awuovzehfK(?hMR<%Lo&@i77>#YQ%WtI4C!"
    b"0G#A13+XFx4l^m%n(dd0>PzgO5IW<J^|hnYZzV)q78$GlLX#9(87WFk889EYhClsn{^98RseYa5D$(o~=H>4I#F3#m#k3O!i9icS6r6FY?9gt{"
    b"sKsD;^8N2A!tE0Nx-PA*s+h9ueaHMYZ=A48RRBYV*~~t)b`!)F41HjJO=?)8%n}nRp(n+N@$VPPMn-y>Bw8hiRoR~|R#RCEC`w!bKxZriZMM9l"
    b"Rf5+l-75m^SjX32bi8$jInfmX|E*45tsl%l%f`dt=rG|};IvrOr5p!LRf$K*5oRFatrps~52WP#3zl&jT&48nbZ~bkOf*-Ev9b=s&#}daWTPyI"
    b"5N6~adk8fo*;cSwB9ym|cvIU{DaoJX=mqpXI(x`(sU<UdtTpq6DQ=lhi!Qc8!N}3i=F`oCA1sgnTDq=8Q_waUnRqiQJJyf8rIb3DZs>V}-@jp3"
    b"XR-j4Xj5SBvrR;uR+L1}3Rc<JszJb_F61NvUgJJq<F6pEx05XNU@s1&eeF8D<+aG`wByOG_@D?WG8vEznV@Tj(F3))?cOQ=i|J<f=h7YESA27l"
    b"tD+)E;{JqjdE@A&m$4_^6EcR~ZTGU%`8@wM$6Sp~DPXrKnc?3_A)3aAcRYDl`3<d=4Lu*1``vaG%9GcD?13l^<X}fgCFZAoG9h7R@)N7L!zEyu"
    b"QI+iXIUH2BiuakCnv(3?#(oFmS$5FY+CdC~#G$`P!l+i~7)stOAd`!_$9;4_6{lXD>q)jq;72QZls{$?zm0VQa{}SmkHr)IPLe07TjTnzFb+_#"
    b"BVUiWRPIu6LV5;1Y|-UOLa%_#`BNxnvsvAVEiaFOB8E~gw|Qt1@f6mvMExTJFBs<tFrXsM5Bf~3ha7Q_GN(ClbQ$f}WUX@pg3DV5Lqc=Tj0(co"
    b"m)Tq<c~-kZ9)R=j|9Yu{BKriEJk#y_WJN#KOW!-=7Uy3c7WE?EHoicit;tA6onzKEJYBcrn)J7xj42b|s-5YfK6S?0`yI0#)$Hy60atyhyF5$$"
    b"#P9EjziI;bXI!TeOl`**p{e?X@lh33qO!X~@*0(qMT1)`>-D340Z&Ryq+IaT=3jgq&eV^N<coHq(E1~1{G>*@cnM;2){r`0nc|N;)d&7ht`Y;k"
    b")Im!#Kkd6qA&Co&S24*GP*4YU{x?Rwi?3crA9GxVRez0>3>gjl9uV~3NJf+BSngKm6`3a0Nj>AB*~2r4rhjGw9qFp!qRpGJ5@nfjB##TRpMJwU"
    b"lhxTi+dFdv(RU)^sm+1Q60IJhwSXg_A7#rUDxa&!1PJ>lYOKoG7n{$PYST}77gI}#`xm&ofc2RMgbBtJ|ISl6Y_d4PdrW*|N|JN;7%q5YEpsRR"
    b"C>hS)6q5nvPbgx+9)C_pb;Kls#@d>;cS#uBt)#^+kmt{~JQf^8D`Le;W%Ysr46L90bxD;1b^RTj?}Uy$mhp+pf`@bD>dV(MUTj?!mt9%J8%xKK"
    b"zoFdheB%LX2OhJyVfksl=N||nUn)o4ItuN=$~Ba9^C++;@4EfF6h*Iz>*kD3v=m0a<>J_BQXT0_BDqAYdtQ|ih5GbNNhiE~p{5+~7S$>Kc$LCy"
    b"u5%4FP!d96<;ykfbRGTVc#7@w4NA6ERCDpbyu6yYv+x;6y6<5#o*=lnhNi4%K*!uw+SWB|U5Ha63g~y<q}fz+<Wg3oH(%eTKm;j0h8P6m>&uQv"
    b"?r?tVTexPt{mYZ}LzgIa__V`Z3-a<=_vCuCjr@+5S7LQgJDXaTh=74@0Zzwp#Q54KAH0Mc#@B<6K@iSP3|^OT6wxQR`}?;Q?Psp#x;_%erP66;"
    b"EX$aUfL6>3%~JCT)G8hPAo?jX<4oB-VVqOE3re}ns9QORfu9pQ0-9KsC=N6KbR!J%^N5deR-6LLUgLv+MgMAmEQzx$tTaM~v>GnudxjXP3UxsT"
    b"vnik98$n3>8wqNH(Ke2`w<?OzX`-ZVJDEL(A7q2B`<{e)1!2k#1f6SON?Q;39q;;*ctEfGPt$bxc>geCqjZ9<5HRWH6mv|nS4mlKQk9!;NeUSH"
    b"2@0;HbQmybJ{x>%q@&F8t9PE%o~Ei)?#2@7i4zmrO8rewb4|SWn%L-Vtv@+t9tE+)`1u1wQxLEdT`8C?o+4WkSOM=7goF%5$(F?U3cceQqG9nD"
    b")`hZky218HO7t6>y$m)d5+4_HBhM}l;jkg%*O+s$p5?^Q&Lt7j;zb;>15@$o2AZUkCV%hFV-c~Y?qc;a7Bl>?_9p<`f3O4dzYvxpeFq*awW80)"
    b"Jj|h(?405p&Q96s0~XMbzD0alaT?$UG?ZpyedvToL=b17&NFkIn}nuZ%pwJO3<`zIn%wSj``$lh%M|#K9aq=7z!$l+4=hAxFw<&)yW0jtG_I2B"
    b"pDp4upntEHj9VJRwOZ7S1|o<ys+A2vZ-v_Mi+_KS8-;E2d}nXso^HltY@|y5?zkuFqfmzuM6cokCJP02`W=pi7roKaK$KOzg}iNzob9g8e6<SM"
    b"2)V4BX|b%;4?(DGK7Qc>l1QHKzf{QM7K6Dq`){^j{M$vkVKggwj}R29>8o8Z`^>n_WmW_s(!?zE5$Bw`l(B?V$}X?ip6ZNQ4<i-6)nbA4zGzwO"
    b"5DL@lnb^;FA2Z}qN&yF^`x{f?S4frk>mdJ|m!x^;_gK_WGvfU9WCG)*QSnijVpkdKnU4vbkwE1H@KlMIG9+6|Tm!T1>TMpv!Lq;myid4GV#8E7"
    b"D$N0c{t`RS+&`}6C$vm(0^jWGU`XTiJ?T2<l)<2ccQj1lo931UPYBAm+ZFA+&CV!$z}NR`f$tbQ!WnoYmeEQ=-+C>>)BbKFvm@pAMH{ZfeyVaI"
    b"+H6La>CU!o5-3_+4S=$VCgGF@_37u$C*jWBTBKPmb4LD57_09Xw2g`1c&jhUlEcz0WUUcH)^0gFo+Z-)EJ2(|%TYIo^MR0fA8j~Z^ILq2y51<g"
    b"Mfp{t^)f+1MyXyWwDE2&aJ!R6aI{A3LRS99N*1d=0*3^J(OEV<Dp2#-O)|Gpx?PdTxCy(_PANFfrY5K}N8^87&NUDz8Fu~Mp7SnS8`52dB~xgA"
    b"oA1Ygr;$ZBy^W8afN)r}5N}I{*P_9_UFSp+0~^tJS-IXZlg(41+<fIv4T>%~YupR;;_>wqoieVEsf*2dm2qSNt-{Haj%_aZ$p|Woli{X&t2o7b"
    b"+!~9S(=j5TGZWF>(y~-;-x=SWi_UAh4iReR6~<0PH73<(3D{o=lb@Taqgs?phe#a%K-AJ7TIF{pfEwFVGduh-16ruGqUP{SysuCDN;2<z+*s*9"
    b"_;Y_o*h>%QoG>k8STcUH7+Ork-JAU0v1%7(a`3cYifFBnxkl3Cr`}x*CP{pJITqr79nLZK&tmg7iIgRqCcD8fQEj<StB>aL-eCT6BVUFL&2Agg"
    b"5rx!<<hbd6fuOLKHUMg)y3`&fpWX9HV>CY;tDa{=9sed#bc=gwHPgSyJSq_KqTuxDo$0BstiBu-MK6U%-f6mY;X^Z14<3l1%UjCHVli-p0eS;3"
    b"aGEFQyX{8z$&u&VJxdXEy3&-0bvI)9{>-b48^ujzvAx}Ke|B}X_MNv6H}FWWYzIwih3kemZ0pq$%}&Fnm{-oE5VwOfLfr2;v`+K8jHufhE2O6O"
    b"ISR-PD7m#AY5bJxfJXi+q19q5v4gLJv^N5YDd07STI%)I2ldpf<`3}Nzqe3@>Fy+Q-DLt^8Ay!`NyeVZr_O{3%lsD@3U+%u$!yZsF(4XK>55>~"
    b"wzsj_-z2sKL_f$VygON(O#w`u#6O-fR&qTyu}mJI(jJW4qH7F*9o@Z6GT*&m=X*v;^cp@QCS4p?rf(9Pt@I2rb_ApvCf1BM+0ziY{HTOM?Q-`r"
    b"*i+RkrJK^*(xRUgvR(!g-m0GOO;-04|6chOuI8-9UKh!AU6*DdH*u_NpPR2*)Xz%{aZjG6YY%Ak2^jGXK>$d7|C#DWW{kgdWDb?z_Iy?LSp{d3"
    b"au++-?IabD@aJwJa1}-1!3)!1lSm9tb_Q7UC)HML^$5R2IiJn7C*|(2FzM)7Cs3#T2n%WQG$m(4a?wjYQ|7&?8Qa~1J74=;80Rxm_!Q0YaPG++"
    b"3W6ZgQ~lSP_3T(NQU<*H?Skkij53^Q;DHm-zP4xJpf8Eu>B!wNJQoVfyK%Oi%RUQ&9lr_<T}7FZDkt_G3VDg&xX)Xl$=!1iAq5^%=$or7E@w{Q"
    b"wmdFESJ;YNMB>s;A02pwumfx`!6Y2dw&L(F0S8FpJrlBDTOsQad(3l;LaRxX!wvC(ahA61RA_%bGMC@f7y4i&JyE1?+H9PK^=KsfCuttI>Ka<+"
    b"?&ez(;k?BHYlO~{H@42CBfH=+^}3Jc`wPFPgi>nqjjs}9Rrdr>h64;71XIVvPp!e=BY(JwjSUQru40JkIS615&vIxxmRi<@+;Q&q`d|8b8xhhV"
    b"Ln>X?@eBxYr|DcQn2K{d3t^QDi+d4#P1E*-tp6SeCgA8(BzTx5ci5U5famXx-wZwRSH4Sm-QRyGIm2)Ir|mJKwR+exf|_L|+i?$Q@c?{q<5Rnz"
    b"0zz-AvdU0RrcFZ=bJ|5crCl3m+Z#Q(4mnAw_azP*;fHom<Fm)1p;=>bcp?c{hf*{60qDcla-C4_`F2}Od$xZ@FK|k}#C@(nz}vNFilHkDR55{j"
    b"q?NBorVHbzL)m!m*!l_lhff67Vi(aGPUTS1G6|_<JeHV<J<562dfw3oAvVJ+nGEl*UU}!}BkxmG<fDT{1G@q*kzBc3_q>&@vEIqv{=cxMSS?to"
    b"RQt1wZ^=jthU3tFVu0Oye1{1Lu%s<EZkxVW)YQ^c^d%LnQu`h%Ly_cxjh@fu{8}1+=J%Q=^Lw>=q*~9omi#-61i3T5f8m`*(QJ6L?)-|aBb@g2"
    b"=HuP66_ieqr;Uqr$D4v(S3fbkt-*N`d7B$8D!F&dxJ4HC8i@4U*h1OnY1~Nd)R`I+1%tzSCuM>yy{13V!4m9S+ooWRERh;$qU5$Ps8Op4|HxG*"
    b"c+N1@|27-61GATmrwYJJeY6%a-2h(2Cr<1c;-QhwZ1KrlXc5yS;F+8OH`cL{B|NqZcbt=BE)rzY0yzb*tQgHltdh<IqJLE{rE!$S`F)yF9y*I?"
    b"{Jh~-<|;9L;N{(UXUJWCEIHByHP}M+a>jK&2f38<=FCc|cikJM!1qbLyJD0E`eX;ncVkT`(1r=fq(W}6oa{TP2KCJjNYnJgG}*F|*WXe2I@{^M"
    b"F5L5;S*k;vU}<Gb2|(?24r<d^rpF#PS3CtuE<))#QF>zavg<YOBG(}-KqK^a$I)wYPUyZ3(HZzgwo79Lg2i*@ZEjQ54`HvVZq&whW^Vy$cP#gR"
    b"u}u1Y;!6r&b>n0rG2<+}%pN$jV9+NYO|ULsU5@<(-L{j-%%1w&l1pM5Skd+Aby%YAU^rWcP~OUF&pm#$)VMn~zqciHmzz=UtwlEamg$w+f7^%H"
    b"uShhl{mZgUWO0RL_N@5L&%Y$Kyv=HUFuZqkiP<n#rS}mS0Mtdm)RVC0?eKBP22!N@cx$}aDr^}2)Ws$7Rr44co>C~g^J4v#fNZXMPsR%yCX?M>"
    b"fpOZZDiVDpDpUBGytrEhJuQd9WHuw4pu6#vP!gRcr0lwfaun%$;Cj9Z*6EGz$;(~*4u8biyvN_iH~>f_oB!xr7FV(fgLV;WzOjSOoCM5em~O+z"
    b"S_@}m6Fq$Mlom3#LF@w|I>{+t{o)xFZex4XcgC+hfp!j7{LTX3+nF74E6MzT!U>%z{xYpFPd&^rr0;5bKQ*X}3+y~1O0`LT%e%TKrN`0uG+QDA"
    b">s=K9?g3WjOTzt|WHvwi7!7GulL;%&hFkVd5Vf0^Zz4@0Ev7nQZ`88X4D(57xe$AEjy5J~8L^e#6k`PTc`vbQAN)OBB*hA^J{w_BjSgO*zOMBi"
    b"lMU#i-zKx#eKaFY&q)Wz*E>3n(F@Gzw@fz>spjivg^CN>w7g_I<F)TR<ZYk|(Lvnps*5$rO4UtC7VF(sU5W@haxvrc|D}Buvi6%XlK_?d%Yyzr"
    b"reGjosK3QJ-B~e<Nv*z;YI#~mpcL?mZ;7>Hh6|Lp-|m<`Bn@avt}u+(?`V3ylL1rtU8d`|x+<+p$wTXN<*h1dJK;nyF#Cg@#p^cRNRgSrz*=e#"
    b"`Oi+c{IX-MY8SFp({KI#B0=661S#d6+?L69c_*R>!bw8=tmIsrcjz{7R}OVw&=dH!g0Ivqv403(Ut{Dn@K$Xj26&4vvta`I?Ad;i54+oJVH)WI"
    b"<h(Q*M_@V$raXa=PgX5&OQw{%(Gj+;1LLE}n2F4uD1#50m8$+MvN1XBk0srLf{>n_lfIGHxp=}QEv^ZL6bchg%T+SxKPsptW%p$)=f=@iG>={O"
    b"98JYtF#x!9CMd}+=N^ErFPqDsj?wdOw_CaWPm4nh+VS?!OrQ)SQkdEAf);I|cZ<3aqrOgs$7uK+-qcZ+#dlE<vNJG<^F9&rBT1vRb8xoF*}Nb^"
    b"yiL-x6}d&0VqCSmwr234MUUu5o+9u5GG0;!POfZV{c-g)OEt=7^HSz@;|MFY`o1SKZ6WDB%Xi#>&KeeKg5IM5q4N)Loy?WdNN42cWKBrBOA+>F"
    b"%^q+(XT%R?LAz&g4w?Pec&PS@*~?6Prym|keh!~|6xQC#3ddu7N4gHftZNec)Wvwu;8GMgf(^So^)uz;#G5{o{VaDv+Or9i{3)w=bOuMAf!TT`"
    b"FatP!l$Sl~Hpd1Quz;eDkTf(zv${A6M=x0;<N1>k>6!!*sd7C}<!r@c&Fo~V_dQqaQqPg@cLwNMd6E`yYhf&+>cv|De?qJ7J)!^k9f*Gqh6}Wn"
    b"7oNX3vcbV@c@N+%Tm;W=3xdwba@|774XpxDvV<*VW2d$xR=Zk??WOtA!P|l^(hTbS`1<dFILs2#4m-W2^HM38;ij^b=Dp|r@Hl4-eV+*pd)gfG"
    b"8OJD~r()AGmdN-xZd!03nhLhAzrxEE=IZdgdJuKTZ^3`0em|e%mteoOTQprI%oz}F(aw`uIBG^2eosl-`e0bZQLrhnb-~hlC0iACa;3fDISIF~"
    b"57WNABcZp3;wK>_^1xc8@;`UWaVL|GmvgWdRlt+=R~R^z>03ra9J=TvWB;(+v9Nc}dTtl@fbE6hrxW(<>O0v-#%X<Y8}Ror4p}#GiHvt6K?XZd"
    b"@=ys2%2R-1H@scb?ddd=e8Ni?TDp`|{RcX+)_`6{j(*UZUZ0uafhYNxt4}vzvTY;&4n3a>wqE+s^M1|0F_@;zIu)*SiHd^Mjb~yzZ5=pew#R5S"
    b"c)OTq3WD}_uwpB?GcXk;U&wA*nu59`{ywE(8G$xCv&@i&*2!Oh)$VH3&Y>)VAkdW<SL`Y2Xx}01j6?Yc$1-UDYYm+}F#5vxAIE}x21jYE`O+%t"
    b"5Mn7?38{ifxSum<NZ^$3Z>_m>kp-s{;=~uLk7K@jBL4pJ)E3%W3)(GbSS|cfGN#XOUR=cv1r83+D`hWYnRR@lj6AYM4;=naT3)f*<zUpOnhe^1"
    b"J>`Uu6#tbdFJ`T@vF}-gGuW@RROg-tTfTT%&X;px^~p^cUvycA+yt;zU6h8VSP>C$AG3wCl@ze1%XNw=&5r00CVlMQ+FY8T;}>lPg)8=Jq!U`%"
    b"kkUlS9!$;0)jnhmAf>v#C$Pxce5+2kXWxl;M|f=pGhCeTc*gSV=6sdOp|+qbuq^qgsEVa=rR|9{jwmq;Dv{URC!~r`1sSaX=h^~(F~;ZJiHTEP"
    b"{$Z4#g%7P$I_Qgv{Hk1L2X#pMX^Z6Dw}M#}Q{1Qvp$L_ldDk<P_}W&J-qvdw_RRE*2tBw@&Sb@ip=@(k_#a}>dy=7bW4s^&_7)`|MD^Py;VH&("
    b"Edkc4Xd`otQwz?_;O0yh`Op04;Uy=@N1gL~n6Pya>oQ#=@=DI=ZaCO$>(<>>akm7OfdP>9(mIE8`3t#pp2cj1_bt|YFO+e7k_IKztjQQ)Tm-n^"
    b"1GJutSh*<7gh~&{DHX#xfg{d|TciIM60QTam9q*<`m+eNx1_KkMkW7;(AdjQw8mRvLEA|$y^6`rT#d^!8f2gw6?><eG%*jvQcfyG9yDrtV$;9L"
    b"UXxEL`o)(}@^%G&t<PF=;LooEu*a81%Cyb}lJZspNlMntIP26663H_q8WOr!2|J1q7?{Ndsln7>zmt5vrFRqsw4t{iXqPLX>5atgTek+@8lBxC"
    b"^D;)0B-6t~ys?aL=`HWT>r06`M!K6$m(~N=^6Yl!CtBV9NA$;*)gYKLBK%{ViV~O&#0#o&FQv@7J6UzkZ=R_m!NL)EWlf+v%JK%nX5H`TrcIuy"
    b"r3}tIfnK^J6MESzy^u7MV6xO|HPJ!Y_ad0AC7M)|)_^XNOD8w5F~MIdhu186De4Hj=v;<%uoO9e#NpGF;Jf_EdD@pmxj$D2feW##zDCQSY<-gY"
    b"`$YotlV}l~T(moiX8XV_Q&&#|XdmqZtja#TrmBZbBSQS(|4NoQVuf7AEq_1a6#^Gw04DXxPy_FjLE~&^X}HosM}eX3ZlU-L8cPee_u4QSeNT4d"
    b">f$CE8tqBw@Cd*KPJ0M$nZ{hi4)*)^-z`B=KJ_+`s=X&3mexLLE8d7(^_P^ktvLbG32e=|J97>0i3hCOY~AA=zD1|@RO@g(1os4Eza^iQ0O7Fr"
    b"zmn2g6yPD@b_w8i6a-LO84;Gzn%#RBOUTA^RK-Cx-(|qvB*d{HP#OIwb}LWaWruV80Hd8&rcS;V>}kA@4ArIEJ~XwEKb=LTDD8T+vu60o61e*-"
    b"$$+9Ri8OBo*`TY`tgQ(lo*?2<$C?5`U{|<RDeg;wr{o<k(AIoEUzL`!#f+Pq>MK*<Y}m+ez38@(xA13S@7qzz)|K$R73>uf0Z*7&(~s@g^`)*Y"
    b"xuDT>BjVV^Ztk<ep|bxI*!+}5HTJ2cYrsrJNN4&!tzNb*K{${DWa(xzTU$z-IVW+6eg49&1gl0R|8T$Thm9JEC<+#s3()8F-KSQbwmYWjYg!+q"
    b"rE1zxbi>H{ot(zOtlVOF?7J-9`<~@P+<lXW_>Cht)4O-!??aulE<7{TiRZJO4tY#!@uaFE%)Vht?_s=LN8&4`U7+`tXTc==ZC9AeBU_KVv13@4"
    b"&e#jpY-lhGW5it<XMFmv;ORRe47I}d9e70dTxBk{r;jcH1yy-EHNv!<F#(yhJtL|)M>nA=LO!fgyMw<h)&C;3o18V7s}%Vg!avmxCiH0<>j$ta"
    b")`Gyz@aajyT06m_geJo9L+??}wjQ%1H0Mrb<+H!M^5qzs614F%7U0$NSwW7Z@wmOCsB~AG1w|^(1e)jma}2tI(lIXymnqb+jhAfUeA!zp)PH+#"
    b"`yTqsJ{r-U^m2OH(y}Q)oaum?tdsu5VL-elMsJI#t+aXPP2}fD=94kiaoC0k9D^Q;n|B$C0uzSCVetA*nCLa3yY7LodTEMc$1cY`@bDdNSD?$^"
    b"9$E|WHHCvlJ2<Wv{9nn(7IJ6s03$$?$RmmQ@ZZ)Pg$4XL*p2oxkv^nD+5p=l2nV^Z=Y;rNuB1C78kaq3;(kx18vgJ5DbJ%`(5i`*F7<eMHkm??"
    b"VI9M5(^~(wPfBI;6nwz9FY<3IshAh5MW9ZFCxNE<FLXX^(K|uOXshUFl@-plw23f9mSB8#M;=+OX*J}-@oD((C=GMlZ|7sS9($${X))ue8;y?7"
    b"cY<*u%~AxJ_ujdwnBlVKKP&@~1ge;(lY3dncplm*$E?Q40w=YFLs#IlA-gB!4#f3N;GMT&pOAYR|HoX2^oij67=^9;-lbv|jhbh=J&>=M&f#u8"
    b";=(?4D@i@B=Igsjaq%P0lRxw0QlkvggKf#}e9LOQ6eUoJd8OPSNg1!eo)#J-F8coXHx#TTU|>MYt9J`DePx>X^Ora4T)r}CYhZ)zVkKG809CwJ"
    b"l1FgT`^+zz$U#ULT|ixJV?~Fu=@`CWB)(@n(H>k4g3GpX!{437SyO1RG8tTGpUc{)wQqKD*Iv#JtqeIJRM`(#_ZE!ZF`2gWdM5(x34!^G51~Oj"
    b"qJ(YDenT^rTynPgJ&T_@%EXa16iw^uAkP?VpmFs^@YEtAd1hKos#SM!rRNw9-l)qgr>PQ%lQBzdo7xsTtI{lDBx&@2q`tj7`a4po)m)!kRC>aU"
    b"867g>BcG|LF<4@@Yx(7-v{nvPRmk!=A=D<iOANKUFMq(FL|v#Su44rByNK`7s`beXB}EO6Q^cgNNG#HFla$6i@2TOUco)fj<0jR%u8D89Qq|jP"
    b"z3HL6X&fn<IS=eZBDzy_sw@n(jvB$M%`q<&M{ehg?ki;s7u_+@^+KzL)ABHhyJ#*2T8P8DU@;GACV7Muj`?FaN;+b}n!_TKFsK+6_~rZy5WTid"
    b"aq7&j|9e&TCQ3A_o!1qS#$QLF5l2!dq4rve0n#H!Ee(VeYnfHl-ZOW%2R)4p>bsFrp7Bx};X<MX=kO|Kwos7J7TTX(blMUc0L9X(DX8=|Nnt=L"
    b"*rU`lZllKH2!qcW7oAp9prRC)0L@-i=Xahxa=|+s^J|}tZ*eD-L&ZB1CcBB=EMB%?c&GIVd5IhZJ^uSSArAw^gqqk#`gw<!JX@`{0nx*_Si*Hh"
    b"QZtvEKCOvCOX%PePpVvVN$W)_%d4<fw%tNzh|g#$w-SQ!GWbn+{t%{oaAhRdZr{za?^2uJG4A<qU){T9P-J0HWEN=0?NA+j4tJKFEp$w7Jx!U("
    b"+m+&Hhw2~jDnFPX;T{3hT_;k8uF-(C*o+3{4G7rgm?cO{&NGr~uH(ABxvmrbH2cN3u;o}LrOOHr@MEB6<Q5$roqcw>^k7z}Q7X=q(f`uJtxdhZ"
    b"%cQ#WD%zZ8{Yg&;TYO~5PZ)5DMq66j0>3}#9i;K9J)DST(yBNnY@7d32+y(yOPjNsl1<+3{<fzT+m_wXU@)F_a~|A+6v496Sk&T!=To6FL9iiS"
    b"rU*WA(G|4O$SPS%PHa*PD^zW@LQ`yH6TpS3$&qNC$>a0P9`ctY`CYW`i-9U^Nw9uIkyMO`+lJ}U^3NY8DZJbMI|q(yOEWsSlX(9#c;j~w&|(n&"
    b"kGHny)5@9xSUKFarEAGW^Pmy-sen@ia-{mEXkq#dK(=FxYh{?#-UfAU{Ep9aQaU_@f#P?P9;?P=u_XszWy3bm*<~bAGyp3S{M@NCxM_$N$}`=t"
    b"$#$7+fNDrZyKZc0;Uo4(of6Y+tFLdBTM*tOF-Lo}HiT1|c*Ct+#2w-X-S;oTCbSmTZSfXoPzPI3s?fq3pW4A^2$cI!hhNH)!ceqhZ}5iu%t_Ky"
    b"rRGqR6^q4=T+fgYfs{I&%TZi0-K!;f!80P#*AN<62Kmi{4P69-ylCu8QcXnT4CiVo+-jGa(N_fpOnHOZdFeIwpBqZ)a#cq>twO!F9e~f;{LUm%"
    b"tf&A-&HJ6$5o6rEiXbFHj=8%i028o@`Zh-L3lZAv|4$VpU&b(_2Ce~%JZ+<<rp<p!I+wzuR<oD0X~uis6F*6dfB!s_s;t*Mnn+4IZQFNx_pfVd"
    b"?XP<@xxj-vvdDkWK}Ph}I!dao)8TH}J*eNWLVdG&==7AZc_(+_r>Sf2I&r1R(1#$#>6vRUi2UF6rztkfi-k|9s>HpD)#Cm#_Af#7%3!D^`|D@3"
    b"zp(F7+Z*yQLgBg7@6()+37GNw?VDdNOV*u?k1oLdM~!=XgWtQ65Z~eJ`<pOs3OK4ON!!Gw>mayJiF+k*IG}AglHG6plxql|7OkYFTfzdc2-aYB"
    b"!#iaR)Yy_v*QVo&%KRO2w!RjA375#9*9IB4`5h%gXbWb?A+6@u!$_C6F=y=Ast1KxH(~!osdzUgGt=?=HP*8sz336lLBB_yP|D%10Di6{%GAB~"
    b"tZ8Z~Hv}3r$5e1#e>U8FVsGmO#OJGl$UQ^hgrP(q1YtJnN2~6q7Wxg4Ur<Ri=g?a<=|U-v`^OYo_L1aX0|=ynU<h!6)~(?;8e~s5&@5x1Ysmzv"
    b"&w+oBM$Cs=o%<Xv<p>bYR7R<44z#G0m5;8y@*5y4%qxm2-80`g3B&b9VP6U&aJ6icPl0uhSU1x_PK=_1oW=YUe5Ia48k(_&nSq&4eDA-B`O_ed"
    b"SC*7T7nfS^&XQ0aa`Gv!<1F{^uKTb3`mPUPhrblhm6qr58dSfy7M`@P6kMjmV8o#g{u63#4oWq<C0^c>p)9352=me<k#e+<xod2xj7Sb1P>qQw"
    b"vgOANA+a^~&`g-FJnJx@JG<;j%$dUR@r23wyJGD;Wio|_RD<24War#D^>}_Z@|C?|i`W6yqoYO2wdFoFe!cs(K(h#Sei;#efprK|w^3KI<fcMB"
    b"yBgT*R!{?{-kKT5D^)&E``cF=Mn)BDwINRwBSni|4R$$9_Eq>{%>Jv86c9*V(KgfaB7j5btOXQ5zr^1%m};U>b;m&jd@r%FP!3TPx{UY74_c12"
    b"OifX~d)&lUBq^NG4wj&;+lO!fSN)w;>xlQi{ywN5u?9|}Ax+lpC<WRL3vVuZTJss_^jjf9_(DRIrDbNh+;e6qdqP<G$j4|*`3@o7QK+;<v++?X"
    b"5DZJt-@g6|pIB&|qZW+$7}w4<gex0FA0kzv$&`rM=zJ@77a3}Z8Mek50SBV0-1v)}v6bLc_N=X9xgrn5;0%^+!?&cAuDb8<u^yr(zKw#`cJ>Da"
    b"RuL3ra9`Dy`s@tm)!%AGAz);}L_t}!t>jR)QlYH&HS6V3?$-AKak@VPC^Gl367kq_U6{F9+SJ99Xr6vP-++17@#B;}g$-W0tH~+EuLzv{Gjh~2"
    b"iVQph$zcYBA-$+`U_PAeDt+CRe`M-qDIQ?xoE1S@L$EK&p5S#xf@c(=2u9ew^nm8pJD%7vq8AmXNx<5WQ4zRol`0cGYEqcY-RjRAJH}X>;VZ|_"
    b"^ONt38ee{ieiSL^HBq@}sZZfLSJ6C}Uh;It&&Uev7mNsWrWbj`l)|AKIlWb2_(e_6Iidbys&L>bbR4kQF4Vp70vL$f0MAUOzYqRh_A=ijUwuD#"
    b"!p5&CC1)ZWPz;#$Ia4jHh{h%#tJZu=dZ)!ewwbP;szR8{pX_l9>xRQ8z7^cqK1fJ%&0ZC^Na&M0Js;=j;b>=%;m+#>$vJIMS!_!#v~&0gTM(`g"
    b"7Mba$W+OpB3JZ0`oSl=aez6wOUy<6~7BlLO8C6)dL(1bGr1%P<RJ@$Q2ZKh$4^hbER#(5wo_CdC{faHIAwS)NF$9l0k_Vl2{2aY>`7z^yL>h1|"
    b"Bl8qY3UYbPz3*Jsao7f4%NW%Ced4&mZ0S+-Hu5yi0Ul6x*?k>7lm}X_zH}Ke`I7J_H(cwhIuI41s+ZrV*YOSm9w88k7deS9EGJhZ<h_gx6a!)="
    b"2E()TM@rXp6lM(c-@X!y{|7J8!LHG_w7w?05B;1{BB_|-=PsYbv1fmHl^F`MZNAG6gs*ycO)YDrihc>sBPOnbf!_$L>Y^M*os}Fpr*ZMGtSm*2"
    b"rfgkiQgju?3Ck5Ch9O!6y*jeo*r(9lhgBtPo0%@<HVOhRZTp7=j2d-q9ImT=BYlF<7Y6`5&jW&X#lW>elImNwcZV<;F@s#L-)ELz%Wvwt;yE1U"
    b"u4`HOHFTdSbUM7F_CPWh>31Lm?z~`0-%;3nnsK*NZ7UcY0@WtQ0#+$}hF#=wJee`duYh)5CfUiAY|IW*o(X3^lUxQ<o*9{GWD<J2jh5$#TkFJR"
    b"X?fKK<h7@*@w}m?57L@gI$ZT61SA=P*|*<_ms{3Rn6yaf?;y*TZokFsCj+bSi!>km<ik;P)6+nQxvG7L*Mwph>ygoXNRdG8Z#tcS%{h(~@l*z5"
    b"W8Z-|Vi*5WI+i`(SVc_I<v6_!BJA!P4=Ht(DtbH+Yyb;s24>jOdl`w2H1tMxv1HcCG?khRvm)x0;B;@B@)mN^dneGyrhCNDWrGt%awR?GuJ^Im"
    b"n{)`1*I4?CJKGBQW3Yu_dyo%gK*WFD!-Sn}x=v^L(L`1d@Ln=<(jHI7Qn?1^{1gD%XmzQ9a(qOq*fWdo*nwexaMP?ve20RV5gKa)0RGd-f}$BT"
    b"jLwj*qlaoMJ5uUn37Iu*){lzoB$3BRq7JGSQ2Q}($?7l)*n&k)M2EHH*NPsU5rXfB5!Rf;;F}ebkK>puv<ezWIdEQbEaM-OsfN*3b6jd*H5r2}"
    b"V?bc;NpZz$GZUf2?0O$0AwfXf%;QNH(v7yi<wY*Uc|(jfLvK}X^}FS7yl??-_k#S0{V(VUsM9%8Dg%(Hq8=Wq5scGqkoOJF*O7al>u@YXq8}Zz"
    b"uw<Z7PZav^f#VSqbj3b$jvVxP`*uC}ON!91&1d^uYRkNedaHQ;dMmCn0GHUzkYd_}t-v%joKcJmlL(n+|4bAwn1qshZ#BdPcnoUl`LD7-PuPo)"
    b"DJ;%ev;Y3#cLWmB-jNm7?0iR|jZd6n9Seya@Z(({+L(Ax*>o&}A;*5_GrWo~q6)*oOa^NQ-YDQ&NSGn{FI$RIv}33@=KKzIE?PaJXk-K7J?v24"
    b"wx5MS(oK0VKs@An4T(h^ZB)@#FmbR}$|eIH@9<*_^L^-KPbNF30WH8JU)T(tz*Q|&Esv}nzn|nCZp3mo`pesLY!gbDZEFJu4d6o=DL+&{J%Ln7"
    b"s+Fy}0s~hHY-(-=<*<$Z*`D1YQw;|ni_Ep%C+8xGNdx$(@kwt|a-HWd?N^~@d>p4k{~j#AFi7(6Mp>$4(%O8v-^&wORV}`T(UtV<r#4m6*7G4z"
    b"a!YU^u|ey@zLo1bxwc0U-0~08#x3{g&)KQ;@ruutMr>(UNmUUy_G}@wDJSniMQ<j1&WA(R2@P(bmg}h@DS^Iy1eSAh^2U)vow%-m66asOGkOs5"
    b"+j_EJ7PYjEGnibv_%+H_o?<q~zX%4M9A?MPG03MD<YzG;cmDS>goq~@9aSCYtU;M-&ZEhls=s`?aY?yxoh(Wz5fFFdNte<+3a_d+(cv~U9i^n+"
    b"kK{=3GxMzu!T<8RFiLE+1WW!*r=@;*RJ^Ko8E+S-AO`>2t#ad{z{6BU|DfDyN#&d;eQ*9|@DOZe>DN69|5N>v0arxf0yi^U%ceCI_dz7UiP%88"
    b"YiJUb-i-2W4D}uMgC%%==DjwY)C}d23!?V}%QH3Tu^E#B!u>BgtbV+tkg|J8Akh`(Mrkssh5MfMW18WG0w%FL|835GJ+(12VPSIWvb`0y4=|gZ"
    b"z!|*Ga`i};F8Im3bbD)DI{eQ-J5ND?uJvB-qvDrhEZ*=!q*|Nu?=DD#FJ&*+hEa5Fakyo}J%_=$gaso3ZbqQHy^GP4!@Rrc@7`z<Vdvw6JLU=_"
    b"@?&A2m~laD=H_K6VD40`iI;vFqD6wW@ZH7bZE6B)PWtsrGFIMdCmXRM*|4#_aKm+6gVaNm#@l}r{dZ~$+w7&8>Z%r`^^T4crE@Pk;vezdn|xbZ"
    b"FHz~E=mLs0CR&_+JB<p^oh>ntKSlEY8QZ+N`o<!*iO<7+xXB%*mQya?BNd@t+LmJms&5-2Zk1u@i6#A4AJNaYC2<aN%Qm}uDOG!Xe1zX$8KlpQ"
    b"-Ee86x+6=?JiS<5h5OiR9nHP|Sl7NP%4Kh#Uw_ZMx3PHosCpxeQDot{cD@HM1cxD35<BY{E{;_@3D+2WcWeB7ObQwk!5SJtWv+Vxp`i#oe?)V="
    b"S8!G&UxPq>U}@5OkwNeJqpx&fY}JBFs=wer4uNABbi!t3m;H0i8d@TjoyD&E^c^E~Uba?$5suH}$LcCrZ!)jXp|uEf!8ZaHv~xF#y^A%R|B<@3"
    b"B=i$nX>EJ{{he#O^W=bF`Fn5FZeepyp!k1_twLp-p|NshA6n4=>4h71-J`1tI=2=*7@>I`V*`=-vHkQMChJF`G~N|^mOYp%o>XF^W7w-K@Akq@"
    b"!16*eE{P9R@)yA8$ngOBH)16`y}~sq9D`9)Zue|IAC_H?Q1jogqj&ixs8SO;%p38YM9~VY1nxmCKcoqWj+CU7da}^O+B&OB-Fd@=7@y>%_X};A"
    b"Nz^uHkZ+)-cb(@Df85WDCVp<2Ia3o6*5mXb>@e=g8Q+USc;iFg#ph@o`YO}Vq#nv67kQ$un?2-ihB6+Ry_(}F%`vqZ!X*GS1q=xD(**2~<XP)q"
    b"vbI2sBgVzwlaQ1B%<09+tOMzo(iE-e63x=f1}T{XlX)_x<oh%UNJm2FbKE^%(Ks5QTVJ|VqQ+-|xbRZUb`Hv6P`ZYrg#X={X>S}(F8c9SO6|=!"
    b"C9Oh<A#uq&x~BSE2XnS&xVl2a=%t@|z#G??Dca%Q%*g3P&v-IR*@rwfaCy$YKT18h2P#$Sr(b&LYBIuz*}CcLh`d{h%<t4SPC{>MlZMsp5BuKu"
    b"tr$DM^Bq1}k4ZGTNVD_<PV2x;wxwoKQ%c-OfWP-g7W@R26N;wXB=0vm>^X$HH!&oS;YK7=<ocV6>w9_V@m<F*&XT7r64(D;93Z&ga+*rujJI{f"
    b"d`=e&oWNZ12Zm?-e*M@4rfOTrV#f>Jp|uvK%07A0XIyn;$<%U30zl8aa|i>1lB2y=*>z3FYSy=DijNd!zg-=XR>}>v*3-`kP-4Bk-pznESz}KW"
    b"<5~4ID)Il@qA(oHL9`=Ap~E0IRd|nyM)amC*R99gq>y79<$$N`h#xltTubR+>g-KYagTJreAs)E3y+fRE-wUG#)J_>pQE#FXbdbWs1<t(9Td7|"
    b"E!7JCt;`THj(aWC#84(TZ4|V(JY9+u-F0QeAT<g+PF7>7m`xkzCN|OOAe9Mfx@6GsM2nh~aV^*%<PLF18xaqYhBi?vFTS1x<zLWk1N4P}YTYOA"
    b"u`&4*g1JjJRv%zQrQh9tQ-j<`aoOE~3D20(ne=!-Fvs<d_g^cB?Hy3#Y=Fpgyq${#x#y?)U}uC$`Dg3oAw28uPbkn#w({USn;wIo^h6zw(nX)z"
    b"Z~0wi&#-hL69N#tLx=E-pukLOr;2^<{k9)WRdVhcXL;ve%c&Hwn}@_UABvAewFl<?p>fZ^mmKi5UM57&LIIo0HCFku7sU3_sodM#dVsxRw5c0J"
    b"YuwGM`CFT;0Jk~FW&Qk7jNijpzpc_1Z^&)uW$uWZvl_z4Sd)ZBt<fHprTlne1?bP#E;@)2XUkwl(8aES5`LduM{Qi(dv4i=T?CoKnR$o7d@Uu1"
    b"s9)U*-^)rBi41BV?54soh&=G7jw)D^m;oIVFd^~T+Qf4e&;87t^Q}}eH($#FdSu*S{j|a`|NBlMOFHq}EjJtft7E8`wV@4itfls4##6P`dWgRa"
    b"G+$2`q5fHN6@3SU&p!D32==$w!<AquAXDDj>xbE#G>vg%J^KVDxHI^v9+szL@KD48iC(m?ChhR4cOwoAr)S^JL7<l^Vgul${1b67#36sO95`G0"
    b"?@`S9A3zkvB_i6@f8cU4V7||xQifur43hWIkwPYLrUoT0EjUU8eDBRRFNS=3xd!D7sTJBUHt}62pWD)tj+2Aq(Ri#GPpzl!ZW%kKDKle?)BMSE"
    b"EZcj+C$2oFPAw<*)-!=ttS}@?R6|)`tgTb^tykgzQ{y9zyUR3@pKX|vJ{&!~1!buBOStw}FDZo$DqhVR)Y6fa+~0l{ab7k(y3dG<SL9tsN7xPU"
    b"#+a}{%^btxW@A<e<RTxWqaf_zq9}ZC4SKRPyfnI;xOYGnn_wy3WK0rJZYINjtsE)r1W(ZDm>n*8%1(O{c_=J;$)L~%xVf5q`ZmXGzYd%m`F4Mb"
    b"X;U6ivk`F{)ymZ2$ThS$G7h!S%&z>su*%}Q+Cdns@DCa>a-F+im(ef36Lc0Tsp<O}-fB!JUdCA0xaw=XS&9@2-@>o^jo+4KOL$1Bt_hBcr5m4W"
    b"o``i)tx70+xhb)uNRiDb-(dL??DI<A(Y6Xgidm#1Rx(~4wkZsJ3|A{oOHm@m^H0LLd?TYSnhp$ab%E*THfaPc0-;d;-ifw?m$PZq+r#%kpsw4*"
    b";aC`LKi3S(49Vp8u`ar)Yfg?cCEgY<cx}|W_CEeAZs3^o(mYznJ2`~ps`LxJTtRrttIJ!r^qqtGC2h60r`9(Nv(CS-QSmN3<q&~F72yrml96!C"
    b"3F6icar{?T!1uMLScHdIq+)z$zj4Wil&I5a#hE|n;Ej+Y|GlpUglYYo!EU0r{BKNP(z*H;)iXrGGG`tSiowH3Q8Wf`XP(gLxDyFf)eoag{0_%E"
    b"lMfZgS>Q>gMkh&A%BRp}bgU%s@I)hA5fQnT-xNzT)MCX1?Up@i)Fo%T9$^M$ASLDFP1onE*w#`B2M!*C-^OyOUu(3izS9580CM7d?`Njvd&W2e"
    b"__lIUx>E}-eN72%lmb^~2@dpJWqa5o(LY6tEK`|UVocS%XEeo+xy+V3m5OimDuJr~DVpT8)lq7pce`@4k*kwy8vs7ro2>gY@y!#MGCG~ap*Qmt"
    b"=nzoM5hT;did%F>z{LVx;f^#ycYece-M4U_H0E25?3tjn0tK!id$6L&xNtY;@t}vWpzTSgvX9S*pTM$n!qm+_beT`RO;a)GL~a;=s4(54CVA&h"
    b"D`H$Ky&HQ(qrk!IoBmye{AxqqxewtutDmC6;IQWtrs81yew7scl9bc3@@$2?ReJ;n&_S1Sp_gLJZ>`km{1xMkEchJ?!f|piGBpMx;>f~BYXDt7"
    b"eOinp*sXt(fs-^GLy8<H-cIC~xB*hsa@zqcsID}^Kc<;&T4D)Hty%PIBojkqC6O{VWR=+vGVXQ4OBFW9Xf1=m{u$v2Rn~_15Vuy<R5nsCzFTw~"
    b"jJe^1aGpCj?!R2IHIRh{7h^c;Pb(cODVrgjGFcZRt~sl|iO?G(*~A!7KSRq~?Iy*?reODbz0j=D1`hrY*hmv*MpH`bs}SLHA~6-Xoybz^uHrsK"
    b"*nvx&sqDE9Vr{n;-rKNfl%3Yj7Qe?C{Rf?$^Rcpu_ZlA{^2`&FVhgwcO;7;o(mK_U*qy7`TEn&$a|>`_VOL(k!`l$SR)1+b6V&@D6^E*T{R|C!"
    b"fxHc`v?PId`k4G9&eteB3BYl8|2p~wEu0;mPaUoIX|BtdT#1RjYrsJJ@oS5&@D+c8c;BErhT}rN1REe`*;1&pOoP^btg1r>+q!2%(l;-R`vYYo"
    b"ebD&}62ZNH?osVAkr!@dpkov-?PpRQkG6>hD_+<!;=UnsHSbV7Jv)U3IH)A9o~GOC!Iswq5-m>f2UG|!NV)yaTu^pzTe02Dm}?^Vlw!8*`@~z("
    b"?_+XGmRB0nn0>b{TLxt&5yMD3t?<EGBApK^ho;gc`9{xDru)}cJ1%M@CZyC%zZI8CumA`*wu^?Y$r%o+v!zqv2rUlF8C2k!nPACHjyj@m)GR6M"
    b"UQq|6DvseiNZb!Fr0c$;NmKJJS<KxZ;XLC>%F(=o=V`1=iuR$@kf7@_t-1}Z2^!pCkHAAL9p%tzJ@zyqP;#Z(fV^!OHx2!mnbdTKT6CP`iuDR*"
    b"D{9-z!3ex#*UGvw`-j(ZGmc2R0h%9z%s&Iy#V}C4ROXtEdKC$CJ4Yf3Ig3#7!g>-(HKu$dKG*sDVgxUGfug<Eb1<Jm6IeL`$|T?3Bi1mbIa4tf"
    b"Scm8}a)s~`-#yr1PFxN}y2sX{>Z%Kl+s9?31?{i5l|CoX-c6B<`a7sqJ)Fp6D_G+_t5p7C6&}E)!gL(9+(^fts0-+TCC!SF=mC&VSiThtt4#=x"
    b"y12KjvcD^ViV7CtwLDbyElZw?$De1Uvu2-^7x<*^=MFSc`02xSHOE9+<BL>g9Ni7Tiw3(UG1sid7u*Ye7`h}**?l`l5*h^eZ6zmh6;-P}qbbuh"
    b"4JV!bnh&MOizTSdFG15*wLZ^y@YF3yRzOy?Ji1Al+G^%jxe9RojboeiE#wp^2R@2r#GZmvn{96Yr9?(UU;gfvGS5+IxMN~Tsni^5;ZB$%29Q=V"
    b"2ZzdDBelkfAa7g$YRQv$w6TWvQ!rI)$OAOZnZ)8N_F4Q&^Zcfadn<be0-+4w6Cq)7HQn4M9hP*IlolskMEV(efRCJ27NKUO^=D0cMA3{K-`8^%"
    b"g8i64u1hVCuLS4H1~-}CQ=-e&DQ7SGK(8GcbfXw8rThpL>4dt+i0$VYKx$_mCZ##_SH?2dYGU@c2wl5JP74e1th8o_YzEY$wl8K)-y5$)${oO)"
    b";S$dXVqYQ(C_n99w*311*l09cwSDoX-O2{<W)~Gglk#eN?5!41Vh8oklIldLZ#ynT^Sf5}))MRRM$E5lW{+&nQV2k?l<mppr9wyrPHz7FUpLsK"
    b"Bos|;8ho|#TZ&vc!L$rHVBD9U)-GCR&O3mE7}o$?zQqNDW3O>X95@4yeytW>=onSM4_k-B%jVn0Vm5FSDu$<!P@BX43QaqVF7A-UoF%bt8SdZ;"
    b"?U=70`*pYJeFEi3C3`%p$<5z2WaEQYdFLe??e<N9#RTu4nC3m~Pz4Y_G_%w}ZJq}`E<5zS2UyVxu??7cf9v0b%l=xC2}x#0l;qy0>PHd!ehC$3"
    b"qx(ItFo5tD$0D9^w(dWF8Zk*yp}pZE&lYR-RfuoIAR{<56PZC<QVP@j?~~jn;5i57*CiO@s7P*87Z?tw+%Mkd`++#F&L)BKX8bWbyrQe>Ny+OQ"
    b"e*LAck03N#6EX_;v%nOz{Z?q;<YnUA@ARo&rzalH)7;MVHBzp1uP5)FrQjAhysO@!ToB61^kQso<4NgB)J2@gma>NsavO4m!%|cYHitC$L04+!"
    b"Q(78>z(K95G~Mo5<eL{#85}>aK2Jj9)zMbLoqELIY-bYAx73QXi`fvZnrRT2ZA`@T^Vy)}88a1}@jlf{`2$Wz29W%o(2wgiZVZMiPqKq$E7K9Q"
    b"xkOpG?6;yQ@t5x99#%rkT{DWMk$uDx8kx7iP^EpEqN5;m8qu}mOaf17S;`v`DFk_HW2S8pvP5AikwlIPE8?xRXSjZpCp<iEK@}r=^%`wFl|*V!"
    b"J;oALUxs^}w6d5&*wB5BNBK%QBb(+P%0ZLT48)Bu$es(PL6TS#h8YXJ>SHHp*6LGf$e%&xJZ>{GJ6208M^jo!${}*FwydXUHmyNT_&{uAcR$g^"
    b"y<0KEfe){)TIWYHjWS9EX6OUSS)Em@_bQgx!o($eHQm<}xh0Y*SDqezE$ibC(D0!3Tz_H2NVB;y3CeAA^ZfdMx|(bi0f<`f`a5EhuF+`wbNVpn"
    b"Hb1v{>sax@T@x-ZfG5gJt~I3s;rBZ;>L<gCNB0_T9~0eesZMFHZnqz(eF4Lj+FN)X;`U_$9&{XfrfZ4yZOI>uGN4C23(jyx`?nKwnjQ;D&!VsG"
    b"rlB{#kcY_?HK8txllkS~Xx)InC34EL;4(Jk6-{P)f`su>5-ya=J6xh3gMFB>CMF^BZPU{5kkyg9dkYeMuK#7(?|Qa%CRbK^Yz@H<|AlIR!?*8r"
    b"cfO^f3+9S$qsA>Xh!Wax#Nh-FWFQz;gd0P<HMUkf9i81;%hW!gM8FhUm}4R!?6K~cPCHy8$4YiqlYYrayA;*+xBJGtY)`g_keLi^W*V7s>M*Th"
    b"irs6L-N)rKr+h8RkinR|K;aYv<&?bm%xG+RvSrt%?Qw?N=l-S2$grI)EY_vBag6V7$v_ejH`d+)X~(gHX+)lB1J*KU$y1%^BwuVRzD}QKmef4W"
    b"n9yL60WahsF2B~uP@UYMjoo)Q*%``I9$2q&Kr25|MfWP<=N|UP`)@ODXdCZKDQaL08%Sl{tY^z$Cm*j|%Ulqpl;a@1GiO<;g?dsXztAUEl=+mL"
    b"#%abAz@4RvKNDMk`YEADIN^1akBZ<H*_2c_K`cqM@P@^Ro<s;<R$HrFS?GQ)QIqBsXh`?SGD*H*gp6Lw2&m!Qt6dhl@J^rY{V~z;81Qhhs#)gR"
    b"!+&o+F0FKhtB?mNBAEisH;{M60*le&HdTSB>y4cEa>vcth+yS40n{RZJTv=-v{14h0jj<#YWWX%i{G*%S#yL05V(KQBC$Zc4vtXsPnUxp`p=Y;"
    b"Mx%&sXZaHp`cHb3;hj=Pg>CL9FN((N*z=SsI(g-HohOg3b{c%#+;=bk{15f;J)+E+JQt*{SJiy3`Sk4dgVxaE(wt2&&CU-x@RnWx({8JuBRc0x"
    b"`<-A;kkvkUt4k>p@?7ni)3+x=)mz~5O^nl-UyU;0XbndD6fH=k!`m?27+Hx6+{zguJpy`@8ilC`GLd;}>)WJg_{%VJiEwWiN6n#N{2mOp8&>i8"
    b"?(7592SN~51_$EZ<Ht&+-`Xa4rJ$QLR4Q@h+m2WiSqj=G#s8CXT@-ICQ}BfeK^6nBd&MzzKtS0a-XtFiB~PvQ0QX}{9&_S5woByzGeRl}lKhq-"
    b"G)EP?-DqPePxL?9J3Y7|Kr<lGqIS2XxILMzi_bGjXe(e#4C5hfajK(V^10$rqD>|BTHPIHgl%K$9PSA)K@cRE{al3%<!;>nd&N#I)`2+hPv1N6"
    b"D_yZu3Qsu3+jhE>u(AxaqN=a^O!}JONoiPq%Ql|O?_b{~04VW8H|`1js3=SX*Gie8m7S$UtpQ4(NX+9lU$_F)1y(EToKDuE%GSHCAgBK}h<a2a"
    b"O?o0#Q+IdoK`5Ew`+I$@uJoRM_~w>R?;5|35ckWPhj}SU3!SmCcpCJz;K)=}J4N=H9MjaI(d*uNNjr;Lxi&Vm)_m4Ev||_|?6+1qM(ss60`%pp"
    b"^AB8_^z`+_b_yi)9^ZC(dJ<u#gBTEQ8~_JA1jUW;J@y(_3R#416Hef6_QhZH0O0=l6T2xuz2f;eNPVpvsO^7gdWPs-cW)wxdT|PZ@<TQ8w&x|c"
    b"r4DCGXk`_m%dR9A;8P;%pw{t3#rgbl<G0_6_AC`yLAxcc{OUHoX(f33902BRtltJgEPeoWTO3e2IoebeQ_BIqz%iyE53<qw&Go!8-|nF;rgXp("
    b"Fva`J8o3m5j9<_TYYRci2f{&a1g3Rn%C=m!5eThY?3e*hwVo+52dY4pL#30-HiS{#!dWqDX9@X2pI->0mN$;4A*)$bsGsA=W^?SrX5<eqo_WwW"
    b"Ome?n50M=&P0<&IpOl;+_kZ97T!E+@Cd>vCa<*8)MuCouM1;Mkc$R8fj!To;Yea;x{LdB!EgwAb=1nzPy8oeyoGAr)y<Wjm;F{Y!L2*}=NUdBg"
    b"RsZvE|Kp?Uy1B}{JQL0Kep^(_V=o|@waqfGY$+SSYofP+gK4t=8oovSGaOdbNd=)~$aGHmv<$EK`|lUVjskt?1p9(;SN-NRIU43G?diy;pHf2J"
    b"f&LoP><PG<1!SW4N$`z6g5T}+p{-0A(u0(;4t(|U`Ccx;w`rish!HY>KY80?9y@L?rq&B_F@3f)kas*1E_H8izTSWprvssVD(t3NG=cPYKaR4s"
    b"58S>jR>Su|T((wMe@)UWGa_BRO6As@MQJ~bh>}U2C5@}tzPohiXvX`#`o^~A@h(Os3xnj^@%B#zCPJqeA#i!4x~0#PE8M@Z7A3S^@kjT39$W~C"
    b"KHEeYyO)_*aM3f~iH_bY>{bsY6S$P<bMSL|7h^H!W8kqxYaqCUNvVZ|bk95c`;i?0x?F1yife)D2BfK?nr`x1^;(>SqmkazcUGPppmU_Een)-Z"
    b"&Vor;FKcMxktlK4$}sJ5-LNhW@=2oDy?~B?8Lkiw_oTIp+5ewDFJ<Es6?l@fo;GNA#o^+n+*lw?`1z`m&Kj|M@5knYG&1zEM+5i$7Q-w(hae+;"
    b"BrW(Fd|EH}w5YV%+rOR>M1==Fhw<S+6QU>kZ7E|pdg}1%I*H8K-ya=Li9GsvYCTY(BicQK$@kyX!o~I5)An4QI0IaCV6Yr15^sV*!g8}1E<LY*"
    b"L>>BO91o{k(h_FvKfmzXWb*l5xwn%GKf2|lXRJN4??>p@4;<jmd+y|9z?JgC;%k9fGdudxk0y|pAB-r6As~G>yt&8v?$fZzSGen8w%SSUPL8n*"
    b"_z+5(@Mn1EwEws}prLs$9yjh)zKEM8Dk5Yy9qcyJqcd{zkHYg5Fj_v=QK0cV2&!^~#C9Z;;iKnSD@of81|0f?5hb!uPJ0f63x8zPrmT@AC^8-L"
    b"{DSfsovN9`tmaJyelTw={!o7sC$8a<uIHUJX&=4$8$E`)PR7MLJW*8+`OIzo$&DjG<DYBnotyv$&V%eBPu{FpPk-zdA@|v4Tj8cxaY0=;aSF4v"
    b"kXp12uG(2(E^RA|N_{YYb^>FhY^p#a2&Pm8W+D-nl1?~;7~R7hR{qsh_X5+PB#)?*PmxlBt)s*s5p*V)yGoCiAk4!F<YCFNVV`e7&LScEw<yqy"
    b"`o02*O{mbKReI-dfcZajMZ+Q4VNAI4ah8KKdJ3PN2X0c-wvcy>mh9?V`EJ?tt!ouY4^h(9D(bBU#oqYtDpvM}5J02inSAVd3@Ui)-0XimU4LFv"
    b"ZCLpjEcEE&5Ia}Sa0Qv~U}qkucYR`#VB2GF`495xr-jwCzM(?4IABcgW1HJ@!;zbnF@6>(T3jmW+L>iAoZ~K<`7DWrRnr>P4YwIGMq;tqZC>@J"
    b"gCPh&t1h;$Spc@$F@P2pUm}5&9=eD(2jG)bABZRqJ|MqAm38+mBdX-~$6vE$8+)e`i8B8b0Eg=aQVh!_*@va@>&Ld#kG$^tbVa-$slSur6xp0-"
    b"zyxY96Y(tc5o;0A%p+ib`8{KL1q~}V&|O~ZlU1xJpQCYRdi<4r$9%y<mdn^c`N?XL#FAXm3sT+gywR+GAM2V>@-HfVtC_lO1pw3v+ZLrSGDL~#"
    b"6VhBQH3zr5i17LGzvcVz!yYwxd*dsd2mXOslI^7kw}P>nGf(-8`S7kurkC*}f4_>)!(#U$ci(?=DM0%>aJXt#fBhyuLv&f@BK>~Nt?A7>MF<)9"
    b")tZE%6WZ?}8u~s4HPE1h)(qjLp%&#1r1CwDZVAVp^X5<TIAILVPy+IcpL1#E@cm2_p@{}Zk68Rb>#mYbhRX5&@OOC5au%0goAm@5+a0A39i0cg"
    b"pA?^H8?S?2H5f<~Rg`yL1|T5{8Rk}sjVg8P@5tR}v>{gs<t26Ll|tCmkxrVdEO*Qj8iwK^luRDw4Q*~M<H9+1g$CNahs{T5ZCc3TX>nbFT$q%*"
    b"D9x5_`L1E3yi1h}4auK^jibwG=NOlvfK>vRefwFC=`9@3USHWi6#w_Jj=b=sGexTMRUgCOG2S3{J37jjp9N0_+V>IRf5r(>ot1>0VztSh3FhF5"
    b"LGO-+vWwT*6xhtVq5a=b-pE;EFI(6CWDfPjAi`LE#NYQEveZ@iC?fWnpwlfZC<DUZ<)Oc&MP+mVwSoxSidR$9XxDSyZtknQNv5w%9mS(881*R3"
    b"tpGv2$W87uOY1YiVp?X?V-xVTK)E+7`O>fmOQ<9EZoj-2@jl6svK$_Z|2XYjf^Ss|P$R(4gw2@5Oe*@D&|Rbb8?`O2pPFV0LfZ5vd&!zKP-jEk"
    b"@%R9+)Rw3@HUU=?e4B!($V)ruZNS=noqslGBeIFoZ#{hbT68%Ieo)oh&RMiDqJd!qdAACgsi9EeeW1M2NO1O@+PgFUJH>ivzkbPUZBXaow-8NU"
    b"Uhd*qil#YOTZW?mM~$RFS4b{X;AKXQXJS3jOXx;&1mP0Plw9ARWEe+gpj2Z!zrq*E*n*Kcq?k3xu&OlEeFr3TmpD6i9$Q_92~E~p<igbjuMagR"
    b"-lUwLzeIyOhPQ^rs>3#5PF=O>o<!xW-*aIQgh&lg$hGWY9)4#FXbTKSEE8!xlUW@z0D)+DY@tdcvXhogZ-1W^!|+#iWykSnmC4i;+i?8Wc6rDr"
    b"lEgw+DLM&C&6}Cdv&J7KQ|C2e(1&?lGFjWJTZg%~?Jt~|KmeJH_j3mA&%~s|O&&T_m!%$9Ji%HaXq&l}^I2rQFcBAHpkpyzd+850K$22zXWr0N"
    b"j}Hoha~pq5n&mERS4MX95F;~Ec<Mv^%8z@cb>ow`8@g~p$GRECxHZezwICyEAL{fPZt6*Ugn#GMiD7YOWBWd*cl^*abl-haX}jbuA4S;3!cOhq"
    b"kZ}{svo=q+yC`W)X`AS}7i~L7bR&IN39^!W{jvG&U{_1P-+xVO17{hQZ>23*Xyx9(n1Z_Le2W4O=k-HstpVGKl*0v+G5tb7x+t!8cAQ982`dxv"
    b"LE8f)6!4Jkv|KV80{gr1qYPbb<cK`2#Rkn1f+WIp;IVgk{+^gHlbCZAT^4xj39fE_`r=6~Z8MgEirV7ZuNP*1o<$o2Mp;GWMLLVV8Jf<E{<Zsb"
    b"|1gWFBnQ)r-gM3li@fl*erwF-nofhVzM&7LSge3@dwE+uM7y=8A!~i+_hjq#y_oH8N&WbalIU<#IVR2)QwjZz7@nTy{_eCC1_KliJAk|c0oH5?"
    b"i<G7uhrmpGS!RECi#GyPv3-=ZM>gWrrfijKI;K*jN6dINaaYq25F#Svc)GJjy6Js}>KDhO=SObTK46-X7i@=w8-kb`f_y&(X1SDsJRED3b5SN+"
    b"UdO8dOYn`S^~HBpOJ<IQyx7!kJ<Z}s_QFmhN3G$wS-s%21q{4r{BN8Z>t8|^BnzXW_Fv1dkllX?N0#~KZ_*`ez6n0ej@H~wO*D-oe(6hoH6$?i"
    b"uh=#zBu`7R_!^2KO&c|)bcz5iSEA|2bS0iCy3ZJSZ~h&mt>#kB<<}wcqgkV@bLidk=U=I{O6KhmB-7Mzmsd~&^bA#H4Y8!2zcOg8c?4VqSBn5`"
    b"xGQ+VN_;BTopB1ug7znE@+>G&kO^C_!9<~)F4oami0H}-EcKz8`@OX-_HrGN8#DUi@9mU-Q)s?LO9U<z7nH>ws@*4nHVXpRj2<^+#)4q6w#Yr<"
    b"4XFl5@!}rIyUXGec)k^Jd9KPI2bH9Vt6kkXdE2*=1~jjLJU})wGp{nLzxn+!x^euaBqYQDia!JR6BS^vl3+3X;`Sg`i<e6T`m#Elf(jRsIr<<5"
    b"z4Ms%!w3Ou&dJTl-3Ks|vDvUy&f_`r(A(v-Cy}ucY)cC;%VM#njZgYTZu}$ffLI!r8J1=2*1eoF@F86iFYWfDKZ#|TPW8&Es*QWlqd8rQIouk^"
    b">I*Udac5uXH9(wO`B`p8ngJrq#MMV3G)CP-vR+IliaJuhqiXcR^l1^3Ew#~{7~?k(ht>BoB+E)$I3#NJ?7NyJ#-+%`z<+n?b+jyt8ULfaKjs#C"
    b"-MqyYAMG{HqD$7LR=+3q&LLy9#B?QR7Pf2KekcHqrJx8Car?KkFsyg761~j^Wp_Htttcl=?bUMLHq)U>M*rSZEhF06S|++)?z7O0e@$+Y+gagv"
    b"n#KmWH{(Bce@(SrE~v)Rka)|8!QpDb@JAQBMhi3#+B0f4a)O{2e|b%c8!rFV*RL{bTp?WPh}2+pf2l4`6J^6t^3{^ULY?o}YnlH-Y+Qv4JGTxx"
    b"U}Y%jz&fcLBZv*1`>$?ul!M<n$f9Sdk6cR7TG;uHkU%X7_3H<jT;4U-ASK)1*b^?ZfKslP=xK!q&2P8Uwc7W9D3BLpZ}X;dedhKeL=wsoUiR*w"
    b"1)nKy;QLzNyTx?*C{RezmJ5eif66?gul$bDDq2$1U+=A5b#=S}nly8qw}c_Vqq*EY%gZ{-8+4ZE%GF4s9Rh4?$xFX;g4#~Jl$2Gk$kLK-l@2%h"
    b"UTuT@A`XXRukmEMl06$1?OZ%-$Bh`V*XGI@YmxTzau=v|O(|;zAHqWRWNK<8j*0b1{3RL?`~F5(koh^39t7TXn$B`VAf|#;m&N4XrT-P4)n=NU"
    b"2&9{8(pW<K8zn-+xsgX1EC|BNny6M;-$*Xyr0Omw<<YdjD}B$D=$_u9Ssx|R7H`qR%?Cs1@iyx;eiC`XLQFDUaR!3$h8VI{^tVM{;M7FEY>>m<"
    b"##r}@%wvpn3kA(BRpHET1F;GIeU^>T@CmSgqYAy2nS5(e?4`KJzBe?B<kn(RcVH$TS34<E4{Ae^g;3*rLL5N(llDvrjOgcck1gaFm)kh~iZnWV"
    b"%eN6lsoXi=JQ}%_Aww}axFD=*&NUUc3+(;j)j<Z+H5QAwm)E_f&cBd#O0Xd^q%m40r~DQ4M~rT^Zzm*H{7;;$#*qbC>%K<OwIDl@nu=Rmqe<OG"
    b"Pq5>#2tXWOGf_gir=s^ZDw&=f^odZfy6qF6`M7K9sGnidYsZLvHtpqw7h%+t_ls&#%+z<I9+IAKM!K&)I@mS#{G#>q&Dae82tgeMRd=|Me?>l;"
    b"A#8u7-H;<K7FNLxsmi~9yp>8nc`VYpkFq;}Q39AopiniO$HcKN!s*`<iFBXDWq^IirlDdQ{m`DB%HF1Heo7a?t56l<XG0TB!0YJV*~wnTTUqk%"
    b"v%k9B=8tR=UkbnzLd`o1rLT2B!=tqRw*&qvC^Nz$oL>>#`N0+E2A!4{Yf((p3`j3qQpRYIgvl$Xp+9_^VSw%UGa6ny_h(#PugCPv-!g-iS!a<i"
    b"TvNLMNrddF?^U^YjL}jUjtlrw$Z+XzKl8R2j)2Kqam8QxZa-_<rbliRLa%<&CF+$VES5=4vSGL7E_j=)mNqGiP`JG1Y$hOk5`otgLQCK&2ZdOv"
    b"H4L^#R%2}}+pPitdT-g3L`WE}O~B%7lsl~@$WDM8!(FX4sO<L*?!#5efUp$~z0DcI!sO%#eX}Ql1(-W$GtDiz4CRtGKW(*UTf|-wtS0m1K5hD_"
    b"ZJhOZ2kD|oO!iU%QV_pIUp7W7nptzbvd-_JCJlqkRAVW7>p1=jXpQnhVZH}qdKe2cg4~8}$c!}pgL_y5|60(1W&><7CVj8!N}RB({f?5E*5--v"
    b"-z>>I@ZWVWQ(*V<IQ>K{RJvNfWv{_YvimQj$eyGK4T}rpVHyqAR(&x_Vxz}X^%4R7pP_!q)pi#q@lrp&7n*0P%j<0rIed{;wzFZk8DX~je!9n0"
    b"e}_fFM8J(&T9>bd9#XA7?r!TAdopX7x7ag7{JZR(8C8PHe*gcwJy&jyHN)IHI-m`g*o32>`=F2tCPTe=MVFURgS5T|Omz4dWw<Ht;8Y%pOW$G)"
    b"*(t8hxKmBZJ}Rw}gDd9ooc(@h&Dh_tg?Q7bokd~I_D?{MTQhu(OZ)mwDFtcnXXfEE`P4GeN4F`c+==RE<Z@bl6smxetk$VKzxoEa!oQu@i!xR3"
    b"MUYJ54DRjLx`r`VgKO4Mf~L0aB-*n>I%io$;9oQEad0Lv4Zn@(a)ivO?<NW0Sp28ON0|7cR|cOcJc(|>K44J$MGjOST2R9ke(fDa%`q<aEryq9"
    b"iTSWlIC^=<;aKz@+*3V2X4SYG9NTwf#>Wq+=|BH}XKCn+Z%Mfb1~A_KxJ{q%U3uq>Ax*`PpL9k#%@Md*8Ocxoh5?0jIa9%fjEHP|r&PR~X9Toq"
    b"Nw{8(tS-QT<(v?4CB=odn^o>i@o+S4JIKVH3UneZZV3YzTiCBxIwt>x&EPY36o1rK9vyy3dN6at^&F0dVZ>F|ck4b|B3c`=`|{y+Bs{j0zPyJq"
    b"I1-Ur*?G_X*hoj`P~S1mlBBCr&h7mlniW|J"
)

EDGE = (
    b"c-lnW3zFnGkR#Bm=mKdbiPZ1@7i&B)%6e>Ox2h{MLLbuU4hP_W&oz#FAM^f>eft~xKHv8|&+FX&?)|*--_K|JJI-<5^LeiG+2{6mzVDdFbAS7>"
    b"{ayR{J=gm@&v9+XalY5_J<s{v=arwl@*j?Cj{H3zGw=O=zVAG@W8d%de#d#e_sBQrE1!9f_kD96;~npF-{U^seEIVo-*@MK@+Bj``Q0O*dd~Oo"
    b"neVk9-#o_r9+y1M_x|Sdj^W#%{r++X*Y|we@$TaocRu4dw&Om}CpZ3_`ODwyqQ;ji@wfAN?s?4b+;f%hF^*hkE;JW;9MAsd7V>@mGOp{$gBVA?"
    b"`FeMM%*W>e=0fs(&Ufzlvh5gOKKI^t59se4@3)`xKJNQ*8M(Xp<xa2pZTHNBe~<6Io@+b3nz_GcE<KN9=6|j+zU$qt<9_FL<gTt`yYiaOE4Ox^"
    b"p5k*~*Ov=<pD&l6JOA<#*PP#-cXNz$?3ZiY@<DmG*RkhW?fH;-+(-T?uj0+Sp3m{+hjY2dbLLUzz2~JJW6P@^^E|HCOW6Lt+)ZB2oUb)<&Ahkq"
    b"%=5nTux9S!m@}VxY*{F8e*HSf+;UI({O5S{YkMBSmHW?w&6D)#-z>nqwOph1vOoKkxB291{q@N;k1J0k5A4oY<mu)nvM^?znq_%iPi`TfWvyMg"
    b"puE#N7qWRB=eg%W<O=?dtdae>cCYo@UaR-@N=DXX-uW~4FApvY#&bIEJoen&v7Kk0^5+qMc~frWIi5Vj=geo`dBxM^`hu}%v01_Uk=w~P+~+*="
    b";kk-DG_P?#o?djWc|7^_@nt)?vfPfveb_*`r`%s|DDN$g&o;T<`FwYN<KFK5$n*X3vFDZ-p2s<JgL__!zYRNNzs6?ozDIV={IWhh<oCXw^UBMf"
    b"yPL?p+-JUb-*W-J=GZOCJ(qf1-blCQ`<=bMH^2EjZ+4uk%dchkW!vTM^L*|-`yjtRv$|YHc24f=8Q1jq^62v2*{HeMyrJCbnGKa6$X{&EJd$s2"
    b"d20zWSv-&T-q<s;TykUM-LfmQ+|GR@UgcsFBK9Y{G5_RgC3fsH>oFT`3R9v>-dUoDmp-47U7RPE+Y>9^J-_+br|)*(Usk}L3(T&}3(10bj>f;Y"
    b"Pa&%_q2Rc7LGs(J$C)LW0FcPGKLST?@OpE5L#RqX$P*bB?{1~$3h&&-o-KTdB(CbsOSrxDd$%m}U-ELZs88|i$)oHKCYI(Ijw{>l6^gUSvcu0j"
    b"wp>MmTJ}IMs6U)tHqUWo`;6R1H-;M-qkAb!Gavo>$?R@nKkw$TweksBGhNIsVPtpb31mk+u3&gC$0yu9T_L%*d`i~(b~SEf4dhq1ktdcIlP7R|"
    b"*%D%4-k`^uZ_i81o=V)>zg}rxX`b7jr<#y(iVk@_c>r&ocs?{cE|KThzp>?p^P{=c?qf^gd*3-v-<ai)&6+<xi6n;wpBRuGlIPzyaou+1lg)Z&"
    b"%ja(ihPHf`{+VTdy;kv&kIr7Qk`j3m0J5h9tRb+y`TPCmBpP>O^R;#7W<lhRvlym-vTpO5vOI_1%8Gar>>CF1r9DEk*0UmWm5B*iRRXjXnPubb"
    b"+-=J|@H~P%Cwq0h_`KtsrU@W9tFi=gW9J-OwsXQu_Jg>epUh`w+2ycsEamXcza+A6xur9aA`#BfAP(iU%SM@(HI@gQkGPK>cq7;MIf#X(T=x4W"
    b"jOFPap6bk7%6a4QTl{(Mj)DY)C&xx2dY)`vkc~3@XpSI9Ro*}j!-V5cU==v_{N9`2%MDvaGutr{XXKFB^0hfut}hSb+H&}2r{tkHq4NFNL>6O$"
    b"?|Nie7I_!>DItFd-Ckv0ZsJug{LC4Ym7EhXc|>Ac4!i5~7tcO%D2wA08*=0)uI3>5>@!D&Jw1CC<fgORu7pLW#FxnBthZ;fb|evF&o(}M{%+4D"
    b"lgU~*oFC%ZCz9vg%qx2|%c`e--kpPW+^3*6ETJ5-dGxO%Fh_bqWj4gUCAR0X5=3u%IBz0ncfxS)ac;s=zQYnrBzVL(`{Fwr3>`@Fw`_zwiccWU"
    b"^3R%SwlY29D}TBAckegr!#dam?Od-7l<&wU%?`7Y1+F~%JgfXuE;~1oWGd%PZX++|w7`y>YdLl{*DTs*r(E4_S-iG{q$4}_N!~QX)_hR26rcV&"
    b"9}~gtx-8>e@?h7#5<~$bznL|Yf6bZ};S)eCf~2d7ary82(=*AYo=K&Wpk(7pf3hbxiA8?EuleRA9ZsMx$94WO|4%d6GdWEbz|jwJ!sPmLJnk0S"
    b"(_HY$E6yWMu*-JH19Ud!Lh>|{`O1_NoAM#K>ZCu3^Orr7$2Z=*`5eT8UEW>ZW74)E9Y_X{bU8_Pu1he^X_?)f<=zw4V|_g0BYVWcv@!hV)tpmy"
    b";s`iLH{;=<=NCSQ_mho0v)!`ob37(#uoH78jy&n?yj)feo#RV<%`>-W<XqCPL|<XsnVn~n)F7`kAGPJ?UfG|#F3a?GEF^2Xz2dy9U7$-m%$MbP"
    b"Wno;ROn&D{LXy2KD(zA%XXc)R>CAm*apaF#g*h#4@Z`KX#^1wBP)+22K8xn<*`J-8pK@AWO*nG-c@~0da?T{@d8m%C$C}OqRSP7{oe7aydAWx>"
    b"r^A`$JRHxm=bROHlli1a*Cl#OE1j!{?Vl5+S?O!d=G*dl!k%!EV?ED1$B9>%%X&rHBY`Iwc}^Aw{w-^Le1Z6|_od_`vNdv^B;ji!knryvzg}*>"
    b"A`2~9gj4u%tx4AN<g%fY;bcwq@nu)MJ}`SbOD+2>8#W1;BSp!Rz4l4&vNaOFv+a`kCPs{$&NBf>CckH4Com@-W<e+oQnaL=nu?xv;AXL<bVx>U"
    b"sj>3<-aNxxP$F`6>`3s=9#+gGX_l@h1YM#|9&X<J^qoln^CNjG`A^wlpHnGUl`JqRQ1XOi)Ze4*x|?G7oxC^aalR#YaobL#X>gLNu0TcAZlx!k"
    b"Z>Uhv<U!>zIe;%aeftE4#GS+@u{P(5YsfcA*_1uWP?Po~k<ZhVLMD&P9&eeDU2)5MK9xu|VM0W%Fb^mn?+CUe69cm36613r`QTio7n4Q132k|7"
    b"pNydU*v3E4@7)qWv$*r(&e46FFOm7?LUUwi`+xG{Jf=JfkKk2OqzuUJNX*K|<;S}PJht3q-bA+P+r5()lMmXZ)H#vzhLVY%QiiOvWD5zj35Na7"
    b"T+Xfv%Z2Bur<BQSep|s$&o1Rl*11YQzn`c7*^x5y{7}wf$?R)uG^5U44d+U(AaUxodJ+<+(ldEvvPnOeGcs93o~<`5H%hcpYkcBN?teINa+S`f"
    b"1hgDriOKnpEdNjVmNsU2<n`ng-;#(tzP!}z`Nv+$NuG0fm&zn|D%`I<slj98Y^Q)JYmx?L8Ds}1OgxZ_?5)RokxL5@Nh&@6oK`6UXUmGbDZ4uv"
    b"UA{We=F8oTO=T+NU-s@0xTGyfel~E$>DX3}%xwyG3ZH~EuQW$m7KUw;d&o7WOwaD?m;L4S=P1d!oOqHtF3T)s%bizu|0;u9vY7{*jW31CGtO6@"
    b"K6g)Uky}Zc|0d|Zd8Nr99C<D&C$DTgt7s^fbDhcQbBtzxNxt&va>(RWBxK$yn<Oh<THaWas_V5K@+R_ecFgAs{!~m>eoLrquY|dr0e6q##GpKY"
    b"{JxNt)t5sl;VfVM9#<g{m_gz+WJ4CGl+B3+Gg9s+;^d1RcLi}IURfHa3hS@{MY~&amFSRInu<27d&_1^#L3Ia5-6CG6X}xMOI7orvbm)gn^eMD"
    b"gwSM9<vpbi$s$&bfqSx2F6q~1FU>{)cbmgYN;$lyvz6@A9g%gArI#n#Qo@%198`G#d74S<5+f22QpzRxx3W2<0VyyNQLUfRN;Xe1F*ljd(?FH0"
    b"&C^tY9$vMhS7DW?KJ10z%pPwdR_<2On$49(kY{r^#+><wbIYoPh0RUTIHd~GpI3H~bT7xbM=CYXpHHXd@2^mytoiMfVkaxirDVxN0P<m}VDhA1"
    b"asGoer0{tiyj=iZQDTX8lhFOSCRuL+@6l8U?v!|v(09V@V1sYdfFu`r145^adr09#E|6GOdg|~Ti&ukmc7FoZ30rt_(!J`^91p2#l31y)Pi0Qt"
    b"%_&>UTTY0YtyZ%~^Od=+Y~3T*nQM{Aq(+8hUXqImA2@8vC%H}TCzq1LFpp$&1SZzy0cNG<?D-_0`OM@z35f~a%6Q1*5cS?1Sb!2hha32;&J7Nf"
    b"MK*z0SssZG$&TJ;lTQA8=sX=Bx%|i7$pP~l&fLVFRL-K`r6$jLd2Bs6^W6QbJKP221fEAek?@=Eb-pLtyADYL1nP9Uf*79l;F2xmX*?3XyiVoC"
    b"kOFTBG)a!sVS9siK3nYy+qjE>-Lf+H>)v&w?DREx1t}J?#j@)KcL-U6M%GNiX!4$Gfj0?)V9RHfIk^D&PU|oAX7XeESt;{0!@I791Vc9apA!YM"
    b"GDgAa)Om?|IlffZEp~1=TN2%t8rjVrZ;R3_U%+o(p$h1f)+L{M<@Ea{w|B(_l?7j4wC8ocJty*lS`;5LwjAavty4*yT`1yu4>_oWwA43}jkTe&"
    b"V+4XkP2hoqK}0znL%Z0!<xI(z1aN}u_Enzcj|n2#(W2shf%aZ_%-z(&PRJGId*-vj9~#)jlO!4kK)gU_ZateOr<z11*N`~x)8Jq)OmH~j6+xFm"
    b"t?SNxCoEr9x})&wW4OJjJaj?$wte1~a9N>Q@{fu{*vcDC^mx_ra_HoVSxv>sQ~+5MIj{U$PTDNw)+<u?gbw(O1SsiWR?iFPzQyr`958iGj<+#1"
    b"8BjueUakB@oV!6OIq>eg09Gzz%9aaRNt|<aIVt1|xo5TI)%q-l=LhnUDddatS!!xAEsHM)up>l$Df{>oHA$B*Z_-!i-*YIQD{s#$mlmYrU1;7E"
    b"yX0$sDc*OGrXqa0($^~o_2(a^=b2C1axIA`S3k=yC+bYVaNcYVBE_}zpeKKBGx>hL;+c(T`L)xVS(Q}2C!dw9GY3OTevt`m2+vbcPRo2#g}xAs"
    b"w@3g05r*B9H{l^!y2EyX_9x6ZOW3Z>HhA+kvr5znHvpt%*o64)f?{q8n4AMECy=@<JN#QEdE#1g^#`btygU(49=p!Tyyd(si(k@{)#XtP#b^@4"
    b"*BQ0%ExvO=sL%fZbYG#h6!M1+4&%J?R)<ry8ORBlgNP)MX#^w-cp>8&KOpREcE6t_U@AN2)kclR38>&t4SG1>)pCi1686ODR6KI!B+uQZ(gJw$"
    b"F43K8<QyNM#S8qC81ukRavUB`2l#GoEZ?Q@$f25oNQ#rpBRBXddHUG1`f|PSPia;%hNK2LBy!PkTg@on*;kYWcmuZP-j>c@7&k9l)tL1#;JP_a"
    b"UKx0vW0%c<TaO&KvUNzj#5@OlyI8|<phGlU2ZDB!#Co?mTyq8ioF0t>X!ZT-`xR=l4^KPQGD=>fVsohGkNQy`bUbe=X<e4*(7DU+=H=$WrX2sv"
    b"1M^dGmse@pI%}M(7Rd4ef1Yq8)tb6T?@Ur@ukP^1M5;sv=k=c#pBx)p4}#q#>xW_srl@F3QkwUb58i-qIWEryf+wuzt>ig?ViPsr)oE%T>m8ik"
    b"6hk7?_y7okNV<U?o~<B}m%RSB@wiZxe`x-mjOet<@*?xN3+Atv=x9$qlC70WRi_Z{m}UCui`>x4*Ta7$3zl%c&OQcL=Y{2=tRiZ*s)iJ5aJ1BI"
    b";h@0)ziw~nl4Myh)9VuJlAt9qmTdVE^}X1T+s;9!a8V>`KY6IOl``Sd=i3{GK*M=~2OQ#Zu6N&@ZKvfyK*YSk+$;3zd9;`s1N&apmb0a1_R?do"
    b"E9NEa2he|Ce|AFX#w2QPAhWOSl6DWk%DKyAAUSQ-)?I?xyiZ|ZNRBp4bCrbD{L3M$)4t6f{(S!M6tYc@z9p^6p&rjlyum3+4dg4Jm2o!$Sx!gN"
    b"jBe%AYRYk?=$7o}*Snc=*xZgD{pQr2dB%IYCUU+h1-!JhtlCSy2}8BFPpuTqG+Q)>)YmR?0wSO{D>iZXP;R&i`F;`XoIhE`8VgAUKIq-Cilw}T"
    b"L?3_NZ{L(E&B-Rk7ZBu9GMK`@?mq8ZnV8L#>=|OPy1~}aWBK)m^t_blQ@)h~*8jFGTR`i97XvyItVB3pnD;l8y00WqzMUtQawt_qLbpm$Z#6fP"
    b"BT>U61&-&FU6H6Rl>=y9B11~8U1(?xmOYb`r#tYF*=PYzf63<0FW6Cknu4O#r+r??S>~2cZWFoPgB-IbkY{&3Ck#BkUYe5_1u;}9>-WEHKYUFE"
    b"WjEOv`HEX$5=B9cVnp%{P16>z_DzzY2}ROH-jb6@U=O)R&&jNeQLG^w{?l~cH5QJRQ7^<%qv4j#Y0(Z<TT&H}jzF51dR$G<WR|-Q{@B*Ra+O+P"
    b"n`NozgA&7>NHEcy))EbM=xviHeZCv4+&rk`?(S4e41J>qkKip*)Aq^h2o;;P$?oRFE^KH?Jwi-AR-9kym7ZDd$~B*`qPvU|ps{EQZLx5M4$Q9j"
    b")y>SRzS~&GA<17)Pyysd>VcRb;fBg5`O&J*`Ge<?%sS8U&LYgadYYB*pcUQ!oWMZb1e|w$?$9GvnQQ>8ui#p@b|L;G10t3(UkJYBPJcNwUwjMI"
    b")`gcLZ@g9E$u`d}x6^INEni)){6!b0ud@*1tB0Lr`~dUW(ZHEYRhea(cd`}GIA>e_N`@PxG8^Dw{d*tbc4=*)v$T65Gs+guU&ki2h_I`dv?pcB"
    b"gUHT@Dd#kvVDGzSNs`_H6w=H72T{UBPl-%{r_1}<<gbY%17xK>NjZF2#VyF>b<efl;e^|Ij9UAOPMtV?%2PKyt3QS0zV}vy#_XIElBIu|Pu$f<"
    b"0QV1M(sDhgclJx}8@8Osm-A;fqkLEVz?qPjXF>0BFeU5*o&wZd0y{7#x49RZk*JHGc`~O%&33+fa^7Hs9B+#Pk@w#ol@d#wEU^Q?tIoldz_dBk"
    b"T)#A76}i#^#0q$)6{;#O;QQy;%&`mlRt!3kUcKqOc`eI?(e@3d22!yCK~nQn_@8Y$CfeSrM4hJh^~8Mh26f4z$U8W|D~G1jfYtUC6!h|C&7|Q5"
    b"SxAWpx?m5YQeI4U1=>i~%+cPIB&osN0_jG|)hcAqA^>@SkXwt~IragwX5qF&-$n|uUn}fM2F_N0?<S54Gcp7xa^6T5Og?QC-}@8=LrBoM7#LgS"
    b"C8W00r3Wx%X=Km&B^l|+E`kRgszF>deM-eyUcvLLWN<c|4=vKOi=lcgw+46$Iw8lE2%mbk(>*qq1(Cyw_oF8r)L;K+f7fX;Byrw7SaE_O^MG@1"
    b"@2mfawUO9!OMYZ*iMCMr?bc;IyC#!0eJF6ca(O(roiJ_VJn&n$t36mv*6DQ5adUeWI`N|?Ikf4*$FtD1@YTA9xPNMD;-}?Z=9-fz7MT%&KDD?o"
    b"m^cD9Uhg3HtM!=$J-qUqGqBIYfoCOkspVZ9TaoYFNwOG3EmVipi3(Ncl4CpZ>jgpLUHHc)XMok|EO0_V@@`;6iGn%IU-!FG+T=TXlH<hWU$?GZ"
    b"J<A}g8DAk82TT^~<@wEZCfiA${&+D4(d@(cvskbQm2$d{SqgelUDFHQ=?2NwDDp<@OLg0hz&F}kEtO;k3uxPA_k9whRS4x(<ZS*H12NI`fx0vo"
    b"hxwmn_MQ5F8o7!_3r0VpdCR3ym4pC-XoY=Wd+n}u7W8~TwyKBeZ^A<9hSPD8jlSu6plR4@NO@=8!=(`~`PTPnrGtW%)u;(_p`7FaCbIQ*7xH*&"
    b"UQ5ER*}jc~JSR)mKRDrOs;y}7VOi^HFYs?xjtWw!$Dg@ZTL=<`%$Q3ZrABmbfqV4I3QlI<SUd^aWxFIEL7SA|iRFT6k0EW=+y4op=m3v8G=~jV"
    b"hU0oPJId1j^oU1;&nIxHc5m=R;u`=lZ|d9BWMB{sp+xmv129iJPyStLXdyjkjK!Ld_e}!mwR(Rr3+=%a1P+Is)OlDpn%vw<=(&oLfka>3*#qMa"
    b"(QxWK48L?q+%7M$?aQ2Wj=j4*#_Wb<l2}r!_|HpJaLGaP1qdm*qCAC_SsX4r$*e}rhZ-j5fG=!GaQ07kIajo`m;`BgHqQUgp`!+V@x!#U+Mg66"
    b"6+IjN$}BzXJy!{!kZA|?ZmFJ{C`lj=gzeW#;%I)X@)`HhPG%XUlA|Q*2p`%uU*F<q6M*SX_|Ei3K1lM}{nUyj?*XS$fvpwi7QR%crxGe5>3Z7$"
    b")f`G*57|1~xk5oH%3Nwgv5eLmS!OR{K`Z_&AYtg*3rAaaxGrx`psmDBt+}=yZ^&)doM(hZD)8p#-opAG$^qyBo?$fKGNgsKfZ1AHA}f7G8!e4j"
    b"L7vr}xRuHaIGnd|v^PHyi4q^KqLj(iuf}`_-HUQnqBZOQpqi*<$x0B;R)B?i_x6Hwqg%gB!yp?_VwMc4$Vt{+{;Elu^_cBFwp+FCrD=tz8}kuX"
    b"e~GaO0vetO9u3$p&dqZagU;cRx1nCO`+Zk#cNXWI0@GXG>NeVTg^At{-%p)#;s%sH2xC8R6!-R$p9HvaD2q^ugL<e>nP-T_cWwtqB|o2skk7rl"
    b"N=CErTr=iJHc-M|4i#y5o&>%HJZbkDl0u-Kp|ZcLNiUuuJRMES6NU8wUX*my;Y0(ett&v6(9*#6l$s7epEKr?ZkE;~N=gCBDSWkC(Ow0l(;50`"
    b"GvGmr1kJHaKg&b^3aPjamp6L9pE#2!nuL4<K*^<bCVOn5ekGJHIuxEQ=2z(_u1*foE&&dn90&k>%XFV>l%4x3%drHH7QW-|2j~K98XuTSXQ3ih"
    b"84j}C4QWyP71amj{nCHdcgaED%0$mYvY!3#JdrP4Fh7jg{L|5PH&S?R(V8lm;oVzwK%dn;0K&Hj0p9+FRV0gt?jxYLoQIxhbtL0Q33wsBx9D7A"
    b"!V9|dfjtjwiSlFhvhwA~eK`K`9So@~F{zG<L~q~`Wd?kpU2Z#3by_e?Qi|a%o}tU$ZN=Qsm^{j)e+su$MnaW5Bgs1|7itD*^Z|!&MSzE1P&Oab"
    b"7;u`D7=!fcQin9lFlD(%S+X*<L=?Sv1Xvf-5-dl<2H*aq-93eg4%~1%UuCzQ5Rm*ChI6cwH)q*9+XokJ?>?~`we|tN?Ij4m(D=k`^c?@}RV!CC"
    b"ZZuX4=IJLcaH!0M6CBfBrej~~nP^V|05+bRZXr}vezl`CpRK>!V$&AZ18FB$m37?3?(C3>{8J8*MxY*6gBrFGwm>^r*;EMbg#}7<(VEthXpafI"
    b"W_q4w2kO-co~sG}jRO5yjk~V*Teu2@|K6n)7CL(y({j0A$t60{yUtYUo25QLcJFP`8qvpE_F!UX)ph@SdQbCqfk~?b32-8|kFvR^#<*I+6Upw9"
    b";cG)VWHCyRG!kfF_RtM_8<dr!?9QC5j++59`5aR??l42WjZNLBIe;yjHIw58p-pZI7AOa?9pS^{yO1BwqF_o-&9|XiDm+bWa%wCnShW#O{qPTE"
    b"Rp)e7^$P2i1hodm4sNq+*JGccEtqH)&R6!c(?WgIqzWTuGz&mtO&saTDiv<gd5J&D+%6$nfZhF}Tqp^%QYAyP)kRa${D0^YKKbl*wmqBeC-HAH"
    b"L*koCX<wvD<d<agU$gPka>q7K492=d61hMpiHX-yM#5nOL&kCt-k4)*H2Kxx_Mi8ctVu}m{B2C!G@z|h<!kwt9BV5;_9{8rhQ;nn9Xv{2+2N@z"
    b"7#oqNH&opOr9l!2SjE7L)y}rbtKh)S+~EMw5WJoOc~uZR+U3p7CvijG@<#6Tj#9Y<jFGkLSUL-+OUXw$*3<_mf8I(PVVA~CBGX|bTqO+8)Z4d="
    b"IAIL|O!b~^_F?Unkder7?JGtr0?-%=-XQfSsXNNM$M@~eYf-c%d-uY!or}f{Pvq1!Xo01Dlw7!-P;ofV@tW;Gyre2;&y`CpFu*z5+r$wX+22;`"
    b"?|}ri;@9()nrQI~*Jn#$^s#I2=1ofKxtAA}6dIZ=E3?yJ$n<FKR$mx;c#e)Vxax-?CD<Zm=N)B@Y}TPl3?Pj6n@Z&XRDi-YbV?P`MH^UBPpN=d"
    b"fEB(y7s%|{;YJ$uXN4fQhQ+N6Q>dRSCAk-wU;{(KZsak_zHBX+*=pChnQPUEO=F;!+D{mzh208lC`oQ>2buHI49Q}fM?pp{I8907FLfeBA&1i9"
    b"YaY!!sd98<v{}Gu`?pS}2R7yx_FUwnQfu4r%7dR*Rde{Rg?2o_wuxReYkjn=pr@5vn^rBgrrhYYmWzPN&z#9$`3OT;Yx7wEd?rnU65s}moYIoF"
    b"2^IbenqS$F&%!|^<S(TE!c+S+^oF*eiZS<(<<^A$(2`6#EACO1P_s1=f+ysl@9C+5n=}RzRdJL$qZMRvwxfjbO6hhHEiq`%qtO(Vy<M&vnc$fF"
    b"LPJk|@`QSaAM8&hJ{FfIA+leL4v*AEA(h|T6rHYJJ&LV5oL^WgS)5~0O*}NDRJqT-m8nAxGRa5!V1EooO^2zKu@$g`d7Mux&vPw_yNs)eXFC+4"
    b"8hyKJY;~NZJ5TE-(LR@xL=+`#BC?1-S-@q^4*j5#EHFQ873_(eGB@2ovx;k-PghqLHXg2xyY|^f^D5kP#Z5~<XMXa4IV<YQ5vK5K4l2Uv0#Y7m"
    b"G5jgzsxQ-tqW;V}6Ya89N_!CF3w(a0NsjuXS|jZ17du~aHvxsxRm?>=v)u><#qS}rn@2@f>m4WT39ojls33T6js`%CPRHd$#9Z7J2^Q?z{IBvm"
    b"=v9JiE`6#?^8D0H@Z*!D55Rwvc2~aZLkL8s;6*~y9$@f57(03~j!4K+ewx_vfk9kt^`G#J(zf(I^3Oecr7x=hZEH=|V$qz=vwTSw#{^&><)7;Q"
    b"e5FB>#!-?sO+ikF#OVKRD1@_`*iAd8kH9aZePl2B>H*CLe*tZmDwj|VP*SdnX3cIvv{n+d$Wjk{nZJtvaBbUC`HHV3_+RZA0=<Fk-(4=Xx<!M%"
    b"Wdv&Zgs%4;K-hE@X7@Z|<PQ8U3Hz+nAu(YV7Sa&ZM@?cj9n5(^)B)wdjJwyB{HCCooZ1QXlw~zb#mA<=X2mA|76({P4oAr2xXYM<zhtAg-9sw}"
    b"%3VsrJS3TiUQSyzS>>p5`XmWMFY)vK6#;znQj*NP?SSN%y6(zNtpl~ph7GQ5G_fdv`6u0Ol`Jnlc2V}df)E9gHp5A9lf}`p>3!EpEG?}lBRlk|"
    b"p5;YGLp#OBPEbj8A;-!ocqq*7Z8kXQg%wy!F+}f?J(EhLNaa&b91%KD@kg*B1$`k}uBF5yJrm^eyf1_yhdSnMme5;8TozaIXiR~3RMY&>=|aI#"
    b"EL#4lUz+Y*Em)@lN0M7Th=$(pKdq+xE7uYca67fD4#98g;sCt*VD#D(#&?wNg7&rse#p`x=1Z##s62}Jdpg>o{G~XaKUwE(DQ>veh=M(rDhj2U"
    b"1$p?9<EW6u&VAA2D7d`O6vzs^s;iyG1EcPxbw*QYf4ENsC3q>2zjF7!*7}F%1_{1P0Ur{P>`tvC!aT+In2Wc1l;dfeAdTe3LxYi(+sc;~XK@PZ"
    b"x{nX?YbEm8LT3-bv1pn3Dj9GI7%Doof%94${47%HhD2%2NO>Bppw;9d`eXm(-#z;SAgD%q7WwJh7vuX`1Q8v_Pq0lApui$^J$fU#zn32OQyEHA"
    b"XvqbV`^OtaZa$#<kWR!{0)_rG20V%XXk+RG+&)+gFJ#v;esM)l2-rgSK<<cRt4td*(9{!W*}7x`yI_a7orw9VCBQtB`X|SdzT44N0ocLBBzZqD"
    b"QZTf$5-_;*o@DtCV1=q*ps{!7YF|CV)^}BWu~o&7x&2<{P3I08v5?$KC(Ux5-Re;E{QcEVRs0-{dtbLM@zA$;p^ksT`!dt=RYQ<DQSb)ZL)i_Z"
    b"`n=<4IZTi?=eLxrVh)N=TfB(Oa+>FdIA4&2)-;rv6?|i__?5lePgCqxG&{tT;bw2_=kglx^~@jUDzC72ro(jXi+c04L#7j)Yq+|BhA@NnlM`xn"
    b"xS^KCsHEXv+g=ujJyeOr+g|`bHVEfKFLiY`Dk#I3g6YwZ)Y!>qk3v>=>(^CS(;lNBBMT)u<toLTmdJQklKVXSvk>;DWSUs2M5XUfGY+n~iCE7r"
    b"IQXu3E}5GIJG<SJvk3?a6ts(v#ceGo4(<Iet>I7h@hDO%%p^`k=R*s!c)>V(m6QTM>}+QRp)KbUJ}wa;Ad!u<;=FoKm`gdHQY+<?SO4lyqFkOh"
    b"w9Yz3Z(GU01(SFfG(7E25Hywq`L$J-D|5v7zUx|*tz?-Kz^Hmb5tVJ2jY4@2o}tXB5DP!+Yw?a6`oC=CBHBPv0MO(NW|AOpES!ZUfW|!fNbG(s"
    b"p6jZrM5Z{%rNF19ZB~-r=OKS;MoTK{$Cj84nLQ8vdfMnf(04)*ppkn3Dzi~{3q8k`wgiP*e^Pr&Nk}<=5e<G|0|(hjvXxb_vIezWMLo??s!~A*"
    b"KB{QRFXQ?<+uZqH0&!u)vj#3%(0vUgYp<>!Rs3A?L5bB{QxIRDh1k9aeoKjim=yhoI;i9<Maujt3RB#@xYW)dAN`PDqSk}9XIWcdftPSeCt@7M"
    b"JB2rD@v|@RLB+>EM}W%i)@2YO-`Raz{`Xwz?$fL}XKvpsBtav4use}V0oCyN&ZgAKvu?8Y++REPf*bdOO5#Wp_I8*#s@zD{UpahS21bR|6%k3k"
    b"i`CTE<U!QYBF#f`SU7H)E))LX5bFBhCDF-do#?>!8`%v5a)aMfu=7-qjuAVngt|#!t+0O!p#pD&$)l=nf|%PwYzbG14X*M|lG9$;yH}<GVUfCv"
    b"p0zKyO2-klzgnZ{U+eWq?MBywq|ufDyQ;2v$dKvM5^2*N6*XfdR+EK#&i2FN%$01PT1vlCmBVa=3B*3vV;-m(VA!X~XLh6ms@@4VteNE5vic;!"
    b"=&(u$kX8lH&Sp&n;>eE+$R*|GmLR=x72Y<n{ku|Igl%H`b<|V@lhvr^$i29)+EXY72r#P0zv$u6;ky<S`6~=?_KLX4@owo<0xpsxF2v%m2`zki"
    b"%723aIg4ORUwtZ$%3+5+B;odAgo^o9NA@?pp`%LNmT!CMJ5vix*$>dWF!ZRMZfdXZN88PoQZ@tbTAgYq*4(AODkVndpFQkkq62el(GfsYbe>)P"
    b"+2@JCR7fedbY`U0#RL&r(E|0EHzW(jL2@pttjboa`B+vYLIF%=wYU<O&~cXigEV@Q&TC|qF!AYSyk!kzra~?D%ONAE9VB^q=}R9oMh$Bi_iX3S"
    b"*5_-ItcZ9VlW5SY?Y%|^4Wq>+)XD`RxxKvHh?LWmuhIu%DfR<d88zlu!tcY;OiSlsqrW$?^EvfTA+jXgnN?5Z-z1wuad@GY;xmg9N1LE~jRoWj"
    b"MHMd<g20kD+uG<N<F4vGnJkTayR4WjxdPp!OAmk?A#3_5xjicilU`|=M|lwuNGocUqgl*j#tXO3F&6OWB#V#l#Dpx1K=<frEM+d$9^Pz;IR)Q?"
    b"`;}arw!1!3ZGg9NENH&!su!pDd(YM3!&gIz#Yt1dx)z2lSws1c6Kjf!8p4l%M$oswHClna?q#?o7{Tv(6t~yV)&^@ZBp$`{e%oB^p`-V%HP$F!"
    b"PnidmWlKcKbAjgAbo#E^Lc4ChY7=oMr$>39sgLx3Zav%7{d>(E6vIb#hl+L`iFQH1Hfi@#(THMB%DuBy?N#5SgAqp8Gk+<Eo5l;2Nz;=}##T(I"
    b";DU9*qXkLVu~;KF9#E*?WochUk|FoiX=7-$h#3eYn!rx&?^$|HY^M{1rpbwGW`Cb-V)PQQjczAuy;cas+UB?rG<M8kRV-63=!@c=bkbP}Mdh-#"
    b"uc}@Io%O$9(zK%nf(kHfKM+!nW_+%~^F$^vgYy?6_N$3^6U!CG5J^b1)jEu8a6Gw6(AVyZ8vmAo2xhNvrE-;Bibw5cVc)B$%UiB)^uf@%B)<5f"
    b"Dljs1z{p*DGzk|D6N1vF#4G7~-ABHgWbz`fbvQFPsf<FyHhaEiR{70TKe(WaYW>wJsw6`clG;y!<B;bIomb&g?G_!=!etN>KXme{33oNmAa2}x"
    b"{8bc1a1Qn;A-pt;oln@^-7M~*v3(jbQ~Ml9oJ;u1^_))1n%g*4k#q__V-2gj9LhXM#@>qi1dYg(t@E<^2GgZy!*Q%2qFE9559A3Q(t%_t1?M56"
    b"c~3=u^*WEnD_ktz9tp9DTi|@pO4|7pHQR|p^nMkpHPm34RL3)tyRX_q^6HxQ)IFx6mzS6zX+0_Cs1J;T8#pDO+)#N5*J?=U<hZKXZ(@BjC_?lu"
    b"%N)W)HB(_f`NdmzMVz}EwdktI3F`BW7Q@}yZ>hrXTS{)5eTk#B5d(@m46jO8Sa=~Q=_yQx0EY0pb*pQq-c3As$dMA2;B?9&C~MjpQrgP*JoKk9"
    b"^Z<wMiyKAB@Y-ZmbOJ1w<%;_JATO`2i-HJwhmOG|jh2fz&uXfMprH)p0g(+u952fJ<QNc4MrFBm<>t)A-Alcq$kK{v-D8pOr4|CWaOlpmvQYOP"
    b"*+ee=WOAbQ^l+1;={m$Z0MS!z+$E1`Es*`ErLK@4)xaP=JzxP=Ijn6C1kmcV0ZDKBHlGhYM2{3^8=o48EYc9R!=doq!L$lEb<NodeX)d6v0~GD"
    b"md>@67Php=y<jITz*?D_;4fHxD8yB+Jqxae;wz!b_!jA(vM04cFL=3p#_ExqD9)H>m6oNC-ZWvX43*%C+|pTPf!(t*wvY7kZq@Wd!1#U90-=gN"
    b"H6_#re6(1)KJxHo8HcPzlVR~?PO(oLv?}o`EZGGtyu}k>N%K?(_c@M{jpT$4@nf;ei)u*%>KEa()YvR3t<ukLFFpI<VgcGZm$OzmHhi_5CFn%;"
    b"N_ucVS*TRzto9i$wpIx2AnK6-!IA!v)yV51o~j5<K$2?Buv#QlAKk`Yd(xw1h$46kWUL>~5~Vq^(73>>5TLUSls5HY0gB+|zlYlTE&B^4?&S=A"
    b"mzMTuho!Rpt4?c>&YMBpw_HTeZZGVHw~#Dc;$Gz}N><m^JbG%6S{RNt9v3v`UF9$&?#&AQwCQyg0bP8CXpo<>O3{_;wx~Viq#6>TZ@J*;>YufJ"
    b"c}si8q0nMfUm;8&;yu>_v1aioCKk}5R$fX!kjQGNBV%E>ecUU`gF0(PR0#r()v0B6)>EQdtI-91mMJ_mG^D*W_qvexkBg<yq&Z_8pv7@l)QvFp"
    b"l-5?61%m^$IK`4O5-Uo6)4T}_nCggOSh@8lK2NhR5_LG--Roy6C%0YpdaR0aZD-p>4ES~nXmxL>>T|G=H8Vjx%M7W|uT6>U@_U8CSstX03=_A3"
    b"H7q^YYQXWJAgwdjUe*%98ml0+s<d}2#VQNsD%-`sowcmFgv>0e`$Xx#x0X;fP>{OG29g=TFBAE2o$CjBp4&akpBM|j1E$tm^+vq~x71kin#=Y^"
    b"Jx>mO)BzPxX{$eb+oeOzfJMpx=2?q3QO0MSH4T2HU}ypjfiFq;vJ}7ok@Xe7=dfotVVCm>W2d(-J^t+ZvSDZ(yh?v`?F)ukF8N*@@5U;jl$&q+"
    b"!bC#K4=z15?BuR`6t}xt+0>2$g8>#&mBxX-eYAE^G(hfU3;6wG(bgaA%)7Z`h2{B-x6Un3>2u4Z)hUo<zE(d}BJh*ees5`h`VaEV?XJJ^^{wN9"
    b"FQ=!oa;n!~VdGyf>?w(1R^)k>-e2RRKm1BY6kD+l8c|23_4%kiO5*!4#Z?RSpuE_KTqQY9fv?`Gj^^ZpS6w)fdRPuD-`!C#Mq|z9{aW_Fr8pq2"
    b"$n?uWRS^|qmallRP?nmwxQ(wJY_1vH#bytPt6r2uHMkBsaZ7CRmOW-0umOM^>&819?vnAe-CZVHfYNihN033b9gTKCvUb_6rGO#5Lvp{pSplNJ"
    b"D_xrN2iN}9j13ruz<?iE`jfUR10s9=tCa(n4gxSt<|Tkc23s8U<oXyIfV%c|uks$L9aTH%pRWk^lngxT@_|yVB;aDRtR^*G3NHVXyDE<rQw33-"
    b"FZWaZXbqGZiIScSxJC^Oo@HNhFZO-88*Kpz0DA9z*A4~uf0xfgzvCmX8efs#aL5)?6Ecpv{x;wCY=vUDj>f99Z1?p#%p3IdBfG=7+SD3HF`tEe"
    b"RX4~KL6F}t-OH!0gEpj<pEeN`3k|3&onWOk5aqGDslus52{5@>K9$-oDrohKuYT*fI%~)@TyR$-YS2Pzi}mkJRNiW%wGI%Qpk^zTI~(l?8m@M&"
    b"SXi<)WibFGLnIjU=ZFURUcKz*OM|$uJZ2PH<r=0xmWRb(z<%WcGPkD$!>v|?o;EeyD6!kyD+($DQ&yFf0`-!3e!L!z<(JAW@mggZu)NKH_K^XL"
    b"Sqdf6E^6V?TFlquTQTRuWJ8!g;l*qN_3K_;cPR<a$ww~^PN3~ye@@Zf8n#oJu=4sC_p*!WpU;0LeK)VE?3-dfGB#Dd<CG+IsG|V)bxUDOM=PYX"
    b"WTD>uvYc*Kb$`^7i?(ajcBoDqXI)auK2b_6r5{X|3gxU^w8A$j!G#~4d+D2=JXsmWbCN*Fgb!-us#p1`>Ny|vq#87Yce9#FZ(PLdx~mG{UQuFB"
    b"c_?#<IzS#f<Xe*nl*=%?(7gr@2i@yh+z0PTOuTCYLlK+ELJ^N4{+0$m`%NY0Inj8;ZzbL!OVy9&P*Z(9ac0G7gdufauiy}G<{OL2Lr?csD^w*T"
    b"sA)eIm-bT=V$oO*@MODcNwnnYxG6Q*W^Khne8t3Tbn|VEz&gz!1okPMiQd|ozRR9<wBPua?u_9v3QaHyPv~sd!;)*a%3(!4!i=aqZkGR8oi2Lk"
    b"S|<(8S&Y?#UMLO8xkj0Ebg%JJf{|!->pY@ch~iHhDa*W?|L7+!^6e?}eV|ZFE0yXDHj=%A?KZx;ER@#y0Rm*3gUff_^-Ak;rPh&Qojs!go){ip"
    b"7!XfVg3*%{U$_BP0-cf7$W~BwWV|1ZLaE()Nr)R7lUZ0S<g4^qrfm0eJGm;t5VCax-jb^AZ1iM?m(F&KhxY64Tvek;9jNc6iqsmcJ54={6A4BQ"
    b"GHZSEjvwRh$46;)RI}igX-DgFy^fOWack;J`A5^nulDN!k2Sr|bpqYhsV_3Vb~t$}Y?F#(H9twrQp@S4X=N(#tL{1quax`mF<}vBm+_k7VOt;)"
    b"{JFQhz?DKmK6)!?vk1S~Or1n9k8?R74eq|z>ghh%V8FRVr;?35IRMhEaS+1UtD54X*8<s#gN9jPZQE)GU8~<+O#Hj5BCnKskoSsK&(Yx(Z-p7$"
    b"9TkCqP*tdm@a7h?NN-G7Up&L|yyakAk{lS;6ou&2AmK}qGp$ti#GJ3gKe!uc+3V=62?!s979tazDM`JGU7xRgPz^J7Kw8Hxca$JsgTv#guwa%{"
    b"bvBzp(5V_<Ni9i|PU&&_w#)5FKaaXW>Jc)@sN<*d0*!ZcaD|n<$xx>Umz9oPCHHZgi?2;u;R$R6EMhstsm@hu3)=(9>7ck?+`~d0n3^n{4;nl("
    b"K=7?l=Id_!(YqW159S#F0<?=B_gI_iK<5HWl(95dE_^QFqJ0i_hX~?)CO%B)b6HD6Ye*IeUN?@ii`d^Vr2|+;eq!j_j6XGeh6vXe|CA?V-gG#L"
    b"MU956JU+LM0Dv!$SZ^iELK?B7VIl)nh!CtfHO;(E7)cjB=+kK?a0@~O4dJK79wsxFh!6c&Z$vxgQFSUYD-mtd)n3hYFIUf5-vK=xhzLqiTR50-"
    b"j&!+PeWWzqlLCHq7zHq30l)S5UG2vkx8bA!FIAnT=*tsv;&a|j?dg}*tYm4JlkG9!KkV$p`Ks2Xl4V9E&X1WI9#*}c7klKc1u;5#J*KcKQlaN="
    b";dvJ^iDci977yoaFsIs?i^Y2_=cuFjJEyutjI+M~ZVk9wi}rS->fKBU!$ed5bvwDted%da7xJ>p_M=An6*>I$1zC38P12Cf#wX%jJO8Y+f@eq1"
    b"GNB1rtpK%}T3stOMxPh)u77H{S(=?HhtZ=3xW0;x_Ep*@X%f>2E?mWk_F5kC{Of21ago(N%e*>_dY5hG@s_#U<e)|ATl2QzfoDIbu@;nr!=kmf"
    b"B!HYKh*@=-ZU8B-+(WjR#1?l1f7`-qoySSnqF(|@b-&-PdYcTs<aeut&mSct`OnKv!4Y*+=GHNp0&^@{F(1jZGmpx|H1}t@C+R~aY9c3T@DW%Z"
    b"d<zc?kfSw{W&(<E)SN-~TRw25PKgkDp`4Dn$iftwWbG~MW_tyA)_gr`4cgWz-ud4A`@`>n&L$F_9BKACv@=7;h^V+gBO7+uJ+{aWcU`9DUg7~*"
    b"W91FpfJAYs4Yq@X2DtL0uJY1Oa?7v$M@@3vuX~|yDE-2@t8EvSAx+J7cC8kSZH!EyBN;($?y%E&q?QTQmeg0Z>s=D}xj)PLLK&kRZPGECUfz&_"
    b"yO1C4Uu&6mhsJWW^%&Jt1;Q0dNWaNizB+hSl>}VyBF}1ow30`2MIs{fbHjJGmW!zA09@ZSzr`fS2c16+s#<Mt=I@s=?5?F))X~QzzV0RWQ*Bh;"
    b"(AF-eke@sZan(y+tAEFFf3~}*kHhw>-5e^&;}cf{3=8O4)0e)*XGOfY*IupjKBq8!_)8vKKXqAgUuKT3YlT5VK%$%aot<@nBY#G+YN>Ek6!K?j"
    b"k#WhYoTArGg#ZHuZtI^BJnu`~a;-uiqWq_7B%fn>RZEZ?22=3`IsaXkvlZ9t0j$jGOeD4xJSV|TRSv5H+5O$6-4asrpvPU_NhGA7PX)#0{_?<q"
    b"<2(yOy6auiK0edl>T0#rbo9>Z+KaW}w^ot(9oIkN8jcD+;nw!Pj>5g{jBHW3R`rE-szcs1Yl2BzM=rH+qc%vHs;g6C#@(v&9?O7>$eFHju7=7i"
    b"#IJsBm-7=JI7^@iphiOq?D&2swOZ|Rs*tB#ab`WULscpb<$!f8a&~FoN}hXB@5v+4la1)$?SYG2PViP@2I9um-kY|_&@(!*mvxrjW{|f+MdpV}"
    b"iz2*CQ1*tmk1*_EiSly#@ebg}vz9V@&-9PmWYq{pK&@#DT4S&tGd(Ptiv*C}u?XKD_o+e|H7`(fTDp>j4`y>W{#X>Bdv!UpipkcA2Zn-2YGjPQ"
    b"x0R3T`jxnX9^bABzyl|sXK0BMb@l~4>_usHmg>$um;1EutJw4@=7zJKH?%08O6pQFWqfT|aFJUMqcFPi7&aF3gxqM5C&{x0R%;!TBO1{={w#5D"
    b"8D;6E10apiz<sNhxwgF$+PiJwg`Sfsd~zSNBHAFqPh<*p)Onts+70QVF@xAwvzvB71gs(9-YF~v;Ng1^t%KJ4Y^kBsxQyav$+fNCnfX2?Ps~=T"
    b"K&h5AUw61H?7gcou3Ecx*jyI0jAcL{+KL*fq*o*EB$7wV2$>5rbU>4Ag2T|ff7EbXgr}u-myB0B+ZSW*$sU~311jgiE4vIY^zch=Q(pb+;4c9-"
    b"YmbavgK-T$kRC(#5Z_A%0*jb*wZAnOdQ0y4xW1Z5Qt-%-zy@eX2hHcZ3g804fMvq+uY_`@U#x2^xT{p$d;>oOjs=RKP8E3YU*$@bCZLbk*Mg(4"
    b"qw;4a-h{khE^amYiFO|>9{TmPqAb0uuD%4@Mvsgd#hm3ETy@`Y@?6V#o4p;QA^(8E!zjqQkxy(^&xPt&4s}zR;`svL==6nAeh#~<&Vy8{6e6hn"
    b"uMNkFo{kzTBRvyrtLM?+>Y9;YzMO3H65g-;YUrh;o>_#=iU@_kMe*_09(D5YKdM=(h5oUxt}jWQs=aNHZn^teWA=_(OsKNH-^e+Yq!?9=PTe<V"
    b"UGX(R;OEZbYg2IYO)%I9OZOAKw^F1Fu{NIpfy_4L6e@WQb+VJ5GxE|zkmx+BLp!2X1@IlGmwS(<rH%O%4;qE7*kL|}xpdp~JGw%-!+h=LffdRp"
    b"R1_^iL#b7>#3*ZNAfynDjFR^Ea#_gr(L-y?sNf-h83h4o1`8cmjU?;(mZRi}LkY?~>Q1Gz4WYR^kcJ@Ts~0u31TWUJX7ZYboG-t&<gqq)#3m8&"
    b"s=$_?>|(EU*abfR=s`gN<Q<j_?Hnp>&{~PdM3soNgX=h-b=Bidq>ebN2L37u)AnU-q7J(&!15@5DqbEDIq%zHh4j~6h2+-kGwgwl|B9A;hf`I7"
    b"c-D!N>H1#&T<JSJ>pM)-bcW;W_?@ycwf@BqjeaWZLgAydJC))nNkfENgIJzw3){R=?96JvtD(WrGSQAO=>AsRt7)t=@2D3Omwp9Fd8laKS|hri"
    b"o&7eA;>f+erF@A*xGwwxsu_RHpXu-s^&HtHCX8GfxArvN$4R9+eSUt!d1U5u?NI2eX8mU;>Q&}q0;vq7b7ZmOk>hG@ax5{pvT0NHK2KpYtZ1ZO"
    b"c}2b6jM4-RRr7N#Q@VTkE~p@M(N_B1cGFQTq^<-yDp%Wc)a_;;@yDy8vxLa}UmG>@o{sTQa?+rh{PeC_vD^Vl$4yXqYD@#Z<N2x$P;0=(I4%J2"
    b"|51K6K=?72al0$N2W)gwSmCqDr_Za#na8Cqc5Cz~0q?Tw;w6PKkDJS~nWsS~o9MRU;xR{d`>%lu`x-O0*K0s)s*Z@Q3F_@6{oEHp0K2GO(aqC3"
    b"w6J7~s{=G@b9yZ!thdC>1^Hq^Ns-UyDP>>!sHXx&_4q(a>L@8ht4_vih0LUcgL9%#ecw9hve|w6zcqpBbhpm&Syb1%(^OSP6~F*=kzKDfOZMal"
    b"SK~&?`BOi>6BX)L%bW$nqG?)Z|5D;!#mMwD5V7k#%D&Q6gz+OOVTPTis7RnKo2O3g`pZhe`)ka9^<9lMFr~K?WyIY3r`d;geD$Td7KqGXToG}u"
    b"(OE4Ok!VT)klM@dg)B!vZHPGquHd5uSB0h?5cprfL{_19WpRw>aA5*6E>|Zt9iH`e;mp=H@3bPFGw*UmnagYfUUn@#6RKc=?7iOj%RkKliB&JM"
    b"Zk-O5M`}5Z8eyRmJ}YZs+GiRL;FJK;Fk^k8<q%NlpJo#m`T1Gv-%_k5X&tLcHj00f_4)xtUj&*Ss`%Un39lKw>{8~M%p{iUSB&<#5KY@kmOd_%"
    b"<?hG%m7T+<m4nC0-k13Et|9wdQ5eoTP_b+{17gZhTa%{hAcvOOAu6(JdK;6cR5=>IKZ2$7`6YDY@V0$>o$!$NDyputIVlW02Y%KO6*wpC4myPD"
    b"ufm9;iXF7b1+lYqSBJ%jy`yfHA|r{?+<!$In}zxtj?R)1)c{TXnX~g>I0W8hy=tD<ZghT&6)!8pY<;U1XB_#~^oCJoL8G7ksDb(wqY*-M5Z4ef"
    b"Fg?DA>XOI9IDZbpio?#vYM<*^Q}wQQ9ci!5E)BvGrD7?LKJu~(9$`U<86B2$m{u!eLE5dQj#7ovu|sRtv)6YLT@gTOmF>!f_UChs#UA3rDy{5P"
    b"J6VcEX_moJL7!fY_NC5|49|0N%OF)SNk>%dwH$0*VBClpUO<PaRHid(v1%1?lg=&jyk&wk=NeR}6eL5I)^&(7f{6q4!~ENcpSF4`@JOkVCK^xY"
    b"n2<JkKc^vJ#og+zjw*KVizv>^3!u3bX<c5f1@~osT((;XDK@d!I_^@f%Vh+(s88%PSmldWrifk}RydA@)RdwiO<NwL*06Kgg*yPaRvh&PBL6cz"
    b"w31V6Rvd1;;JsZY5oI6rl(-YryE91WR0PIucLzgSux%R@<SRv*h2T3oOAjOk?bLA7kf~K>%XL_zM@^MXT=uN=!5e}&uZcJ4XQewYuyFY68jFM<"
    b"hn;l$xJBAOIuM<2E09bpyPTrBc6CXZOCou*WdAx}9I(?IdG(KWc`(qb?(kEPTUPq)oCo(7r%+wkK`~#41@E00NHD<;r3Xj-Bgd+gI`Fz|mi}bz"
    b"cFdPFI<3@xjptfB;7zbYLgMKlES;=Qo=2wM8Te<l3z56B@LW5&BLZvwL)WLIf{Cy>m9;aKr54$G?!G1?wjQk|&1&*%m+akHsMcsxJlGl-I$zy="
    b"!2C@H!~>BZ)~O9+hk<Q<+awUUdPhx+Mw{fdo9s|G+-l?qZIxMjY}^x!EK%9vzF>7Q8ef5xBzvB-w)vY)4Gc1Bef$I}$l&EZmLZQ)-NWzvN;fRy"
    b"`0wj%$h|Hvh4g2qF_Hky_U`v~%rFe4PRDPw=u?l?HrV%{|JJ#zM2s(9vRo<8-4d?G4QPKF@Z}tdL(El1D`ip!uHZ>>*c=-GScMm=scdFJQ-3{~"
    b"_d=>Yz?y@O`fnIt<lFXYpp5-6U`Edmf_ijV5s$Eb^H=Y>8Yas?1u~85PLk%R1{T!#?@GWFV|RJ{5DaK@$CP;vo*tX9B5ZZ#JFUm%eud$%m;pM0"
    b"qiJ4M!@l}a3EpK6gTl^VbB?8lN|C8bNut_BeErtpIjZ(BYfNYKsp)SiCC0ML<zGEl?D8(&yrE0s$q(&q)re-w#lWD#iZ$V^0$D4+H53Q>xQ5@<"
    b"<{re(eaWD|vl5288aI;qm0~PcfmW?+qSfRz*d7RhmQFYqo;uew$y5vJh&M8FG?(N)#ad)Ev+z$R-0F6CbZ@h^TFQ_d=^j4<VbR%9A%S3!C}-{k"
    b"Efvq-<*!tS8cgSwpdFBi@jWU?ygH4_eAu^X>BLp3c|{$Mlr4y~^d9v{QK3O&N1;3b=uM+p$4uU1wCwQOqJDQLbCh&<cJdE50j*Z>Hy4Q7mL<Iq"
    b"T#y`)7dvHW;avE5@Lq(RJjJa}lY2q1xy){ljyCM<YD<0fS&aRrXGJJ>ys)qY#%Fi4Feb>uk~62UzIkuGd`KRgx*UY`b@0t==3QE9O~ebtFHNJD"
    b"2LOU_R569#&sdfRDaEL>Gx;H`54=^8;Z^zQT-G2ha%CzS;Ah?08JGOkWzHjQBf^vr9LGbIM#hIcD6Q{Qfx9{#5aQj|iHQ%T41RT3*y|#qTQWO5"
    b"eXoJe)&4{0NMD_FBAKr=mmr}dL9dNnZQVTfy1Q%KRN<@1F88H>DC*hbi=6pm)4(WX#o#<d<7!Rtpz0dSsX_#vYvd1Evv*rO%jCO%Gogq;u=L-u"
    b"dn?PqCu3XZ^b%odL+8?QqYdVm{3^DB)I3#soNev_k8to7b-_zgpNc7K`W+|)B61f+LdYtO|5^qdN2jVcJ6ik3Oz0|)TVl6SP%8|#qG^CYM7mv)"
    b"?3#579wnnKNWm0}frk7HE1zf{DhHgwm5>aQ47T5(r2m|KuucF0Qq-}A(>{CaBek~UVHf-~FlSi<T!?Bg-0BTToDIUtt_3z*ME;ozrsPJ*X5QYn"
    b"+2;GKaaOHz?Y6JA#=`>jYvoZ+=3903s9Q&2y}Jfp*S>74P>oI0t7E2a7FN_|=UsQ1soQc#VPM%w5ZXtl^zm3Z5d{V=)#%UwQ((Sp)rvy!QKC1u"
    b"icQ?~>}q7Q=%VN^rXyWz7>4z=*c(u;y%qv(##;<E`>JfT)wK+gzCKU=DwpANPKe~_YDaD7Ioz1%cF|nBKhls<Z<Ff#df>^$7@wZ2vCttWgE#4Z"
    b"Ze8u4Sp{AuG>X6Neyr&#d&!m^@5i-|pz|Lszw+0!B{36(S65)MmcT||r<CtMGyCVCGyy}IL{>rw>F?$&A`2w0z5b5?LYrSVtfSVWP3|B8>?Dt("
    b"s~mM@3C><)Mjlq#?^Y*+uhYI%D+7?Yo1Ng0z-Mf7vZl_DHXl!TOr1d>KTj*o-lZp9VfkE&#3J%FIa00hMb@+{CD1Q<j1ZC5QpWxq6=k91n3E}8"
    b"szqRHjN11Vfb6U!5XZ(etb@Ed0LS(>bamFm@(*oIXZBrVJ3BY4zDYHaP{mdA(_*@oFWh(VY3l6`=k)rE*?RdZ+q+)4hgN3Y_g5SPIzLPp(C3f<"
    b"Iz43n6-#DiEd}Lz(@?&rWDSjG@`p8dves<NX-3;cxy)!%skRj_<|PCkVBIO9sewbio&3_W>U2l16YE)afms`!M#NF&b@E7b5=rRi-p&=OqN*s%"
    b"RR>#%>vz`^L@E0G78%gk=-R4EK&EcDC0)k_YcjnCL%@=z6{FvBsB^%FJ=h9%oK>tpWEGsec|c9X@eSh^f>o6KxSCRR%F*9qy_+ukL2EVO?`5I<"
    b"8O4DliDV<VRgh;`FVL;?+V2jy`D)`i%Lm=-U`uL;67o;d4sKx-p^<j1nfHYGhN17jvfT>4)(j3qLL|#$?cRl0bXw%7wHWpW_lS1>umDSiHb$hA"
    b"=OCY>8e`{iht#)~JUX~WZ?EAj2N3EZy@0m_X+GDaaSha`wxNF&64E*IAH}gQy^1ThIjcz95{Di@NIv8V2Cth`H+gh;%^E=sQo``$>rk(j=UA_+"
    b"Od|Qq(RnIn^nIooG+6rc4#IkVTrznF*hH@Q)F;H)GqiE1LV4Hl9)?TJEX|BReqGH`w$#m6`KdPouHCVGf6IA-TkSuoNoNJB0(mJo7il{Q3b{Lc"
    b"CH?@$?cLg_pe|LpbFA69H>eueMGT@xg9%uDK7@AZchIoTQVbo8Wo+o0_b++@)OZDjs^t26I`4b!^|PlKPV81|S*Z0>9T4rnXVlBLl@ZHTX0YMw"
    b"V4$-`G6hgcbn5z5WjQY4t?O96N{#$#D*cg1q~L101W&p|4+>2Q@LkRwydFjNt!D@%$V1z3)aYK2)UCHw?Wbr!E18{gAwkmG9vw;u=r*u|wI*4J"
    b"HWz-xK0D`uc*^vLn&6}BnY-z}me|ick*jlO{u&e3{E@;14$#TBrt>h+YIykAPmfh_*N{S4h?Dho776U_-q!?s>Q8-N4m8%v==77~s@^A8dp^X@"
    b"EgQ7w1AS&=Gl{#Czg^T4)Of|haAwmi)IvowI7^F%sld5Rg_pk8wp&~f?qAfR<tAt`dhGC@Z%yDiYJu@r8o5OODm?)~RTG4J&H_q~4pXU)l1gB?"
    b"hNn3H+Q5F6%RuQ89UX<5PZ0NX%$del(mq2u?#<hH%5`Z_DO*;oV(Y=Jo_LC@*Sy+;XNY#Rjgh<f4R)^^^iyKfStZwFTdMFLN6}eZm`h)kfv$*x"
    b"yUWJj$#`@k`jAKhWYCS*2)6HB;s7fR?6;)7;^Dhk_6!uP+~xjWEpTZvHI=B_%u_8g$tx=wx3Gb^xWCr-X3_E`uGLDgR{W}@>%^QJc?Ax)kvv!R"
    b"VHlt3y_#!Rg{)fMidz%Oxrajw1oS^>D{1LhwlnFgE{tDfz@>Sl*;sDDwXeYedg25`XVt?^C#0{(@{l<yBvF2B0I$2=xLZlK?XI!=|D;fPCL6PR"
    b"NQ{=osMm*zt9C)30V3MS9fM&s73!llPSqlBxyl{bn-}tyw4!A-M;Vji8N>CnfIdm}-Av?eE7-{cbTx{gk{xB^QNR@I2wjR7!c(G{3f;hpOM@Gl"
    b"x0ghJ7U@40yvZvLy!q7-rW#erW;rOvzuk4z!Hwjy2<5D2nE+}wMKKWrIlh{3e`_{qU&D?(iG#L3wXe<{?BL_%GK%ufLAFd_nih^RIcMjdrbsju"
    b"a<rhjY6*=zM><=3%nFO3i&dogm$L%}|B5PeOX}>wgSUq6mM7o#(gA4xXS><LWw~vlubN#<eNmmME>b5h887FY`u5eYSMGGaC5mW~XJJr1Hq?-N"
    b"*&UZ|F>T?qSZzkxe6<{f^LAn%3C7)l1DY}{WI?7ayxNsTgYa6aU}>}k8h0>+BLoJH1e5Z=h<l;L+Q-%G<SkAt#>?l&YG5Ew>J&Y-N`;9KU^Sbi"
    b"dwG9!bk-ls&-<tWmu2&eWgN*y7Xe#9+6rrGYt%^wFt;+)@98k`QNbSPEyLi?I=G{}884{aB)&DX>HG_J)AA8mm^00mD}CteyXtuPtD`|R726)w"
    b"n1=}v>2)ZBCcK7+Htw~|nEu*4Z(`yk+zXbHCo!J80MWXjP8wxXE6Q`#5ooaX6^GK+i6-qyQr=pT_~Z_DK>l7?`CDaa`w4m=2A%BXv)uInrLMb5"
    b"=-fNHLDb4lAsR*P?3}`43w3<k>U3-6VgK@@-s{3kj<S_rsnl8q90coM1=&jrFbEMGbNrX&?4y%7_Vrec+Fick9X_~IA(xhR)I8y;ubD<T1L?ia"
    b"a-GJ=D<%01;T&&_&OTf2AbaiBFMK6KDd_@dXFhEm5yC78I?)C675>&*T*?A@fqUGI)mi3ztzDINFJ)Sp1MqO!L=|ylsc3k0-1sZN$?RaPNhg-p"
    b"ub?~8ZVWLzYF7)_K9@gb=>@q&+H0uivCyq@_@AFg*;jsR?cffLk&hd)$uxK-us@k@=fl7j2oP{d*>>s|FNb9#9gb4!-%h?j)11E{nGEYhu@`mI"
    b"xva{^oZa5hA&q-kN;rNU&BG{l>&NZ2rDIvHJitwSmM=Dz!CgNZ)*|(?c$-+lhZvuf=x~4MLOm;PMF>Rfol-<(blxusrX>yxQxmbZxsAe~u%vNm"
    b"s|LKQp_7n2rR|UlcAg+P-K^3<sn3Y6Ju|}fy<&wr41I+GOj;Em&9K}m!LQj=Cz!w0Q+CMCI*@iwAP5_USIiFScwIZ_ZY}0<bo!K2Qd3E{26r*h"
    b"@hJ|8G6EvM%FY<oxs_Mq;JOX{zL#Jb^A8bTP^w|hSlPR?o(#{d14^*(Zu;<a4DjRJIcE(JMlVFEp~;7krO^jV#NoJ$-M~AlusDu&9xdaXi%Y@&"
    b"tqy~>%-->{ZRAjHot^tY5bzqwv<BIiZh9>K$5q<yRT&lcH6u=^lyi2lkJzO3L*GO?{VWfFuSAIt7sbM_0UQ15^Yp)VZiz<aP`tEp(y>K97LgRp"
    b"@ud+}2Mrabfev_ZqyRn05Q0q5z{~K~)gfP5BF254s~L(Q3Y8dZ=;40W)xUDpvz}t?dup9}S9@BYYYge9M*a2BS*}0#vu3i@!P1nAZFSqV@JcZ>"
    b"!W=|I5^58?5?;onv+g}t5f%zA=^PP}RK)x)-P~7q27&sl|K+vB>cu?G#?V9WH77hWCb>G4rwhds8>oje{H_cRE-VZN>l(5fLj@Q3={%eb_jt})"
    b"NN0QBrQB(%pUVb-X~tZ`sL>VAuIxNE;u9su%IhF^j5gGvi0kx#qgcwJPd6*@T@^4ZfvPs>dQBbSb-Bskk>A-XwdC;LBupJx`LgS%?oq8U<tGiH"
    b"X0}{EhZ|yVCP0&6*oT=~Li|yg*{G42ujMLtcr%p|=Ty7zU)BZI%I-qxpyEXlWyol(jaGtu;7|apX=^t^9=@mKukJJgf<Xnepmx{QLD2>(5?dWV"
    b"zXA5Ym8{h@QueH}I@i<{nJl{hO}%*3`n*G$1xy26XXR9gAmp`2t<fLA3pQH^DYA)@K+j6wg`2OcVKKo-fNN0%TsdRXx1;gs0?JAK7Z4tb;IGCL"
    b"uT)H8RQjqEYd#J3=1J~%x%}5p+HNWw`IVX<QJ<s$^v9-n7SQd~PNKo7^sZdE6JO@??CVfS3-(y8BT1basJ!fYEx%R5b;F%N;(GYmJ)LVi>rpG-"
    b"!+7lazq$x8kJC_=$3TEPpk&iOHWJx<q`Q<@N%VfMfwRzJ#wj_^O(UcqvY=bDeSj}S@lUSY=C1J+z2wo!Fl+R#I{6sCmum5Q_w9W$4!%0FHF5E*"
    b"Tc3Z%8<;hk=_xa%uo8}P?<+1cGVf|HpkuA-LN?l$e-)m!6JCy&=oia~;wgiPtr0l$<pHOF8qI&z09it{)6tCCYj|&*(ovVYI+_#{@0`DTd0ls2"
    b"n8z=9EluMzl11!av;9D6-%3ly*CDs{E-Yzg$q8XVIx5(t!pxdFtw&$0r=GVu;79Gun8DYVmAi*!SB9KpuNG(f3Ic?Yd+qs92e^(s?Qd8~vkry|"
    b"h#HsA4!ZX;RQ^Pe{I6^Dl(Yh)wT-<R)n2Rh3!cR$W4VdOgt~vMI|MHrt^7uN`yR|)7DC-(N?S8&ZWn+Ufu2>NbJn1ATtm5j17?@unX5o|U~+~U"
    b"W;*1#=%>|jcthYrBFcJzYDLi#KBcU7slVf&>X8n0*_&fGLa1tY%+m!7@BC6$V{l)cq|<RbaJy?cNPlD=_%KeS`c_<b4NZ?_<E%A>vJd8-*3hhv"
    b"`M0()v`_O^F{!yf+CVci^*3nC09AntIUqTN>q4+!5D&Frty${gc6UyKaQ^67J!KFz0V>HF>5)2?Hfj70$5~^@QfUr&_nM-s8Y}v+NHx&g&T$5_"
    b"-bAB|^~q!1(FuUXfFrg++g#)8mKagpi4tz=&3u0HzdF3QA+j9)LUOd9g}nw(74GuAPPoa&eL6*!)pZ*-*U|&9&Otvw&#yr(MajovvZLqd7p{HT"
    b"+OL`kn$EK8oA&u4Ex|w`1X!AEwVGctKI>H-YlONz)%B*asB11YW9#WM${Qb@II*T&)Ch|DX6t~Go^Z3yQ=PI@=J?Cn;_VsJ8TD<Rb8u%^kQyLw"
    b"an`VJmTOcpXXQU$NR?%)53YOuEQ!e09ot!6_javQ9Q(iXF*(weu6%cJW;HV&llVH8XBw#U?xU^lZ|HE(jymt~1pW;ja*w@X1UQlC*(z3dqz+L#"
    b"ik=!nHO%k`eKbW|B`YE{qd)El%*AA-<t9G$E)mIQ`E~qcYnX^Q+i@G4?z$D-0b*y-6D_-z7}(W*4<Ccami9XA?I`cj(25HBkFsetZDHLAR-8TY"
    b"0Sl&Y!tqY8qSKL%(m~IjpBw*>uO<Ks=9z{KA<{Tr;A0@Ct%O8HJ_{Ug62i$9rN%HH2bd1!=Au|vr24*3UMEjS)iE~0fIZD3866d;CoKb%l+&w<"
    b"xo@jIW^_7S9agANFteG0qS9_61&(gX=Dt#3I>Hq@1S8kuRNV5;hTL6s$X^47crKprv5<gj#*l{gN-YufWKks=3qx1OrIhvLfGur%l;Kn+B2WOR"
    b"3Gmas))OKcYm>Rkc34UeHz>=RhV%!`*D!c0=y4^r9U5z9WNWx3Y}a@pO5SUsn3aKWT{{lNTG5zVWst3(a_w?^RZaSurFS9%NcHI6n>Qhl+@<yt"
    b"Pso2^SXvsG%C~M}2YF~0*GokI`{`IjjvAcszsfss(%vQhCb+sg9{60--TBq)6agsSt4l=NZsm6LOkV|@i;J6tge6+NO{jXWG8MPZUHoc*c|beL"
    b"!`+!D{jGr=553WkOC%pM0BD7GLc|(Z^2aJ|WOm}$R=L7^{Om)R4<p6fez&@aK4P|S!QIt(C<U9l=#YR;?f`Jt5a3!u2Io$(@w;YUJZkDaxpy+K"
    b"@KOe6nclJ_RsmYAMaep0hUYkW$!Y#P!vj#mCYh*!5$DZ?XsL+MZ#~g)dE0G61Jls2cDhRPyRLs_?~}U$pF3{*D8Fu8l_nu2QUi_#V(`W}YrSE<"
    b"rLG*ix}#=K^~1uD-uQ&7NGs4$+UW<BiInsCE(y&-UnqW)0-VsV1G(|s@Doa};%j49)=3%(1^Dj4KXr2Gd8D`O!#Sy4KWAT&@G3WPE&-qRx^7yZ"
    b"d_f@U)KNx@S=()2$hv30f6XbI>^q*H=R2i>I;Mb_vA9IA$a2k>?+%JJt`k<%$r;X8dH2&XKOi6e^XNr-Z|9m!B(9jAd36}FBDU95j-D)xxJwW%"
    b"%U3_gaEQC4i&9$#_@SbjC5N;(D~26!hkdsOZ6oEVzUAE)=2YwcWl{KSeQk9bma2YF=YBYxN;7`Z=D04Is!~qLvWvMo0~R0hsjEI><6c!VdRWcN"
    b"jOK8xtW&HaOuxQ?TY+zDQ$C$5|0zz|s+Bhy_u*Gec6bW(%P~5kyfe<KjiDQ=s{m76-ZEobewjTq5*dJIpkyS4dOS1LdOF#)YHeW^NJTCGb)er_"
    b"O(^Ys?f%Hbe_3#Tp=L%^E?!mV&syl67opa7U8`49ox&^9w>YT6UdMC6NFqs(>!olZczCOrO<D_GUn64PX2xfk$CBTxu2|yey>>Jv7wJjIt(|Kk"
    b"y1%qNW^j9HrlUnpeb5v1I=Q-noU&e*J!UOsgze5bMI+Ia0~#Xtcit_!?EUpn<0QFtXr3A47EAdGEShU<-tpS4u<kX@h9eBwsa}ktj>(P3dAFm-"
    b"oMm)G6UIzuR@}wsh!wBJ{W<H|cyWh2>qUyDc3+(t21Zz-KII*wIUw8sNOX4XSyeuFFIWnSIt;&=!BK@`#~}WJ#>`Fs)@)%~LnN`91$DaOb1bKY"
    b"P67K&S?qjc@4pmTg?`r$f&^krqi}mGS6v*fhh=}!L9`lBXoXmdwCtcQl<{ksn*m>T?n84;O%|)b?Il@ub`VG9T77rg%Gn_ZlsLQhn$x9nJu^JS"
    b"@S{+!!7}ZXyevKZ9hm?EKqK(AD=I8W(Zn#__)az%1~r=$LAyO`G^)~Un!i;(2P%R@TyW_^r==Y_l@VszDQXx#i^1hH^jQ4EY!SfT5nyOY8t;L<"
    b"WXYqxc-l1l(26mh%R+b77NQYRA;H&D8~`~PGF-v~@_jqllRGR#q%G2pO4Smq6C{p)57oM;)T!d@YrnXkQP#Bi_*BJiot`!CM1O|IDWCsIUYS5-"
    b"36Ew<+%SX`_unb>vXA}eElBDOha78$C8b>T?^nGE$6PaBG5u!efVF8_XTcT6h~6sKsrKcn_vcgE@Ub?vJRLR7Qmq$NjlI88fHkk^#Y7`u=Jj=Y"
    b"BcI9EIG0w<4cz$g+ErZ^NGDR3{fQA#N$GCwI#-L08u)-tK|z4VR|pRi=zW&AQ%!g3;)hzb%L9fNK_q^+FMBO_Qg*4yNblk@yoleLPSmbk(AV7*"
    b"e%q>;)$?d%GU7Pr!bkyLz5$KEpx)MMS{n0O`aNRPyQnO9)V!^+W{M6DEG(OJ>f4#q0+zP&j-pb+^kSlYb$sjfEbE!C?|ok#3+bwjM9SgYv5b%c"
    b"j~dYP<HGRzDtpl4Lr+m7mvTmN(b*PGFLEENfx$MEb1v&Y#~<e5R<*`gUDt<CWZrzqM4$ob9TR=GiU4xf{@SZ;;RcW~Y3cpRsI82}UhS~%PGv5<"
    b"b$6T#vcj(GV-1!QftajGLAIkH*YwtV``R|YI|l<;$HM`!+_Z8W$$QO)=T=_XNtL(tcfQI@AfN+2!(x$&D&p+4U}|Rc046dM1l^dL^+|H~tsUh>"
    b"$v?`JN>G1!SR&|4m?=PK&&`B-Tnoyv**RgIMg^deXEJ3e=jqf=yo|THdc(#M*`HoceYn;@RAtMMT}UYz%TPCTsiCgzqE|hAH2rhrXlzOy=UA?K"
    b"Pr2!nJO8X*h634{2>0k<jB9k18Hu<=^DKKB0}Dw3hl-9=<CMHH3x;!rbf5Jss0Ek_9f0Pbylu0(C|9;*o3w45k#E$&PP({|mO6;NQ=5o6YiB|$"
    b"ONl4N=%iwjY54vqxsGr9p)KlgWs0WX>Oaoff~=_xS4{y*XV^PLwE92t5mPa?SpdKWl$?GY47U>A8Zv%s;G@i~5?Ug#Sz^SjfJseIg*bqN8??8L"
    b"LCWHz>~eF>AMUt6QM=ezi#^S6xek_j&7z!A&tf_W?}$qk>*y?kh&ITODaBu(1SKH0wWCJ!)r8=3XDt>I0q%1KoB~Reg^*v)@oH@rJF|EVtk3Uu"
    b"O*5Kk1Dq_mlQyL@X3!MsIEo4BdCrz$>f%}nV1z9amgcga+4-)CZa7l>yGl>+grxq>eRk%PYYFMWwjMEwfvm`gfOoZRsz<LvloK`X2`QAY{ZO&L"
    b"I4B3XUx%ZV5|iDCAYU63KE!YP@W{g7zAVF;7jV5Z`->sJZUL<0tyx}8tgp5W?pnYDv2jYx9xGVWQGHDMzw$Ft-_a}aY&HujL17tkX+0w?=t#*&"
    b"$bF6J=^Wa&%;|{H4$vGGQ>9|g4zXXwW<7;9(eO`MY41g=JJv*UbABs|j^=2`TqB=&iIx>!PUy1rgiwu|FYzq@*7Rf@5DaoICt@15c41mr{&_45"
    b"bG+RH0=naFumXnUbwJNkF{Jd3k(4ozeH5*DcQvHhBNgD^2)T>3LVALeQ2L(%_C>CMOr7bmS8en)SW`$M52Cq}_<2R}<DZQ;O^4VZn^_h}?S|mt"
    b"qwtU+UK9<xvP<e|Kmuz1viireS?Kw4y|^o^0KWaE3W9s^A+~xTk9yM6Y*zBdVRenOe#%7R6p3zytMfc-Mr8fxf8%GQ4g90Y%<c}#{tB$k8W{aX"
    b"8?3>ecx!nsbynECFZwFg`%a~>*X3(<u#WZ+MX`2#XtJK=nRu)cd9avH6n&SYGcrLb`E!ka)N_1RaDu*YlH;?ToZiWM)GQlHXDC6tbd~I(h<|IE"
    b"8T$&x{;l{-)P_J;@2?hQ9xY{oHt=T<exZRPk-u5=mt3n-F(m+7^{-Y*MGQNP{OFhnlEs~R_*zbPSsP_#N;=fw`hVYY<ml+Bxm>(dNHvqYx_zh("
    b"8w9XP1mUegq9O_t2s)O$6d67udV-@R5Qp%$IVFKM4fwm}rrg!0>~xTo1Fr0wY`ZFGFU|&4KSJu|L>+unPs-U*hL*gt11LK7s^V$jhM2u~$~Y2D"
    b"XZrSueE=V>YjUI-gU{kDZClisx#XN#Z}7eD_e`raqtSw;$zy&?dQ`r;$uLkA#z4l|>3_||WHt%19W21W8ur^=zSmn7I({$Xbgp~8yIwz|%`S2s"
    b"E16pUVX0byM_m`F9;Kdl%d+{bNCE0)ZEf%xKyd3IK)yn24g{09+QNd2SxSm~1#vlN8|B$(hfzt1)04TJ6$8hd9i3Q&_lE>$=F-<O01gt&$C^vr"
    b"ZzpI!9p(D>p(55J=xu(1#zRcj&J;Mu*O*J^K~OmrPHH8_*soJHD8s1Mj%6R*{$a-u=}~7PB44$!iEiLSYi?i^!Bbby4d1iW`Ew~eag0{Id^O|2"
    b"Bmc^2&_IQSx@{SI4?IGILqndj<VNy9W2}r_UkEh%^qpb21N!96(gLh)1OuHG2;QjcVrg~etFF1<gY(l_Ee3*uV~A7VvnGKJ7RG$Ma5Q!^6FVnI"
    b"6{%F_lFz#E;k^VAsiOL>a}t}qflrICdaoMP%)Nc_anUdliz=mY90TT&RjXX9JpWpFm98WXO3ibjNIWe)Kkdsw#!w26g1?DqlShVF4+mR0U3Hvr"
    b"(1HyD7AKnPYh1q=y<g|=rT|rM$3_WRT-@F+&F!iaO10nBBAZ#qeojcMd_iqlyD?sD;Ij53ba9&6F_3$gdBhx@0JtxQx@jt+)-hN_(a{qe0p}_y"
    b"J<r+HI*hullJ&d#xj*s!YyY9A-BUVitp?w>O2xf-5yT90MH0i%@TqOh)$Dh{TE3F?Xb01I1#eTky!me4_SDZROP>~#k|H)LSINnx0xfst&PLwW"
    b"EK5ti6P7sWm@35fm&<b%;`j*=uRK=Z2qMH9uy-75LS!F|NtClQVVm=5&=a0vJIrOY<w7jm9=i$^Bhfm#oAK<58-J~vxchV8$Bpg0LA?E1Y}JK{"
    b"u~gSs{STkIY_5qyoOka^)VA)s!4q5&E^@6Eq(!MMwsnXfZ#V=YR%9#@>J7!5#r(V$-H5a~C*S3k-tl7fr+BJOnl+v4JjA~`?ImuKOF?}!?r-@z"
    b"(klM1reI4RJ3*9oWE-~Xhf95voUlVO=46T14#P8ASDZ#p0|bTJ`WYl!q-wir8#k+x7%l5c8<z511)iGG*zOv{AgJ0R5_M+VE4(YCHR26@pyV0j"
    b"C%`dp--vMW78p19ir=lk*s(8cs=P$RA>u4brn0|u<=5D_vnJQKDRPK0SYnLW`7a;KF32O)MQCy=ob!D}ZpW=SRYY#(uG){52joOVO8||oZZGAH"
    b"ejT@lvDMrhXH=vHTt4eK-8+$CO-$t|X&wUFlX-pZX4at!gNKu5?QFkN5sk#TNBza5&X^|HELtWy;3|D@spjn9Wc|cr{cHidzbaug{FZ$7uAbrO"
    b"p^PKaY205`Jt*)k4Cr?20c|h^yZA~L@GrNojj*q&V127iOW#XdMtab^<x|1WTF0MDDKVe??>2|hW*i;Rr@S@{fyU_hP1nTqG7@GpEKEEaRbX;v"
    b"9V`FkVq?v6x6e&~RVe89cEhk@JWGtz)S64rD*&m)I^j~slj!rUM__x}oI5%&9Hvp`&9@AGRx_-ejV6K)quR=Yzr^JlL6lx`nYgi;kfa=9&U9Jc"
    b"%Ai@Z=#G}V>iQvXtDnJy)N0jSrAK#5K4LV*^<F-+nHJ1$nh5_bKMJYXp-s3<yo*@~pk^-JW$}s+Xj#u12!7TO(%xW+!HQkBJ$lNQ@n?)lH36^f"
    b"1psfvsmhCO`1MwY^fe^vn~*^1=_|%Mwn=$O;l_SluV)-pW!gzD0TF#axg{JLC-PQT_nXYfqkgWbp?9Zoza8dN>Zu{6<t`{x%U)Db4bv!&63{&p"
    b"lH-~bn=;X1h?6htvpQ5{?Q>COKU$lwo&>aZws%?EE@rU`jT8XF_uF*(?+$T2S}J!QCc=}kJP)NiTAQ9U-VZj+RSEoAD<QfyW)8^4cO5KSyDbAt"
    b"V<ml)?5<?Gif~MMY?VCTHBDVN(PV?VA4?1zXdMpwl@>^NYV=b@MWe}P7If#kXLBHz?#3m5iyB`mV0kAE_?n~C>FVyOqqiTn%$f<9YO~`)D!jJ7"
    b"k2U+;ssLkaZqDi=JH-OLeYGt`$#!?ZVm8TYsqXJ`96}f80A?+<R(`38m(`N?T{a~VX*~p)b3r{c4Dgl_A`osI5-KW_KB`Z7I$Nsg;s-xy-e{F}"
    b")Wz1>AYb)$O+WVfz8@RYX%m!>-)!)=Q`?s80&mv&S^o1ZRJFW8aQp7I1s}B?e5h>jdtsBagHowu_I4;_veh!JsIT(qP>{xe&U#*YEUlWe91^V4"
    b"50{peQX(}X^MfkMA70t8WAAcbD(Y>1vC(1em_iY?-8+Ctu6OpO+{=rb-^cPtr$gGgX3A*vM#^X_AkzW9qm#=v=2!c#sd)g#9gkYJ=AD!d*fB3C"
    b"{&!nqn<Iw1gfSd%`>(cor#_4-5!mt(18Ws%3OuD}-ffuHuaBEq=_Rizo7b-b&_E>?6~dmvL5mc+n+s3^5CUbd6Kc`{mG3_vvpIjl43MbdPiI-z"
    b"MK*-@`=1PhsV`~S4d%q6sDlPgm7iDxe(w&1c$V^9->}FWsyx(hH7M~J7{T+=tkVyDhCbiYCTcop1b?MJ6X>>o20lQzb)+=y(Ev2|;-lb2T$Y%T"
    b"nbj0xYG|5!@YL0~92)4I7TB?-bfYqAf%50NkFnS>=GD-WRx_a&{3Azcy?&nFRz9WUa9NsGfqT>k!%ed<p}FFtcOk$p>FLW|X0(~%R_kQlyTZBY"
    b"%;C<HdaGb)CaPkr^wFIi?G&A8p|1miIpD=nyF-@muQ(^m&vHRc7i_nziZyve9h=?`lPM$Tt>4|=QHKM&O^Mt7k~z2holEgFiGu7(CyDPA&hfDf"
    b"d1k$fzM^SIb<G4AS?(2DzI7NizL<Gj`Oe_Q`cBfSv4lYN5oVl)7W@4}|4x&f>3wVCVVV@Z$D^OM9NNmUFbo3$DYsAw$pwy>OTkh0=~F8O1S29u"
    b"ET$Hj?Wn_M-~0Sc3Nw4+XPeY%c&1qHH9j^_?<}B5q;@P%in2?D$yqh$j>`W^vfUEb&Zh~+Yf1tp^<usug$qba%Yv~%rX|HN+f`Eht%3Jz@Ggn*"
    b"+Vp^N!ne^ez>o9I&N<34^UKVIj!s$;#w%M{99a0Bl-q1b{-CRo$d%+?d_2AvUl|Ev1RKY%7HnThfk*8n|LW2pv2Vw()RWy*5HMYB>kXTgh_$6x"
    b"`sN_QDG>(rOF2maL`is9FM1RhtE*-yyB3xIrg)OqIK{4-s&rl@E%4ox1*CVj)u?RKq0}?GJBC~jgM9TZFNqL<&FgGalYdtoZt#`g_JM7s*C0fS"
    b"Br~D3y0%*5+#M9e=Js9+K49)#!|h}-M@QuW<I2y6=k+*w=!>4hV~_~G`*^`e!JcXd69mcnlO-|4P>1vF!i?$Y(zBH4uf97R3u_lu?|pWxCb~$N"
    b"*IYcJ*}E$Z9p=Un{PlNq^Xq6=Zt}4tvRA!mv5AI(@>$l~SKOr2lNeTh(t!fLrf8pno-9e_$^pgDhLQ!xn*8N7e9AlZ2I_N<&R7A|sJ$j9BP!Om"
    b"k!X-W3+T_<OP}rm43!?cGY_vi@HlTxGgVYB`KuJ$aiqD?0X*-TI?FR)EYseP@E9btEDV^ca8uE@*2_ftsbe>UtHeJpPkP!&3r~5cM@KTk2<n;s"
    b"ZiLd3{;i#!9DytCTzV?h^D{Y?l)OjTL&jk6Xx((d$3HQ}1^Z`ny%?xe^J9rnA2`Y=7ra!VyED%S4oIWUMc|P4cSu<^TYLw3cS+L_sSEy7$Djvv"
    b"Fz&W22O+&O08Zb;a~-yhx&GEe(GD!_8HU7f#L&mzs2Z!7V#8^%YZ6txk0LG5{U*L}pR&!R4sEAxj1WKsMR4(2oOQTi$HIozo~74%7s_~c4noB#"
    b"omlI+cA<9gr8BJ}DNZYI2jJizRHa^4F4dy2JUfH}R-dn~Au4JQYxbM}!eM{}(1#0JJ2)IRTC(CyQHZGtxXSE46HCJHvRo;}j7h=5RxV}9S<g;j"
    b"-Y7NE74MBZB?k?@;+2(Q%L5U%dI!%|zsn+T2Pk>Xiu$(rOzEIJ!ER?1fQK@O7TI|kYf{g+va(e|G?DONxs@@H4-6jf{97~5FCC;&Z!Mq`=l&wl"
    b"_^`|bDVHUTdpB)Wb8Ke0RJGNGKUNA_m2*`mJ@srhd8Urh@2^Xa!1rqI%N5ItZBel}r#&_dWq@BY^gwg^s*QMRX=fT}t>fRtuUCUsXL^)KM!li?"
    b"*Wp_Bucp!x4dI)Pve>9+-VO`UJ4dqs(&)=wju9^nWt*gq*Lw$#eI>Y74oHl=pY6Q=2AFaAXsyNltO9ZV3D2^E=!EI}I#wrMt_Qn8Ey{L77roEU"
    b"U3}Ll5&X@wp!&7?&&=CRr2xF?#Xit12!dgY%MHXJDXl-?bFHuMS|D^ti{^DZLUn*Q7D?L}vY|)KQ}tdh(r0IrvEH34b-fFgaDmtie{}8bVqtxu"
    b"NodLx?X3MQW+uXw+(;Yd9Lp`b1IL_te^Vcu^0uS*>=!zs3cdKxu)G5|ly*J$wOpV)oh-v{<gMUoSbST-YK6!3v#TapS)>4ne~s41G?dJQi{*O$"
    b"j?$@@3SKA2T&|Kpj{1wW>V2zdIy#}_tb>*Iioa>XpQeMh<<Md41f76c`HFlt0Yw4%mg7O-(l^96oI|ijan^_$nfF3yB%i2DCQi>?ir)Msr1<pO"
    b"PW9Zo){KbzH`wc3JUUfZS)(NY&WgS(-IkEG4r<r^S&c6&__xv;OMzaKf#|HT5Vm}@bI0M4Hm@~6MK!g>onD2>Ow~H?B!28v*Vs9H!MC1LfZDlu"
    b"m~;T6bMyY|>CTcQNseWSZY4HQL_QDu-x&O`X5-^Mx&XSXG9%p0bP!=td7Dnj0nk(5<7Be1p{E|^7AXBT$v5UxDazaQn-c7)6<hCIHM~}CZ~RjF"
    b"hXIEC(P2Z3NIh0#2%{w?CFYVGea43&3R>0gYodzqfCsG)?FH^HOr}DKA@?;~p`A0Nw^HtYKBDQGYG#HqBBg0c@gv@ry2Ud)kyN>9$?Ax}P$z6<"
    b"@u0gJ%Zi{2NM^xHAS)oF<C>-SWlQ}<FVhYfdzkloXc^OuGtIN*cI#0U)W~b;rdSQgS%+u=2%7vO-lr8w3&V*^&48KbYAdS)#si)!{Gbt+1JWXf"
    b"n{KPxdQs{`5^cD)9oAGLx$}J3#?3#S2<2+2;!H8Ats6j|A@M4%DakxkUn%UizFU196LAO6_1*NW{3#08YK?=J(&BUq_A@%wwhV8`_CKTT5lYKk"
    b"cr9{vO-q$Ctc!|M9U$q7Kd<$(g|UiQtDqF^$0WXc?iU>7GI5ipCwmulU_1I<jtkS|#H<u_TO;U(&{+M&ZE1~tW9O4LzcWzr^8M1;+E^yPZkI;L"
    b"=G0MSQBlIlq<=Q(ILT9f27p(uSzj!ep|9XcG}O@;ly`5S=F*<*i@?Yy@>Jr6R=up2p2A^(`*T3YacKk(nS(zbhkgQEPN{3o=?Ilyg(9HUq@f8L"
    b"kL33_qxtaTJQg78bq95|6IlWWDNTw1IotaH0p&MB*JducVQ}uYQM|cJVP1o5S3V$-zJDNK+!AxW%$?s?XXtwsW4lyrm`o)1_wYlD1gnF^S>VE#"
    b"ELg`VA@(3yM{)-D5pv&MKsoisnPNcadxb8+;~{G@!d_==p@o228mL;CYjLwn*)yMgi*>cvc-?7DHvb4&bj&u6Tqu9SJVGOiP2(|Tu7|C?^7oeg"
    b"{DF<?%;yNS!E@Jl5CRrNG8+}#VhJpR<m6aRxfJaizi#xLm;uX4ukF^-#wQIW(}8g|DnnlxHR{!*HO#9^Khw;aLlwFKrvl0&{cq=;hf>3;JvcLY"
    b"aTM7C4pj#k<apmez5hg_6NTA+W7N!Gk=BKY+i3I`nYkjg^@U}U6G$6o0)24_DFT+z*wmPuNNb+$?<6p%XzI8P^3oj9>dz)@(AKk5N}jMb33R84"
    b">NqER!3a@4Olls1+YU?;O)uCw0Sdd@viI|Ke7Q3;I168Mb@~c~(tTd{@QjnQyZ{s`MtVDctb=o#$*C&Aw&E>>pb)or?W{D1*GBq!<DO|18S(9W"
    b"<6G_tG%gfA^(8)#meq7MIrdRx5Z6w#@kFgo+Y(iC+TA7G-T67<{Ygk4O8K42fmPyd9kMoqx(5l&VfZ{@lb6B%>+w=|-nnb7QIfY>0-#Q=nc-cN"
    b"<q4_*j}oSr6c{u?_{>K#dE+p|9CJ90j(I9W0Q;B}^Qdy;{#uKR&|@gXqha~msa%YM*gdMPjqnWn`Q)Fb4C#Bz{jg!={i2>PHtt`6GMFpN#4*yi"
    b"7d3kn-?dj&l|I{OmVM5_+S_rB^v?n+7JC~jF~x76-}ARSTXc-yE6`?$Few8gPAz>64j1{YU#EYxL9?^itjypI6dUJjpHy|$p0(u1KIq#5N6~tY"
    b"kHfI+2wp32N;<$b>&#~4P%>v)1x1RrS}PV-21N#adcPdO%w$@B-^vU`U555+GQTSwi#p$~;$I!W%Oqz;9|l`n%W-67J79uu6>9sGw`ppguDi9A"
    b"Sah}Go+oOh%e9lwY$%|9bs&}SOWNT4Ct!Y3lJX6QP)~Kcx(Mx-NfYHlUt@1C0fV1fL-m|h`Ae+mmxr5zv?&#eQ=QIUU90$b^CYkWn73RF<-g~U"
    b"fW-$+>$3wYQ4iEJ(PI)Mw;d)7zU+?FLIEvx96bMh2<KX0*mp1eh$q&-mowYbhM)T&KZY{Kxcl7A)kj^wn*=lEFJni4sWYw_(z^oJ(!m*%PKbtO"
    b"P!Iqd<;FV2ibqI)Mlna!pmRsX5YH(7fr<+OP>qq^fcb6a?_Il<GIux6aRwfPTj78xd4TD&x1PIe8v^AWZReh%$Z+vektEbu!l&+ms+D;*$vifo"
    b"V`&!jwEUm05I1+BMH!on>MX<hyn^sJcb#dpHhk@wSjK{H=kq-%Y;yF7b&bXahF#lW;=+x)*~;qszP$OxjLIqENE<PLjtN$O99LTc<-KupS_$gg"
    b"C)}o<TgatL0Xz<RJ&fQ`<&8d)2At)ol_AmW18&L|1*`C$;BLI0cbRFiZvLI_UiC5xJi{iluC>I9Yvk1pU>KOo*5WKMyXF1A#raTs6R2&2)F+~O"
    b"*LXZ<kk6uEaR!9s?!ST&_Vx=&u=lkM$U2xU)0*>7se<$R{W@pgmCG#$xRL*EIdR%Ot1naScmeJ3PHbh;qMWr&LDBVB9rI3LG_<TuTP!kD$(rQz"
    b"O`^O9>ijR^+ng=P|G$#wNvFs~C9d(D`-`9q)<$$hUwgJ^cX^Ig_v_Lg`}-2Dm^PLFRVtuoe4l6aQiH{q(Nv(rm%E_-vrydYl}LD*jp2p<vThLu"
    b"IEb49KV>!^DJC9L3{1ac$$nNk*fTJ(w|d3qJG&}F#F=&#>2DGGvQ}*=!<WCkrplUX<+4gCjtr~z9699{G(8I(dJy~E!q4Ns&VGY9ao;o0e$tLm"
    b"iTZ9xerrW0fa@*KNJzyfE-VyG*lO#*cRXl4v(YqZ_fy{N`Iv{1Rz!-GdLNLf!15>Y4Dns`EDc2PoszUej{@NYy@r+WxV3eSM%mmlq#%(}O4i@}"
    b"Bz|U+9@Dvpen!QzG{}%KND3&u8G_)6EW@R3F2reER8t!O<AGSdLo?WNrAi+l;+JlC1i&~;OI8{m4dS3Y+zu`5pA@KrFNG6c$k*P9CxzV@Y|v#2"
    b"ljxhnVOhfy3dw^RH9ue{q+VY~Mt>EXGu!)nhMwr1*2>1Pjvf-vmDdGRALuKWL=v{R*4zSnC*oTwvgSR5^z(OW6M7Ms(LX*DUOz4cBD^2Ss=Mkf"
    b"w>mLC-;O?L=(!X|ax*P9_5MRk;=5O7|9N~Y?1WPx?PMxB2JJuy$U<~=x8(bsJB>@>Y}#{`oxJ#W)%{_Y-U&Kho!l);8~y{R#C}~u%6?DLMMo!H"
    b"L;MUrQin>%=@yv~Sl%c!gz^}qb~DCYc~1nur?FY-%ho@5N*s<V!aO6q)ck2!WBnA*<Qj+G6dPD9K-!=<Bc7?`%rw=u?L-dd3uK0ElE1?1u2{Nr"
    b";ZLg$1XG-wF7cc=Gh5er#u`a}g*(Mz^&1F;0@}tYS?mB(ZhLMP#jt$qq)gn3!;lwS#0CyU+O5{iMr1-%h$GwRYfpHso?ab$abw~{H<&1Qr!H{u"
    b"UV2Eo`xY+eHkOQt;8;X=YhlqC860N1m#6w}Vf{{crFD(8S~BCTWGUp=-ltW`_srGTxI860<iQ=m(@g2Lt7O`r*kdE{0(1CGEKj1e(mgEcXCG0-"
    b"#nOPiQ~dehxUJOvSC1aD(;fQ$n*5%pBBea`h-XHi_aqM)-tCTP(8kLg<d3{*5RgiGaG}<WUhLAFNTVKy=OsRsI4)jqA~xgSGX()E>^N$3WBHX^"
    b"Wry|i0Z|!?fE?*3slv>e)-K1r>}(|tS4iLJ)v3T*C!&jgmU5oE!5?gR41i?lJ=-fqm936sRWJemr{&LgL(#i5?~98cCwNYFH;aLmevFBj!sXV^"
    b"nt+}Tf&L8QPa9sN`}3!<hA}S*i*<gTEeh4aQfvf1Mqvaxb*j|-7&s0y^or~=R<gIO!RprUqlQ%<*Vfv2LDcd0y?<XfO94Fdi&^_SN_1x*2z$R3"
    b"1@3EwtC`#>LV;pm@5%b2c%Jhim1l}%FM7w{P7^Uo+!9K*)~g_G7SGEWn*mN{0D@?Y_mchhA7e;K8HN}$tp9%25Oh(1J$vLKEYCVWTHa&qq73QE"
    b"36brh5tZC`0lb!0{xd{D&Dc|2AwY2#tkXKc%cMB`QxaT7)&G)(9(1rJKD^1*o36_nFHM^8M$pZEHItQ*qU*}EyVdc1w-}{qppbKh$~;5v9`Xdj"
    b"Hz0buXiBvu_qfH(o*#T7>hU_CL?Fwc$+yZuwZ>Ygz&|o9C!W@Ajh28JUIK&MYQl$SAFZOC_9S}~L}<|hBhzW5#-pHA{agM<hJS)p?fq#izcTO3"
    b"rB493T;(tI@+)GeYSWs!3BC^KB})RxTejhza=ff>$78mc{#EaH0z31tI?8w<EPb2j@r8I8Z_-8vR59G9gaL|CdZsr=(}esAW`T$+)tF#Clqr4q"
    b"z1l_<Z-(Hue3m+2Es{<l2iL!D%Nc~~@Rc0zfJO<;wppjIQG^PT<1S=+n2Lr<>@EtHEi89J1Nqt=HLq*edM;TAQvRuc%%}aeOD%C0L%T%sgE&9S"
    b"8Eu%}JtCTVdm@Yo9eTo0sspdtKQq{K62WPTg_8R<Q?4^boy5*ES5Dcscd6>R&HicsRR$Y^3tB?wK7ZYT4YcG)*}%2ylS1Yw{!;KuO0fd_{n0Et"
    b"*T+&M*Ry^BG4gw<JpGKRKekB^w@g?gAza4qo@mdqcf*U;xROu6m+ZghV9}GpN@y9V_rUgY`*OfRiZ0DGSu@VOsR39S9thbYps9q3o;Au7;#p~b"
    b"`k9p*)W*x4bYLrN$tURNg|*t~<1HLK_UM(XY!E=Wp2d=J>|!3nG>=FC?toV(a+r(yB75uC%su-3dWEsZ13UAqk*Ks#HloXq30o-d<pkQHE1;QQ"
    b"MnAuR75L;Y?8x{6RN$92J2=LgSpFVJIa_Ecp&WE!J8^NGEA~lh9dM85Ddnb;K%q)U;Zvk#3)#t{?#tpUb0-`znp=)5bdN#SS|d3%(`MTqZMB95"
    b"1FgV+PsX+*Fq4<@P2M--t+8KeE%h|FPR$0iaMynYc|B(t3THB0_13RYs?#c24nor;hujsF>qy^Zp45&tl%P!D>Q<xbr-6C+&pSb(*)ie4vP?em"
    b"-O|J^@#acuC?cLd`+RPV#+tN(``0}`D%&ndn^F8-&dh>enL&yfAmwaP7S$L<rdcti(N=DZ!Q|0Uw0VzAmEs)DTC}l!-IP#v&};}t7#qIjhA0Y="
    b")Ey_3G}m^|hfL;!2Y{T{_#A6u+-dyNti>UY(RG_GH*~YcUE0fvpWbalTpa&)8zI!a<i>=6JRr?_4eD9?McP>^gl@Fq2djvFmr}9TKBRyI2+)E%"
    b"heWb9DQhKw7#iKJTGpb;aFAkV84Byd+!d3b?7EUSYPaEi5wB1H1Fe0;xF!x5CuzmD07D5zZ8}1dRc{gy&ocOO^xexOOPePjxw)9iwSSW3u1NgD"
    b"rPUr{9+VdO{m#!ak$YkO-8<H|YJw6BXbj}nqO}~#d2IoZg|5N}<I-S}8GlJ(#`&!dr2acCmg$uZyN~ovKY8bVG`1SltvSPsOaSSDSXEy_@#8IL"
    b"zUt#yQ~qAm^m*xSj)?B|D6J+JGs`!8l#H%dae<oM6tCbHl$tep7+bh04byKnof@i<=2B!F#;>t&#4OoIwOsd&SVa=9(1B3VPlStKeklZMiM^=u"
    b"SxfTM(};kfFcc5-D}9p5FEf)wWNTg^xr6HT97mBk)^fGt=M=s2S>EIQ17tX=8C%j3!HiYFXuKD2Pi>>;Giu@<wPuW@L?Ww<!IdqsY^y)z{r|3s"
    b"-uo>p&Ql=v_YX;=V(WI)U!|#l(z4#UWPkVIDfYaOeMYu!JRDCsv+JPvjz4`W46UW{xL*ikcj>a@?1C7R+GGFa+kcaKnHg+Bm@^xcibK~CeZ%-%"
    b"CfH=H7jshPY8-}9wAeiRvW^7XC8;e-HeXEja(xSG<oeb`t$*X!qD?LII;iMIYv|}SiptD)xokzt@6<?Eilvq>>V>nOJZh7LXI@%iVl}W1tgstP"
    b"UEdj<2%di}7EGna!LV8MH$2WI&8N-kbmvhv<vV8E1hmiF9K=+0M+W_;XEqxpt8&y!IWS?~I_jNi8KXk1J0c`MCQD8pq%z&|G}{vI!$E`8-Gb?O"
    b"Mz`?KxQE}VewXrK=YD4pTFLg)4;ENR1{1>%&)M@Enj&Q@Ii#A-o>?QgUw@?#m#|H6P2E$cGB=Ym?roKrp_|FXUHZl*@;ASxEPr8Esv1h%iETVe"
    b"GaGrMS>ZL#JS!yn8O5~juXO9v>v<6C{bHSx>FH)g4KI20jT&f2wlVi@jXo-&HD`swzk<hiLc~*i7EdV4;M2;#TB<dTPoW&gcaRq%wo`o>X%S9&"
    b"$bs!tnqxuXzulI>>3|J{#I)q6X==u3-j#$h_i8sf{IA7{Hmg{_Mvoi~TOP?Pz4kE<Z$<1g!w&=gH8rczz0KbGAN-k*%6FK+8m4R<8QiUV^!EOh"
    b"Bl|X`9#c_Lg`=urhPYPx)~iXV%0J?tGQaZqX4o=2*WP_k6!x$OP9VscHNx|MhZx~gs!l#I$$j$w?(jip8hvB!cS1P3U<MWqyLYAFm<>!C1xU2n"
    b"8GQf!O`a6C+adBC_gDvv^@&0*;5P{t1!LWl`_qo}8m86v5;|APR62t7&Pa}PNywyYqOzASv@RFhjV!QmLw@$Pt16>A@u0$}b3qC1#8Cg4W2YJW"
    b"(MuG^ybiS+@XUCoIK<IX(ArSO?2`~*e&Co8?l+r<a~0__YQ06MXB|^h8lSe9jGE4%c!Rt?p-aB!r%~uWJ#B6<Niea&h%RV~jBXL!<T(6<jqwzb"
    b"@|e;1czEO168xkaj4m?{^7%JaGUTIg^$>gFj=z8tKPjB+Zox_uSC-c4!McJ;Ij5HYGTBe{brQ3S#%u-ymKAPkQ+UJrf@pl9!!=q9T3+s%M!={W"
    b"OpClZtX<Vb%tF^d=&s~=Gow%eH+kF{^}r*8-pUX#F6$Bj|FSl+BS91MSUPR&j@7shQW^(y$Ppwn_OlfJlBvC%3wLX3Ave%LHm+4HiqEZdC29v#"
    b"deT>irUkrQmXzmLyXl?Y^Gca$l6Wo!(WA?v&08OrKvn3u{cOgHHY869>3wFZI@-L7E#J3>GJs({v8>8GX{P^#w5<tjk$%c&mU3s!l?~QTCf~nC"
    b"KimL$@9T5ZN0W+L*4?`FHN`fOkiR3EC4`JPyE)xOnC=AzsL)uHO&fLi*3eO>48~*Q<@G%C#3o6yGu3^1S=Lf#v%3q^Er#R$<LoAa!49DmJcXw0"
    b"e=pNM(J)@8V;D-Rj{ZRNKbQ|CgTw0%+Nv4#kMaiJlgHN=`=@Sl{LyR7P#~w3PERwCf$;70EvI3fpz=YQJKn$VDT-|WQenMc{r3JDpA>)3c($!{"
    b"NQc&+r|SC#Qx<K_s$KgnV8|vZ`o{Fb^|sDPu&x6>ttjX>(<auUN!esG492?wFCp|k@qbJK`VEj27w^F5)`a73gn;n8QpM<bWY<ba&Jnw?Qpp{K"
    b"ZgFGgu)*H{=gpEJWw<a6rjyDX8Hp_UHtISW>Xc}}in7(IcJ;+<M(X4Z`{eBL)hd7u!zQdLI*#wU)&ik^5Lp;luV=N_SCzO=pb>Gvd5jf5i<+$o"
    b"Tan8eD%c{GX&MXtX%KAxlGeuDdp}Djp$&72QV3?S@Zny*ZFZu=EMcw^@K8A@ON#C_o_2cwtshP*#~aG?t=KHVXPfvZTZ_}LLKXsZ^j!)lFp8r2"
    b"N3HDL^M5&b9vT>)s!CQQW(n%B5mP<}9Cu(tz1}OajRIEMD}ODFh!?e`js7Kw81tXQ4QM>Wr+fRE_@$p!jyxHIC^OBk=1F&ab{}^EKw)_RjVO%%"
    b"shD+h)Qw8PT+0QnU{I|My$7Bcp^fA}so*~2Ms3g<rg<S1NNn3ciTOaYx{nIFl_N3hSR%I;wqD^qSXur_P7#w+%UDmLVM)Omsw*W+w0VNZy_5m+"
    b"fePC+)lGa&!R)Q#3FWw4gyJnDf{K;3Gw^#lPItiBk^dN=loVuKVljpJNq>NYV}YlBJz}-wmJ^4xj@$K>7)-Gf!XktC85aPU)dp(v;+-*UtnqLP"
    b"sE(jXg}0Zp{S;wGnr|FKTRMw#vqZXQ-}aU~0Yg4@WYkw7gE@EitOVU4=Z_4RIm}9oXlRKlH6A$KxtR90BTRb?byTO$^Cz?n+0h>Ne9sw|@;iCl"
    b"Ms2p`MN=5(eT-42SNeV>X@2x^cx!JvSe*=A(fNl}+?RTe(pB7Hv`hb|bHOe>d-Mpt192F_-#t@Gdyn!Hs5G}<buE|~WWjRIUu<2gQ*}OUp+)M0"
    b"?@(CW=_0#mEYR$_(NycC_&w8r4@bM7_37Zg3dUr}HDuWOxse5IkXpzBl9zs5+?H3pf-;NzuFQaPlg{FrX3NzGGdWRsT<e7Y9Ifp-ezamBbHT}+"
    b"2r33=;aO^w<+15#$YP40#SM8#zBF1FS}Zr>Uo`TN(5wg?By1_6@Md{QRI^6&w6mv2dMgK+r%s^*e>q(MaDJS;E&nucY#%azw9^?(zo$G4H<9ln"
    b"u-<I*NV|u==Hg8MxW&{r9$-?|hh@Js#wYs#4%>5#@*;Jhqa!A!WI);D@-X^rh28b@l#v7HOh|1Qmt+0?!z4TJIR+p_adr(&j557;<mM`oxHJGc"
    b"oX8=gzCYTkZj0%<ryU=sg`r|@XaCSz@N!uMsRcG80$rRfd&$1U?k(V##QF6_TF5Ny%1e(}e+yQ#T&cxSc#Y?XH^;zy7kD^BG~{`lDw7|JA~`+Z"
    b"XY2o0AIz|v(u7dEUO`f3nZCbLq#|@%9jwJCT`?lOXG@1-9iL;xgSIJCwvdv>y)1TX61Xd%|FAE<1M;R9XCIOk;-Jg|?27>I7{wc2t-5BRfB;f?"
    b"YjYteO8ywV@{8`Z2g1)gvDF&@jNP2rcf!X<Ni5(AR$ipf_cQwIDQ0lCUfQnj90>}YhfN5iIpCekBmUbFB*w_tA3=5fkKn}tni@v4yS>X_JdO1-"
    b"abW~d-_AN&8NHD~&hD7sIhug!&r%hXs0sp)u`Nn0JKY!tyK>3==et*v4^GPZK#9yT3T|-L{dRk!g)m2r^>bVG;68N)O+!~(xFn7)NTCyl{>6W1"
    b"EuGBePMwEr^8GNE0p~W5u!vY|h_8EYTILmw%(nG(3rBm?_h<C5N94PBYm||fL(3b5sPC=n$DpZGC?!j=qgl&h&jD~e#kbnq$VBI0Tq~pk$v$mJ"
    b"Dypm~!qkTf{3ploO%r<k6_QqA3ejpcKZb}hU}+e+0}RRUP#%OLU9!EQW`TR2+V31%OQBn9(u#BUnDBazV&F+_b!#GvCVzpMhux8=hP8#r@(F)!"
    b"Q|q%_dr&ex864hC_?Ui@Bsm>vwu}y8z7r`R$cJfOK*ou@md2$8hv$Lsl+<ZbsQt(wfc1<0Vnt{HvG;siQz;q3(HKBKc|sGylX^;0-iknS1U>^V"
    b"+I996cRSE3W-2vG8`nsN_)B5tFTq&WHO+T_Ogc**vI(+3O4mRhZk*7-OuwkR)Sty1Y@%<Ab2UtE4k9erYpa8RVTkfR%9kf_rva_}B!!zd_XhMJ"
    b";RdQIj)Wj^Uxz6_$%JoG@et#5K$$ylWq9(gJZ9HE;XOv@k45LsF57S^^@-B>7M86-Wa+U@yoVR^d|m%BaG=QLNT}PE_Ss?XfPO}Kq+t<xofP9c"
    b"Id<+-{W>;IAfomWYGf<)-t1gYl&|HM<!a=aO?1T_X1H`cnVBy|WKc2RfU3fkx0aB7Mr3=L!wcxzhnBDuFR^89*IPD^VCT0(gxY*5KKHw5us7_S"
    b"d@Y+^^Fs4Ivwdx(H)^wk0FG+stlU()W=)oZTZ+j#g4A~)aeJc9rMi5Z#Am7uIF#6wUPQv^J;(<GM)A_mn%mswt|+y0U8WKNf{vXH-S>iN3|k_g"
    b"HOrEN83Obus85=_P6G1(p?zIr*pt3~f1f$TY+C5ocE_o&)6{brU#`@kQs~P5AW@?{$>HHty|SZ&1E|?`mfw#F*}-arzs>FReYRdt3tDICeoX64"
    b"OL-NM343Vbcq+^@B7S!Oa`=-c#wT9Y#Rs5xZj~wbvQ5{O(N$Yn%<b&hijOTdT(SmTbw*?RWHIn#!pPe2P67;Z#@75R!sU^7#denvi8x=tkLb#!"
    b"m}N(iX)1y?qC<Q}vi^2h>ppyZsQWV+&sBQc-P`U=_JV;}ve}mTK&j=P$hom!p3kj&bLjJQSj$!pk4p9`GBJTb>UhKoTwPm66%3G^VuKr5Ve}?#"
    b"bH<k1I<aHsuI={{0;s-@Y=g#Bzo(4Sy>O$7fmx`RtVA|KNnk!ye@?G%TH3^%XU*y0OT;+5uQ@s7RRxxEA{5jy&h4bC4k&=V^Y>cEdr6M~Q6wCK"
    b"YmNa&!&5nsUf#6t4^lvEg^^kZO*4>Akc>0U>U%W)=eBi2?8WvZWm(=%R4aJ8Br>0Cc>PjOpODr667%~jjLwzWS79I5SgxtqUK89*Q&xV<nq%kS"
    b"MQ~cex!r@HHv|gF#P-4&Lb5pnM+#@8I}`+LVM`2pnM@T%J#YCBe@p-51qb5LvyHkWa36j0610PxgfhT^RXOpepaOK;iy4+2_pW~}l=&=PR0s+-"
    b"BHgs1*V%E1)@<~#&pt}ZGMklKTuYr(Y#Dd76L4!5uvV1(U4rUr?64V1XFrT+%D!y`NmpzKU}Cz*>e&;G4;~}`te$mifC*M3K5QW8s||nB8*So6"
    b"!Zf+-djQ3~JaB-G_pNR+O>~;&x}#=3bHpNdFQQtGU~?X1<!&w{rq%N)46$>|rM_kH<McG!G5_Aeb)I*d1%sVzg^zaWX_O6~1OPNFS17}{UhB^`"
    b"nyDwSi1$$HIlITzg^mAg{I?dBp)NIm{*EEak}I1(Si@gtA7PWiGs}QKClKIJrM^GF25{E_n_L^-2fuTVqkD@CM+BK*IlHsCaozHwx)jkoQAC!_"
    b"at*01AX{EkD;!CQ&Db^;V@KvR6cK2Z;Ad%b{8FLvs+we>T#PPDds;6e_4bm<V`j#rDci9BPqmQUz+W$CW~}7u-C0sJi>4GEs!%H<l@oF`%iLzx"
    b"YLw)K(Nqz*zf-Ifh+}<vrrxP*1@Jtc83M(>YREo`-k_;$H_cdh8ICyx8HHbT9Z$u@RODtmCKH~gBk=q)^n?)ce&od#Xn;1At~4>`+Z2{p%TIEO"
    b"XUuG)O-K7NtuhkR&;Q{JZCo71;rFzRNB4s>i;&B)#LJ%FTaxM|j^7+l!ZlhLz3KM*AqBc{ZLY_tjmQ=Z9^V+TP=l&0$HvAxc4wZplA_dK3yx4P"
    b"EoID8w*F*}UAb#B<^~8En{0V?XOOw}=KLN<YX76}t#}Z#PjZN(;NrgiU&s*|Q2jQLKQ-#fuaF(P<&2AiNmwyn;gXw!iKZirDIwsEC^XZ$Xm-a~"
    b"-5-QXd|F51*Nm>IXtr2l;I+n>D;sHI_ky;#&wp-G+o%*Fcc{m_?%rk9d_(I;XOc5Zg<qvsw*fG-#$humwQBWspdxM#NG8X}GLFR6YM!iViY>CV"
    b"mcl!*4(G}k-0y(>|8fBwrJ3as^T5&!Fs+gnyi8&oeOK%BwxSN=_Ya0-wo8{_<da!N%FWdGlvZv9dOJ}*`v?;Vt|AS(Nv)FK91&aVZj){#gt`rQ"
    b"rO8}5-@zlA)arLtId_Qpa~nzQa%6vddb;1^FAZr8Ge+_bkY9T7Jtn-slpd63>`3A{&C0q7FteOf4lTAKbmh)|h>3NyuX;K=v0sB;<w|`s5CdZp"
    b"#qlqM1FhG#j>evoiV_&-;v!OOqFu=F9^z~p$B9wnUydH&!5gLpwVZW@-z_VW$<{h<X|A6bfmh)ZrUgWT6soU)w}WRD0q0Hx2F2~k$|^Zd-ZcgK"
    b"OL@+hTw%2zv-==2I0@!h+ANj6l7@N)NLibHJ%7$@a2jNCLRxIiA~Gtu7ZTznPoD&NLcnqh_mMgTTqLXhs%cae)0?%t1AxZI=ADvvV>9t5{Q*4-"
    b"TBC?iO(FunEN#yi$c>8l$=@VHIE6QI&SLK9vfEREC_=59eKS8rrW^O3b}o^S7~K&T?K5Nz^lz!+7OxX1i<5>@!5)pkcGnKhZSm&v59>}xmBn?s"
    b"4^6Mooh^vY)QKfy`t!AJkOIiQ%I*%%vo+&WWw0q(Dc&q;?@3Z?@kJ>Yx1YSiC}XdhQ`Q*zZ?SJvw^VVL-~O+^!ttu)|4r3-r>%}UWIws@i5?FA"
    b"O5&CrCvmPL6`4mA+p2dD1WyUHXeB0KP4D#gxM~R3G*!1F_zfv@8_!_N2eNi!$RSDnU<qa8Ty12-XfH50{Om%;@v;_`rPcan&TA5$314?q6x`ew"
    b"ZWxd#vAk;Wo1?chQ_btm<A1cLYp6kw2y@|cyixSr&l9FCIYHNW!?2U8Q4PMSEqw58UhqIXtq*CEqSDvCR4u?~_#L2cb@(?6(wf3i`>|{js$#;c"
    b"G!a7?ZBm5Dn!cSF4q>QkGoI=9N2ufDo|)EOe<4G8;35+prIrlO$Rn2)XbpsVlHJQ7$^~Oi>|=LK+!<o-eg<l?J9dd#s^if4A9bkFf0OVGr7r5k"
    b"%(eiNrola)zk!4!cIzKnnS({aUu?*&y54<Yxon1{c%^trDdQhUS88a-K5~@bbe?z{;%05vN26^N_EP;c7ybIU3`<XgAgPCG7aVLkO!N)b7}PDS"
    b"B1`!iTtZ8$s73j@u)?mtJf$v(iMlj#+KVG_Rh5h?94VWcA8~02R!rdi%(5M~^&Xn2MFU?Dp;Ol1r%4M{RCwN{+k&ynNKax7(WYKsa2nqVo##;u"
    b"+u4p<&9cmd>G+R8x`sICtiLnEClsu!eCZy;fRs78PW&>L5{r9Lpo+6AD_)(jg@$K|?6cU*QU04<(x2C#+4G*0ap9|`ICxdq`>X|sS&6{NO^ZG}"
    b"6~NM1xj&;U)7qiTrcige!@;s>_;imeoc|A=jeg+GPMDIMs4%ZTkfSt!kX*#xe;tkQhL_m@`DJ)+8M?T1{M9tUT0S_t@1|F$ETcQRTH@WK11&l1"
    b"{KbA<rZQrJ3~6S1aY>qcTgi3$sEpNIWfscvA--}sY!ScDOda5$DV>&kv`KAAyum?V*&<{NBxnAfV1ohFYo)mAfi6y#J;U6U62-$|OXpYx9wSs^"
    b"CkNNNqe=R^rAg>lv|Z2G(20oQ>XT0TaJA=m;~Vq-XNb*wCqBeNVFXQRr1wdib&MVPNsfXBZ8`tKA}xbbDX(q!&pjKt66q|Vqd~sQjwgJgO19wE"
    b"WjR<!XhsLfukJrx44nr~R$3F2)Vp&i6Nhn-O{(l5xC2Z7nAY~vf!YDdAlu#=WFp!Y`;s87$wb1v0@Mr?D`N?cR6(Ky(NAotbCw%&7~1_3{n-w`"
    b"OL}!nFn!dotWLZ>ibV3p!xF)nV`?VXg-)W>pJgKN;SQZ5yN&!x#xIfd2n^yJItqUf27pSijS_4V%WlLoif~G&H3n)Ayq$r;+e8MF8rX`xOSuUa"
    b"pqMljK=?GnJuonJA;V!4!}c%2@K^wvCbP2`r#JRsw^T`hxFKTcU`<0D@t)|Q;h8c3@;#`Yeiu;cq^RE{^ye?aH395Ze%af?Zs{}ocao-?(0U$K"
    b"h0J%)WX3Um6$yA&imW+tBdxZgrS>|4X<AjS6ArMK+wAV&f8G6dLfSgxp}<U639%+~h*&BOlEG6g5mM(ZC@Q~KR2s5ddPp`7PyX9$Al^cYWFn8W"
    b"3AlgHO!8ghE(J|7tD?0X?LtW&Mom|loBaMHF?j`TDE4)p;JetbjJ*P_jn{-fxOzY~(Vu;N)+67ka5S>FhftI5w56ahX5{+_o2ej7&@7XyHqZLX"
    b"E)a??2zPQZ)<c`dS#0lrqH^c8cM^!1M|Xmtb#A2-x_X$TK|PQ1d@1M_o=w9=n-dLk0R$T;S+6$Ne@3ydrh(R(XgE^J2C1}F%t`KpO4e*-&FxGj"
    b"uVl8{_-xJlgt3kR5y=n;A@A4^6VSW}ytZt**}V)Y{21%f=*AKX<5L4$HXXei*t5reC$F12v|Ph%nQ@pE4rDF9>%2nOc%K*Kdt~ph(ne+9vE^Ah"
    b"r_<8{me*!y18AAXDeL_^^E)TEWUNd9=$KhGOif7hPimC7=zjm%N)pIL^&Sp9tQBsff${edBQRU;Tv1Tyx6c--uIT{c`#P8^Fss3gPz#`@__s2#"
    b"=HI*S@*>Xjk77i<mbG@dW6vf60XZkEFb+1b5t25EXV$NwsGC$Q%e4MpUgkp^pV)SW=($(4K}epdxvpVi?%<ipu*NFFGzea95urG6U!1NH8!8ht"
    b"qMJRMtC#65$ekNf`AYtB#D^E>`dsCQ|3dM-J;Fu<SMi4qnS4X4ai<krroF*eb$@pVaJ$1nB2#o4ie~H)+m~XzD{%>4wHLk0;92*bCFQ3G(x~po"
    b"=zH+MpYf6Jg(=jS2UxcyFt@hfR3vEs$^0DBp)vz%7_A9GmsC`AtWlFU94^*0tcqb%)_)JbDg5@wD0~ZU*I=*@d>@^y02tH}%Hyc8lF#cN!E<j8"
    b"rn_sBP1*KcAo`oNO4;8B{9S&>R*3k$7ZUF4b-RUDGk1lzENUnfg$XI8>91MlY2=;-eJV~)swiT{t7lPYV&7d<N1BjaBuBW7(K!<i9*JLOC}>cn"
    b"L@~3l0q2On;)S2-O?|s*s^y0Xo693V7E9EnFlR02x9O><&I~m#A?;#yi28FSZ0;a<`CqIgH_E(1Jv|O2lOadx9<yv!%AmVtNxw<ZzxOmqc)d5G"
    b"OC(v%T4`<Xmb>bjz${ZTeDjH)7K0PLnw0H3RhbpX_1CL?FGE<rsK;rxzMparQEYLc0KBp%rqI1g+yc9b#xuYRhmkqIawv*2Mwh}mU&#U0<Qtof"
    b"kS6&Z!AX0~%l_9xgXr(Jl8$YvLH=6Teia;aMW0@_;-??0J5B7=V@p}VEvd*1iyOOQ*k_${b|28DG*EXybhAHy*-L+<T9cz8DChl~7^gt<k<KG`"
    b"^8DuoQf7tVG|Kg+>O#!4)eyeEu2r~Xik&TmMps$(klwtbT|v%Fu3=9McnQnjZsrW=cutDQMjlQ@;kiEBFp{tV>_mW;q-!Fsu?DGBIxo4VuO&*|"
    b"@KUd=d!#Pj+8qB;`u$J&=gOWsXQtdqaD^a~8?~+j!}bzCoo3&8KqFu{GJ~Nz#p789BF#lofG5JF9j{&C_xPOK<ZRgHsY7`b*<B@z{DRb|+TA*>"
    b"S+5ezsb0+D0%NpVWHuXfD)6C7tU{WS(fS_Q>0GB&nQ^2)bTE!uR>k2mtbicTW1#)TiA6cR&+&yFX=d#SzQ=&whlr(@rV5$r$F|yHB+B|YikJ%h"
    b"QqO$XOL>pZ*1|~bXBt^x=S`M1(5}N;dx+YbJZLz}%`kubaxBLbOhtoROBUB~NFj>M=)%2wtpqO)#l-}WfzkZ>nhA(=(`ChRc+QjU!!$_~2xYh0"
    b"dgKl*zo^<*w(joO_=D_Eg;^;91Wd9^Y)LZ0bCR|E0yW+7mnNhPZIwLxD~h1VAN$f2An%i<>FV#{XFFrIzrzN;1-SV(u30t5lcr9jM~}n%8-L1t"
    b"LPTduSwFt7yC}LAQQF-#S><=qQDk1)hq$~loLL}oUo^iBGNX@q|B?*t#k!CW8t2{Rl&NnF(3?GEP}H||+<HJ-T2v(&tTPNf5h=`LSb!#R5WB<s"
    b"xTR3|es6A~{V%ZQjZ*%W35x1w0`N3F{qBH0r5a0fyEA*GC-sx@g0WY&UG*Rwi2B96JIAsXwnyxU1In%9eO@NybiM!y%aP_4Xsr9T(JmR0XMbGG"
    b"Tgn50FNN0?sq?@6(p%~dBg3HtUZcVGY+w5%Izm?%2()ffxA#JHBNFo3E;|QxM@?@2JX%L#Oy85LSr?bK55Z{32~hI&R_td&E;XV(8nvax7ztWz"
    b"H{MmN`X9qSvdI%OeMJK~%3r$LaN1jmV7gj?YzAygxst82CFLDY=8*2X+fP9&dj=soGkol`>&4ugh+Ga&l*UIKXXw$4*=Hrd6K(mfoeMW|9mN2C"
    b"XAmF^(OMc|;}^|&(KJrtt@TUf!^uRjbL~@Knr6PU87Ww2Wrd&A*+Fzu6^OTBgXQXPvSMSPm$jCOsg0EKCND84Iy#S~eKfSaCQktC*wL^LH*Zv0"
    b">)?Oy^lyPSI3j_WVy*bXGG#Bpu+AdJ?ua*JBUbU>19{Vg%0Bhwx-ztr3P9Gg0?z_i*&NVLgV_8t0p%jm!<KC7Ye(e^W$VcZe)Xeu5z%@bljwU="
    b"J9?)K((S~~9Q=sA&T%GkKf+l!E1;<YTfg;;j``_q-;$!xsq(T9y2hhtSp4&8Tz~c^z7uk0TC{zJjUM^gOnS5P)^^ft_DfF~kQW1CHKkko7{O|&"
    b"vUjtrU$cWd=y%ZAGbAnPRe`6RoV^NfK!mGH)8>Kn@v0@J1SWaf>f_$<i`}0Y62j-memb^RkRY2Hm+yvSkNO%whFXXpz@P!aE&R>mZiEn#ZV5|?"
    b"!_f-PVB`Cx0<k;!I_VdzgJYi<Lstx<U6L6(s6YhH>}LvbJN3J~6zcWwCM^vPf0&4glp>x2NwL>wnHm_kDhD8DFE9W-)&K}aPa`HyxTw^fFaa-R"
    b"r_=c7b1aE6DKHPCs=bFI)>UV|V$&(_Gv=!w936-iNt`Rv@x2ALS8K2m+1@ntl5Ng4qvSmz@D5h|B??obd`%#fUkFUHs;i*LCoGv%O17npu^0o!"
    b")MgZ??j-2&n(bJfN*B2nrCQG*;urkT)@Qqldv6iAAH`5=J4Hg&{9C6TqX8Fh1P9p!$G#ZSdw4LSi|+p{uFo=iY67v6eyvNWjMj;0``%Y>12(ae"
    b"1<wDh{Pqvvb8GZs2%G#MkQ@s6H|8oG7u3ocDh)7c1)Bcn%jARnK7_IIZX<Y;(wkF3MF1+1N6Cl(UF^Za+HTn|Ijizmk)t+v{gv7JHM(_#<(zGr"
    b"YG)n!0qN$OIp5XbKv(VEOIqS#{JeMsXPkOxHdPTZ4qHY*Z%%h68Oh-wgpagjJ)zCQoobH=(+7OsMWGQi!S5<^42t#1#0IYR$A*znkB#?2E?U-M"
    b"cAslAMZu`vgzr4UgQH;DYAtoJ4ohr19*)A06f_pGBh9m@{tGz>_W2GbP);O_hM`;|IddEtBkk9-M1H5wJ9`AGZ=V6Fiwj@o=VUs7(Do-u7rlx}"
    b"7k59ll+1Q&|EaSV7Pu>y=|8BJx(GR<dyyx*US^*T3Gs&dTE}%w4!3%{I6;-r;#tgr>09R-`mX(pRlrJo{2uUI<_?lK+3Z>a4TB_dF&S%<6)8{K"
    b"F(7;p4x>*10svpWi**PyY;(+rWb)o*S796fr7^GX(phZOZzNPm)c0s)=OC6_hVv7NRV(_w!y6|grO+zz)=uHR{;*Ue2)%&N_HHL5l4s1~qP%D}"
    b"gor@VnLGwL<Y;(WR2ak`7G-qABE23Uk++VNZQ&RcB9z-6_QJGC@GAv8LAA5i?j`E^krc7%b+NR*emTYWQD$N#P&Kt#0l+mS-I}Mx!AV{GlIRK!"
    b"Vvp!pd!5yT^|})X9Sz%s45WwqZpM>zq-73m+&QJXfw*Zsa55dRN7`pl;<jI$u<c6vhh@fdqYpa7irGT^Sa7a&Y@|k4zH!-s^0<*_T|f#XG)q=?"
    b"FH}}jg!{FG2f>=*fGE?P?$Ny9F8l~?e&4o1`;<QiT+0RN=uj%!uhXq*Haqs)5PK5@L_%tg)95DK{_)lTCjZ=9{a+P{d+=UWh8fY<OJ2YTTh(Zs"
    b"BWApNfGS1*DS#=9xZfKh-whc%&G<<M+Gjzqw>w~;P)<#xJJ8DgOc?lGy0?RmW;c=1^wx6N@ZTo9=^ajEspl7hF(2M{Ls}f>r2Kvo2TH(~zjXBH"
    b"&tXo2w#SOMaoLl~?vlt{=k*$)j68jUv91Jk(&Z-$on(J#kfOQVNG)%b#YI(mDzG~IZN$8(3RJSjA?*ocfL*D!`9@B{y0y?D@h*PI>i_RRe&-rH"
    b"HKFtub<EnZLeMZAxUZBJCv=*D50xL0lhz7iBI;yOUd=V#Ghj}o;LzsjcEt^=mcTgvMKpz|pP@zqCdS=?gH85UhZlh^{D04>gUp$kCSO-&mzrCY"
    b"c-F;nn`)yp{j8XF)VT)VlC+OCUd1xvSKrjhp}MDvMIYUJ?Pmx46lEiLl>~hM)7v^LmjZzeQ?u(uE-G3e_CgY9!ko%j|DrxO-L%b7#?65*CB)Zw"
    b"{8ONFtudUj#?Y!=l`*%sYA3Hse;J<VH_*!?XChu&A-n*c4sHkR_f7KhbKXK|UUX=b<@$9w<x#2VrGrjlT@b4`6rSAXw%s@*Gl`;2u5v+6n*n{0"
    b"7vt4ofY=t;&1x6a6)9zmosy9T#G-9bDRGXo^>CxCwiI^_$q|6_CB4}Oim0EKIRDdv#-B3CbFRjy5_0){o^xS73{^@du{IeoyeW#)uf>1c08PjK"
    b"noBSY|7%pM(830=AD0qF1oxKmL}j`>GvLqxUF{1=j+jdY-}qzi7IF3uMJbkic&9&AtJ+k)xg3^1b++q)j^-?YHMs`mz?0x8S78}}6)eVfb{c0A"
    b"TIo>4+_8Km=~*kNrEOIy3XIqEQx`hinRpvjlki5(&<V02D-o;f=eJ^vDIB5Pt~a>uuaWfL%wo*UR^HnnMjb`?22TN?ls~5tV$K@d_xy3rTuDsV"
    b"bTaM;;^{1V3RaOI%Jkn!wqk#=PW&ZadOYmtn@`Oc)e4p3HDXvPWu&O<kkZo~<ep#D6Wa_>|44Qm!f*`kFVss-Muc*#nIm?@nzz$RK(R{W4+yxJ"
    b"XYAEDx3fnRjY`*)DQ0>iD|)Qih>Jqq-|_!`ucjE1r37HyvvX22Db1cxmKHZ>=*-H8hl}LiXJ&=ET&}hg!KU5Rh$rx_R}EPCG@ULKN!gzE2$5m!"
    b"_94r7Jk;@07$#F%ifX=N1TD##hCOs6A7`4t6e;K3sw@rXlOvAFOFB;{t5k_crZSes9&qPhjtc^;a}K7vPf^`yoAf*b6kpruAI<*tYk%Fc@IND2"
    b"_Oq7K47<?AIy;XSJw2hyvkv%cze{BLl_7gkz#OS&=jpr?-WpIQECOMGf)fQ<j%m26;SVJwID#B9a;8W6s;*3JfGAhvqV#4QR*ra++P4E!rXHxT"
    b"G>Go<T;A?LD8E6VX`%L%s81{OV}wHGqu-<9HMhCyFrPv=Ej0Ndh9+in6`vda(yH}qwiPRH0j(|C%j$OSy<vE-)OqPxt&2FFGBlY{+{xt6VkzG6"
    b"d(7C(exrp%79xWwhV7aZKJAmvW#6Y$Yj0S1H}g$FvA)Wu;m1y6;5{RvUQ21P8^7vsP$sqiB&tKT)&fJQk^;$3A(^qNHOY8KtV{t)^#PB<mR0aB"
    b"Y32Gir6Cl0|6IqmV2onSt`-TZLcT1_fjfX)=_qa%C}LwhY$ItxFDdKKfd^JkL9$W%-c!b4yc&VHV<_r&0(Cb%2+iLd6u=_ezN|#`UP`rQz-y5w"
    b"$)JvGcN|W4j?6ukw_L{i`O9bZ=Rld6#6)MhOT9DzT$>z8dEvoRcnx8)eC(?6_nfTdZt1HPaBdtP|D)gSUon1rZOu`7iN*(*)`l?SMYHbBkMt{9"
    b"ajEJv$a-pZiaUMF2v7Q51Y+SY!`kzRmK2<yCcZ_nvlZxG`D~itrBu^!R}R>98woCPL$HtG@)J=I%LB+M{i+yV|7H5DW3oaidVX#n7e_-1{88z}"
    b"84~>u-$#0kT!}RG9>}Kvv64fJl78FILzu6nC{Xx835^aUdt)G047FkG#}pnB5q;%*{6VjcBECB4`?HQwrO;4j`(Qq^)pGuC)zEjC5gtLQW>0Gl"
    b"F)Z$Hc?^(L9X;Clw_$tGboqmm9yZy@@cRg&(&7WO?<1VMm@|xxeqMc4hVR*OGA}ddu(i?N10AWlBg*>r?msv_u{&9FmTP)x+Vpdos_kn_RiD|4"
    b"w~Xei)BuZbYvlW#ut4R=m2#hK#1B+fCSPPRg*2UBE}c&iSMnA}M_HP)S$cB02$`!cqrj%hHVJq9DrTN%E`bG$uGmWL<J;yW>>+DP!HH*6(}LYJ"
    b"DUL|GPl|hDqOEYnH}+E^$zLCw!QV5H8x>e4DRzU$Ju&zH*lv;Ij~>#*k8i;_uIOeiX?(xW=5MRilHK^)9bkRl9x90dyvLbHBXoqOxxZQ-gN9$F"
    b"|1|!63tsrA&b_=y{_SNB`yCdL;{Gg#dT;2I1}Dg(xt&<K0pLH<i};n}jDQkJqje3mI1l`1ds=9@5<@`N;j{%|i3ej6@ZNK|UD;?9N*HH<*!~mo"
    b"bxRO>61iEDJR|uW(Qik>8#j7Ssa*Gwby))X)opBEcuqjx9>)DUlYaJFMr5=2Bjfku9#aMH{YJ*ZFTK=V@c2=DdiIR9oW$6Ijyt&6vqW=MrL#zh"
    b"oOG+G7kUd)u=V$X7OeJR^k^Fz)}Czi6)>ctdkW#*M(|Q}))8kORv6iRYc6QMDcDqS>J}1&L|ut}mWOrilOLU0vB*BPn<NvZP~bPy%XtdFTJ>&O"
    b"-YH(F{8PKcBi17R7x~W={OUyAOX_GXwBadI4u*~5-a3c1fzqi6C)FiLiR^dS^_*p}JX@whfl)k_rh>T;%12#ij$p<)(+w(+E2nD#a&e6Qwe2*n"
    b"2z{!b;FSEw`f3i98c#L*q)9b<>91J9=Fe`vDi7qSjzmMGCBM9eVU0Jv`jrXl8RUru&jG{c7P+##o{?qyr!^Z4+x~kupAJ^8B-!87V)4**pC!Ku"
    b"=-qOXBOMdQ;B+lZS?15gA`@kicINCjGq!K`P>PrDHze96zOlTt+<RsU<{oiZ^Yb0SUWOP-JyLF48TMP%|8`9qQs#XS6f=9K|3gLq@2K4FwO)b;"
    b"MY!@lp&j6B)Uk@;ORfBddq1%U*gPgK$08|-0(_6JfD1pm?S@2qj2IkcxY!6I8XA?Jv@KL@wRr2K+=e$%8j*p=*MS&=>@8kLj!8U63=+u4yL#Hu"
    b">IJ0HE2v}&G=&Bp=XV}3Fxq+d>{7RyPkiqRv!=j?xpioiRC3C#w{dAJw9?!(bk0K?SROdkFyO~TafP#u|3LC@wC`#-sEV`gR>C`+%=Mat;u9EU"
    b"dCHVCnn@8=IJ*1snSzPYf)ZwONghh(BMCpvf(!4pnoryNypv*`=fSpMFER-DHvI-55(y@KTa}IYn6pTP#5OIRIfBfSM_Uxq5M)e885_i;I7ITH"
    b"FjK<3h&ZF>``55+0q8NvP`SAoh+Ld$<f+^FpN=cGNm>WOkL?&q*u(S934S=`V}1k?ij}1>@rmBGj@R(m&f;@#KnkOJ^r&f7!Vwn)#M)gt*fH@U"
    b"&d}Z%?3GkJ@0!vSpM&&f4LCu?|4s)@8+J@^pfM-`r7%lWqLMZtnx9-Jh6Re+EwkYf;(q1$%!dSktd4!ssnAy&Ap`fN!1Z>S@31n_{IBb{jyb%k"
    b"5t!drhOF=W^l`A#{K^7W-~R%DIxUp`BWTsuoLs>_b?lnDO9+v6xd2D+a#FkfEPJE+R&vJTN7H+~<Iah7b(g$gDrO&N(nn-ULrPqDB~<ShcJ(Q@"
    b"Im3Osd8wHK`7>N5cVz1~PPCTgkB69hQ=c7jrWhYz3`OKKp0qb<@ISj+d?U<gHmBz)V=|e~(K862c*jZVdY8~+!0_Er{FBsA1p^Tjy%SSJad4MT"
    b"szASbj{kmcp(%S5h>fnBx2-!xgHYb-ZqMY`D9~L0;`bAI0A+VoiP*{SiQ@baY!m8HrxO+JHoX7MnEGsKovYPC>lYx_7*Ng2rRJAPmu1q{OLd_$"
    b"zfF68v{}veYn)LTO{0H_#~}?<abxUJ1_TgueZkv>kTL|MI4?$*ZE8(|Xo`Il+3|<tq<kcPl0QO#aqJ_89!>E&h~jNer0PJhzy<a7b47#+#nL>;"
    b"@Kl*OzYFp+k(d=5rTBf!r`L?=q2Fkn&UQ4%ujsnFHqrexsbQtMzMSZV4u3!Fq<&<5b)Q6`Rrusa6%lL;{nHX^t(Ho`9-!PeO2wsGeT_cmM%kcE"
    b"{ge6F)uqHNZ~ZC&^3|-Qnm~ITT+XqHfc8s-`B(S;+p?6JKIoCeK`!apq(+Nbubf&Oj=~Aqtdc5{*^|g^N59b?&7@hKKG*-W{>3!JMKKs(3RHCW"
    b"t!ZAn>#N<`QyQ0Yk0kX*Kp`gj{aK`nP2-uof`t8Z2o0*tb0@mQo-f_Z*)Xvwht#(~fJ`ZYr3{r(NuLZaT_oD<q*Tob$M3{2VCXYAQP2NcVCQx<"
    b"D^_C^D5<|B5}pa{T2%1eN69|!F5d<MLmW@!_dvs?8sq>-Mf$y1K7Q#Wa>C&;3_u9u*62YLS4S%62+*PJ6XV%|DgoEpmcpEi&iW2~?&P<3tI6u}"
    b"ms{MJ*l^68RBDOxF?Ae-7UD!ZQQ9Rrt`BmDN9k#6x(AKPuOUKXqQ2~@$AO-O8p0#)M=?Pz{6LvlzICl?yBIzNvRxTJD|feU`BxfLeF6865Aq)Y"
    b"($OQEq2MSJXbB&0a@tftWs<P@8Y^K8dJ(DVXmoPBxRdtYca|A7YIr*S6+L1ht#`CF+rND4CeD-u-J4`DrMKK<DqAkoEI_7Re)Jy)iKO9eP9sg>"
    b"TkyujrciEa_YK6jqHUnwT%;Mif7x+CNdLq|w@<EhK8;D$M&;^dSAga1e!e@{uWLSjWW**8_UyEj9(i*2BA^GXnumuJ;J24@qOkm(v5W1-u7PTS"
    b"DTJgBIseDUSUnZdC6<hhbsderMP~pWd~b=VqGi*Q-;nm$Nr6L2!b39>q38aE+=~oR#EjWVF4s*6bdsb1RShnzVcx6UAGL$s!w9GDTDb~Pa13sv"
    b"Gr)2r)Yg!Qr%L%vwG)cR@SA+k4{^Z)Tx_U3E|Nw(uE)glw0@RM(aKk1U)V3#Bu{-?*Djv#Dwi9GyYnxF&JzIVU&+ByVYPZoNq`1VR~e?uI+;={"
    b"O2O6Eiu7Pjw?b%gr=)k77%+TAM=ciaAG;x1lyCen@Ltr)Y+#;~g)f<<4qQTcjU!>zb53AsNnuA~t$PMKg&Ln|iJ2EN|9rpu?RLic;pw8)Y^8wz"
    b"N!{zh?-IC=nYp4s<1uY9MUDvO*T8l%KW$sNEz3R|O6UT2zq_o5mb}nD+5*(2&5%?uhBS-;<ULVWN=y&saraiAb0!MW{M$-?2bsRt+SxysD-R^K"
    b")G)<w19vlu8}3(hOG>RfmrfiJ_n1?#Wn>w2&>IKL89x3HAI@Uq%gyl;F$|0g<f)dpmWf%6)I{pOIWw1ThPPX)Jv<U5wxmaP{9-FC&{rSo7=HwQ"
    b"7hC#zFGJY@VLVd!t`qcqXvh7hO<0bLyP#n4WQBqbyUctJN<_wIqJNn{gd~g%Z_@`Zi6H;Z0P6Orrl6hXdYtDY3uS7x3wR3xUgn6@WG@YOQ#FPy"
    b"xJ-kyVdQUXJ9V2l#Uk2Ub`l-B2k?KO>iMj)Jd`ZHPp3*uybiDTC~@g)Bl-VrnQBCbD$PrRP+=8jrvTS@BuZ{8*xn(pvX4SOfHgfX0$=2YaTc8t"
    b"ujFk+r}&fk=zq{1F$hmEc3L2TEZ6rPl~}Dg4wAqCx2?0pTS65G5jbaSrC8Lfq?LJ53GUe3MQS>7YDx0k(xy&_;yjZ$J-k(k91$$&D>bQ4ew}r2"
    b"1YRAKgdd|>Wuis>U|MbIlv`lgDgAm@CvNO?q~EiN<N6n)of13o*-f@K@wU!p0)f992{FYq+ys!}D>`66@`{pc5_X(pG^TIyg}zV+`@ve+Fw<F="
    b"r{`X3LS1nVt%u|Uxw>%+xxm<2tOtCfK$Eekjl<K4L6APN8L28F;S#jn|3#mj)S()7<GZEb8I$jyK$EJQR3jmZyfp^=I91NuOcH;<_C2fTSIH99"
    b"ZCRe30q)y9uNkGy4W+dH%AAloVuAYX{k6a73r4N{nu{rx1*pLs!x;r<i?=N+dM3tfkk2*5{B0f`(*xJmQRIW>&B)O_8oOZcpYv^JX@RJ^nnXX1"
    b"R0y!hbnrQ^kkqQrJ)q1vL|y@9SNiL%Lw9W!%|VRI5!hiZIQE%hVE+rf%FEy!tW}u=On8i^xF8ugDw|-!wD0#^j1*0*sD;L6jyz+sT0qi1?CXd?"
    b"?3jUU?^twK6OuL7!0Uy*3DfV%c|W5&`tgfp*{dq3uQuy(_CR;Wvz1x8@k^3=J%y~E{a$O#6v-&a_XdGJo<ZaF?-V^U(>FpxZnZ55@@ZGzZQTS|"
    b"l$1==;KAl_fcVXU$reck)(lE(T2npc-jcu^ny*V^cDxPkb0+anZDp237ByHa&wZxJJ(hS_&5FqBHYwWnTje#Li9D>d2olcdq~Hzs{WteYYd5}B"
    b"571<s(#BOylsd8WrbzXBT4c7lJ_-pIOl&n`Sl&cni$t+ZP>Igs*rKr=p<|YIv}0plgD&AC{Xjm9Vqg5B?<p(A?#^aqjX_(fBKWFH@pooB5%)?!"
    b"Jf}_PJOM(qnEA1n=Ttead0$CuEHXyKgHgL=MyskN11W*3@!>PfgCzA95fPD@Kd#8emUDq(FwF&L4MFw$b?SzrYKr1+kZ=!MqRZA~_|+k^y?SaA"
    b"vt5SUWjvRO8o|~&$)YZwq780y<#WO?JX8=zMI|zZTm?2!m07eg!=4lz+h~24f!<Hb(U$so9j%qwgI!%SOj70VY+Cd2dwMjNC@5I5ZdZ@d66*UT"
    b"{i#KCdcR-?r&KJaEa`TMHVT$@!~P1Al<x5k`G8hpGuLArt=L*J*b7ERV9*qs>Ukf_Oj0wKkl~M`)l9u)h%H$J^YFLk^CS>ElWIS`smBB~eD&#}"
    b"<s>>?BBCo0zyIKfDo8g1XC7g*&Z$z%8<SF)qCIO<IuL`cyuPT$N0HX$DSJ?D?%qA2-8~D&ZS4Ktq~7kv!3U*Z29f!{9GrG;1k0{FeXfvuv#^=i"
    b"fLU}xe@Bx4HY32v;4WU_7p(a8i?_zGv!vfi6Sof6^PONDOAdF)Ji@W18qpsTnT{H06Bbs<vH=e%nM}eBc=Vu4xTu$BW3bEd!@+z5X2tV|_L}x)"
    b"k&0IIMV}=vHlLK4!Jd2W<_h}$P$cDpHgYL}?<`{_NZ_Tty~FSzDiG7aPh63|+8Hb$iG;`41^M=<(0t5AhjJ0_xg)a17@bqyG+N=AOa0DdkIM5^"
    b"*t+S(sN~!xLqYfR#@&`ZpI~hdQtJzo_CdRm&q--`WeWPvfn<fcQDW}3P_6Rby>=)oGz*rh%gmLZXWpcA+vY7PvuBoNk%`Rd$3kq}N)v^i&V}c>"
    b"eI|0gl88Z}lw(R%OAY;o(8pt7(rXAIKaOd|tRk^Vq~|tnW{=xPv~|Sw)`=r)z$e|yL@k$7@eU;Jd}kX@wbut_9%bchc^Hux1ldRJ8m?Yi%iBJ5"
    b"x%*Z=UWMSEyY9~a@WwS5DjR3SMVG~Q!l=M|Py*QZ;9iM<U7<dc^Y}}30M^Da{?1`4K@HI8N=>djk6M~Fi$SsDTk7~bw}RTHj^45SR?yIY{W5ZZ"
    b"43G5M<b-AQ#e~budXC`3ZOs^g>)x`9Uu>q~oIiH>dcNbBb$Z4eCB~9wHlLk<8=9cD-9U`;YmgF54=D;XhpI1gjbf)HBI{G=ozRw1xVGVzL=<z$"
    b"Ujdd|F>AGsa?3AV8->k~6!-X-0uh(VyV6%%doZr8C3Aj7M$8Tb#s6m?0f`+G_~qlWWZC|ryiD^0&+oY&COMv>%mlhk&0>(8;j>lD6^rhTG>sFE"
    b"B^OzmZ*Z}Q0D)=V#s8_ugelS2V~9=o!W9qo`=Zk(pY_AVxoQ5tZt)uD_}eCSi77*uF^(Rh%kTGi&IB5wv~nt~6a0N%YssH=t%7{+CXLtHA?{Dp"
    b"(9;jaz`)M>8W^8pdF3UKxPLG2yOF_LiXLwYISrU^naC<S8ry56z2u=rvDa+xY*-?NrgYy@tZlJK?!0ItMPL!RN}8;9UXrY+I()h=lQ(MmxW=$#"
    b"EeZAiMB1FZ4=FRXYmX^`-xciw#eW=;@s%UTq@&PM?s~3YIKUEhycMiR;o&l4KE+KQ)6p8vfzV!|N{GGQzp%dLEfcDP=hWtykX&Qf*h4uKnst^s"
    b"IvYI0`0X!=p}cY}JyAZvGOL*HbdSb=Si5U^LHS!JUmQ;RJsKw0v!T|NRmF!)MOB+Eh<e^*X|JuXpQ1Oo(-3a9(O%ud4TMo%#HOu(M4InB**m(&"
    b"Z@+L~ytCOye}u)en<wRE$a^O)n{;<_F=#oKT=z}po^FwpUL`TLP|fnuXJ*Ikk><j=_vg<!ci$xjD4WRHyzbm{!_J0kNF5>OPtn>0{p+U?7yt_6"
    b"!K$ZkBY={L9Dp{P_bk^M3pf}NBA%)i17)lEz#z1YPPOYPxPe1dB+^n86JU@YH^JLg2efq0Y=$^nHkmU4rdFc7O&C}b-tsc2(!5{llvk=^Kz7p+"
    b"vP8@Sqx@wA-$%LG>e9EIP4{W@j|IEryPS-M-wa?^q2rXvQyvnH`v8&5@`kRdarM^EuNu?pn~d@bUdz7e{_8V{1#uM%y=5ws1F(gYvF*i(ioi{~"
    b"Kcv%NowGgE6N~M;syTCg$FSKnAf!ufej0j1<7?d~u~45agDhk)puy<gyl{}u-#u@#EOUwZ4fWyb*be9a3=5OutobN?jLI%i!WkD0`pZCtI=>_%"
    b"5i$(!omN|m3D*%djkwOF%sIUp!<=`s`bR9mouagUgjjcZM+PF$Gl}B9WR4T+B59sA?487pw>^ht{V&Bck!;fdQr)9CS$qt|o)&gV9a8b!auv>B"
    b"8elE})##nVHGTvjyb2={r5EfEWa+MdLaS=vnPwC9nNc)A)OCB7@7Bu0|3AeqC9D}NQN17h$dlU8A7EnPTkuSIpBK#VvZf)q{csv}I@s4U^*sqo"
    b"WpGcG{p6V)-KOBbEqa$N;ni2wI)$xOU6XgzKGTGqd_+gWWmjsJ_dXdt-rOv>+)n7h71c+pkR`2?`7lz$F~Iw`ZRS}7$!3rNHh+iNW&#>>%$_S2"
    b"Hb*z-**3qO6cKNj<e2469^x_(;p~&PYv-@b>w`*R?`wd2rIQsG*^g(tZzDAZWffZT0}@43b~TiJv4!K7(SOM=v%~EzxarxsoR3RUaT9XP;*xQV"
    b"Km-4HPO4C2S6GmH*1GEu-=vd8(bHmaY#M(=N_>(?o1RHuHURCXb~xR!Y)Rak&*ai1E#0|k)f~GfsKpLxuh8oy&*M#AbF9Ihdc6g_x#Q0k78B`^"
    b"2o{jIue&XqiZuhf_2XE&%iYAA`ITtE8B9h+yFznzP4qnCz}wPLA_z#Jw(KeW+tkY%J%y++j^4K9N?jTkmiiK_@;h5Co{2)C+8ZZ%WJ4F#()=XK"
    b"X#x9k?=gnCF@GXGDKd*LeC%nqk_BwLy|tdqgh$o^+sJZSBDv()BMo88E%ibQE3rm{aAgc#=%F0!q!;arwx;UZ@pesjq8P$Vu5B5AuV1F{()|if"
    b"k4o$lKc{@dN3e?9#$&MDBPHv*xE#c|bgvY9mEl>XotqmH#v^a0xGfXB1_Vk1`;1^cv86g@eo#Z<rVQxV97nU9D;Q#GPW=j9X`wr$%i(Hum<!@P"
    b"i}vp;{IAlL4r1WqegwNm_$T3_T9FuRjZ3LB=e21r<)U7S&)Pl|Kkpx56`vGa4AYJV0~6~o>sKF{(s!?u&&CeWW$7)q%u9MQu9Q1%c9dVmn~J8H"
    b";2DXi$e-`4R`@$+hah1vuoayYpnw9<&k_Qygq-t_ym|-y<?Vz{r9K;bzqMOVn4ftfX=}Y6w-VX=nc6qNsl7rkD^5%`Iy;xOIT4ful9DYvn)cvV"
    b"c4}ij3lwdy<d8x*?|3zCwJ^ff5vDaqgwCewLW>A6o_W9?7>cUx5@q)Qs;!0fgI8iR-?Z~3N0#XxtP!Z#FSxAGR~xKlB1edcj!aaPAq$sT$wGVP"
    b"@$bNo$mzx~<G~PKvS3;bR8n-eta%E)pF_s5-tjKysi7)qo7fKiS7noFJ_vd)5srVc8@`@+DbTHg(w<zN>d!r`yE!JU+>$$yv{n7325+15-6V!C"
    b"A`bWQ08$MUvT+2t*?Fb@0^6)FZ$>X&CNYl1EwA0OjJ@|N^7zeEVNLXeOsh@ce^WY;2PW!t!5w*dvv4J|Zv5M8hNYQqjXsS9?_Bo3m>cq{^o8HU"
    b"6y!=&%{GF4w~qTM<Z)^!(~G0oWLde&FI?v^pC&?{@&NoLgGkcU1#5>ZC$sw9#l?9R@Ts;48FmPG_L<3HwM<+KQG!dHG(00zP|=<?#923)FZxVM"
    b"KdJIwnXU9NJ@Uz_w^cR#JKw5Zu7Go@vlkS$`AORvYo*Ed_<q-kPhs9+hB;b1w*24$Y4|ji&+!Z2B!|}F&l2%fGw-Yg-w>EblcQuD-&1vEue|Pw"
    b"Y9ip<1QKIv?CrN$sdh`#xV9@8V*yzSA8)15nxc^gjLL|e97dImcs=KL1NWiBw7|RtinM$%uh4QxcnGz0w|2jUhJIx?g*05K<ve8}a$Zg^w_&mK"
    b"+ob)jC0MVSD}RcUB|OzVbN-{OgQE>C%6~-hb7G59QCS0H_#HzwMB^TdJ=<!|5n~No`X=ZlguCPc$gtM34rqV&$}hfX_m*7){9a_^+Nz8gHjqru"
    b"t+H$~w4Zko#<&SrQJQ5dK%74cs4em|&w%oMN!c$^aChWlS$qZgnf`K55o%;;j+tJZd2&zPv{rxwh4#(}Iz~=l4I$klIm%u|b?$qlP5c$Aedocs"
    b"uBP^Y+TR(=lLte$1-dG1+0Lmb2;BOmgUQKnVB~Jd8ugZBy+q&Thq`9JCBHFRAmDtH__N@eF&!4YYw<8jQj5kzUHqg@-#H0i@`P49cRZkiA`dMa"
    b"x*#pwm<)BwXL)$^@xwn}mvp`kGcAe1+8UXkn(H0`J;8$FYRx=%8m`UY+*YWF#e*@-7zS8tz)F-N=nSdG>A7x<opZJnc35e0>{_lG+b01jx(`u7"
    b"-dh!js;Ew#n&6Dy_Dior(nrBae@)~H*EvkTKH#e7Q`c{H`ZvdWoL<Gc<nZS2H>eI;p0=_zQ>v@GXq`S(9U4p3`Zwt%l=k*(Nfy;^Kc$7x^$s<L"
    b"K|^~C2u{e=?A#m>2R5y*DU);USaR2>mf}IH#1OeGVBTf6ZAYYCw3AXqh}hrhF*7dN+Ik4do}OB&*Gco1{I=&%<>O0hp^g2%KZq<5GGtXew~rb?"
    b"Df!nv_fOlizYfIelD=>E1>NHxXZ;*hqV|Z;fn6(hbxtSWl9bU?jZFuNx@9rq`#L7ET@79C&N7gY?_cr%I#h^kcb~heFGySewL#lOofTe(sj9fJ"
    b"rHSImt$VZvr{cbIf7uti^)s8^ahKDkR}azb-R5jX=qSPm;1BIse#-a4uv?_Yz1nVLc6k+j#GEP$#Bo?9)Oboyi5$XlQXaBT{d;LuY##BB1Bofr"
    b"rL=qo(fu|fi)_Nk(qX=ZpXAvXjibwu9PzQjqOQJ=$ga;!jBi%oX_&xw9pZqV9o(i<Sp1CcgaiJH@6<HUrZ(Y8>H(rWI&lLk7>uyBXGh38CPMYj"
    b"nWF@c>&=W~z+G{h8T|>o%?Te8k7<OksOQtz`H>oRR<}#%IF4FGCq3R0C<NJ4emmy?8}XiYMM$9DzC@L?Fr0KQBsnk=jVw>&<0C3w9^e#$OWJTB"
    b"&@&JXu4lE;Y?vuf>Bpu8XJ~o3OBBK+5N}D{=Xd}uT{L~wA5ZwDSEnQE)X4UlL**K~#ZB(;E7|%Qko`8Xfx29C;H1C6woTD70+47g<NSirZ(ngW"
    b"x3Q!l$Q~0*z}IW?Ujl&%uF2pz6C9vEzm?zbD15*Vkg|#~{Y_O^aH89-pzIo&r6ssE>M2HT4Tx!sR>U<bCx6h<gvSnbOQ2!RfQis<9i7Q!>ec#f"
    b"1H+O;2<}*wpp4pz>E@RA<#wKNMX+3_yUMP!L@90;Yq*G$Z>Yt%uJr*~`w=9a5wn-Z(j_14#M&}A2L@miK`D(z@x7b|<INXBC>2As6m}3XEFu#C"
    b"S6c4p9AGV-s_i(Ph`8C(*!b7^)^c}3|B*j<C~Lp1T|Hr@P-KkobUFVGZje4;&7<tzoyL=i!nk^uQ&jei(mJqB94}8y5n$0)3qJd<1AMRq41}+H"
    b"`@)qq2n0;#?b2rMy9XHrT`-<)HU)1n=@1PhosQUmwOQ|x-uOy*_g%S*)eE&dRnhmchD=)-H}E@>M_eh|aS@`7Fz4(uB13*=Xt3P9+gR~5LoIl+"
    b"m)KJ$EH+YhJK&RWh+I$!d;B@slo!9t{v3cD72~P31_nE0rA9z@QXR<<sY%{+dFm_*h6XjBVwx_1JuB;zXK2ZQBq9EoB_MY%YsDBmv2Lwj?r|o7"
    b"9W;Wa90i61{cv6{F(+Zni*@@hJiXYHp1o1OCy&hvEk%KJrgT@ncqpi`?_AxMt7|=`bIGoBOPIbEpg9@e-kqVV>oX0o47_vh9EIk%x&JRCvn1Rm"
    b"baCJRyjB3Ap$eKrMglYdp}6(8g|H$e1rl5{+3Us^k{_DPv~5?ROkA8q+2J$aKeh=<sD~KuvhgW)0EEuT-&c;HVuOeUs%wIO%#cREnn(QQ!oElO"
    b">+g2fx$FI_OQW+_CS(3>uL|trq&AlIR+s`O)RONlo^p+G4)t`kQ#V>rw?I~JAADCdOdgG+Knj+D_?1eDqxF3ir(;;9VCQY3$iA@$5IY+`1ecoC"
    b"E`D#S2*ZQ#ANq=wt9+%E9A<{r`OJs<LW}mjR@D)XiiFeju9iaEgcZ?blvfQ^?|f?y_>`q+{77!;`>_S)>Np$G(QRHnIV2~hsW+eYQKO1SO3ajh"
    b"(irz{_O?dCIa(o^5>7V7QAqk->KQmpXyc~!c>w+$<utf=z>}HRkF>}~hSHW}fei0#b*l4s#_^cP?;fGZpnM%K8h2!6=~@D7;3T7_Bg{z>fT!Ij"
    b"0Zuc(Ut>-&Op(lwKd%ZF(|bnZt=BnQiIZ!aQUAKB&eTaHlM+ged07aGTai3gFz<Io8rm#{cQFO-11!<(72WANzJ_Yih{-kWCy^sTO_L-e3luff"
    b"w0I?loFQ_9%z7*lHrPMHjrdGG8*kLb@crd<w|`j2m`pJW<!t5j<QJnT#HX`4PgHf;D14u$-EG0jSIQPL1ML<E1pOK@3^Co2tr9J*Q+=J5V(Dur"
    b"l94m%j(YV^^@y^4h>bE%Nyu7s`1g-L?-ZnwA0oO6n6)xp_bePn?BDx{VlfY@?U1eXVR;%}I!5qmdM>z<bm;pcFe$ukRB-JO07Z#X-<AwAXI}1Q"
    b"^)}kTU2Yo@<GKzvjYJ1?*ZBJFLZ>pj%e^mNVk>G+a{8n~s|sj(>>?wC)E&_tihQf=yRzC8Rlwq+PIA96?5I&Xs~|P@na08SpOaz=7s=!hH+vZu"
    b"V&4)+BN9yZl{HxX-Ms3S=c&crO8q<X%L8)S6k5CkEL$IR#3YQaLN$WgkD^vcSfz7lCbo8iS8U(=4}_ZYH-#uOWh>x#TBTsGl?Im+z{f-s0s9$k"
    b"bcRwz)}>zkJ3z(bz<pZH3st#`p*r%CHMxj3U*<JfzelParg7enbcmKQKI$9Et3T38g2xrb4^~EUB7N<Pc1&w22AEm=t%dL#cm&?~ZJvN)OJf>X"
    b"%vi+kdF-v!e!yVlGUjGLo)+0UG1sCP2)mI9#b$G;Qg@%oquz~=PV4?8c)}rWJ=DQ{DBy(7s{^(L3lX&cb68Zanc4oH<D;<M4$U5*uI)Abet9~k"
    b"Qa@6VM&N5l;>d$fimhXis-Ofx2LeD3pylqw9mAj)+xs3ZpZ*W}gW&G{L+6-yV{yGLKrl4ke!lPF+^wd)Y;3%VkXsoR^UjH5Y{F+Kp9FF`{-B@B"
    b"FT75elOS^z^Z*KM17E4J|GXcj>VN6XEC@|bX_+tUgy<gd#_%c>a5MrI@X?Ai1M3t)<Q+G6D6PNQ+Fi+_kFtj)xOmjfSG9w&cn?c+KrNgJ1@f;^"
    b"GgM)@3KR$lYp?dVeH^yV)CTcDllVV0C}oV`J{LjJ1y~_8sWT=<XWLQBErQcqSHDk<Kk9bz@qhpJkw*CV<rs0yDB1TyDZVE#l;BoB_YPuG<G1!0"
    b"qVRy59T79O6mU2zS{9{7wiJT5>&hp#72sUqe-)YSU@^QOIOp2aGVP7MQ;su1KLjc|3khgT))aT#HeNz{TF{ao4&&8(4MbXAwo$=d3i2^WY$;>@"
    b"FkyNIGQ!%PnC<2%;H^y1f`*AbZYQdj`knE80@Niz2vgT=^g;a2zs&bDpYt+{!RobM9b)FU)2cMuE<5=OD%jTo$gddtfsBE7ujvt;do>;J_)0EO"
    b"_{g5r->FK)n<C-JXZPK9t|TN^2~<n&Jt&pE#<!BvmPGoHqvvZO-)f|IqsEne3yfiR(n6<pdbrUy640Eju5s%pF@a~la5kO}VQNVhQtn0Urx)Wr"
    b"CHX3d?EBHz{{iQ=QLX"
)

RIM = (
    b"c-lPO3z8(e%`4!o)CMLZCFOJf8#6wrkAKI#_RMrw<wK%K5CH#u=X1W_eZ9xH*Y*2%-_Nm*@0!<fU%z{N&pGn%$Nc>p*Ep_we%F!zn|?OG`QB^J"
    b"<2t_Izw0}%`5wo&zGEK0abL&#toMGt?-*Y`U|sKf<s;tnz2}`j`^`1a?|bHNtY?hlo%4CF>s@dD*+0Gac#d4;lh0r0^B(tD_xI$VM=tT5@A&Rq"
    b")BWA&Z(Qd%-|IZ`A;)|C{>|sT&vSh%*MHu>{Oxle$9>LcJ)i5j&Y91A=js)lckcPgXHAzkRzCWA#`(?Xyz}w@#yFpA&Ut?>^Y9D#^6$wVzAJxP"
    b"`M&jCx%+z^zuftmD?F|_o;<AYTlwbP+8Fcgz2{5wpP38JgU_{}@4Ec?JH3WCkNAF8?q=ni&-eWD^z-v??(@zsT{GXC=YO2v@4YW?FISnjc>K<F"
    b"tapBI9>SB$%1!2)@($j2o%5H+e~et{@#NCh@4d!(p2xBBZDZt{k8!NrRemaeapd3Ek&n3UD^Kcre_0vh$t%c`nP1*YzW2U!VR_S69-NQAp7VG{"
    b"9@+U@r#GAxled14-q-VGx#VT%gU-C8k>|9=d*1WN>-6U<kMLZ109lB?e~(9f+%vzC)zfE@o4L*}Py1TEzwdgEa~|*eetBzmR?O{L^>uq|GmrAf"
    b"+L*`4i#UDWeC9ddyy5)9m$mVYnU#?X%tC#x<9z1G$NE%XxU%lD4`%M~^E&4IJf-|#o=`W!T)D4%*dkdN>pb()zkI}*+jI#lSC~bU?ekoDfmsWA"
    b"Bw1Yf_N=1!H}ZeEt6b2`hRNbw`KMe~URxgT`sJZzReRfOjyKo&<=@9V*E_7_tjT=lJiV;k)4#l$Jn#I@vGQZ@<tB0sd5F1%JeK^#z4G}s;OtZU"
    b"@{;fTL|#x{^1nIyMEzs#(4xwI^MbN0X1?j__L^N4`MY(#w!_L=`tk<y*3b3J>&@-u(c}Zh^ULL1^L<(0Z|3&a%3FR`E-kP2H}ekcf$ZiipXcZH"
    b"&nIi)$|v?IXF*@r$R?Xv@2)7zGMj1oks%1=<&Iq6o2{|@zw!HW(Yg9B+t`;T?&MRmi@eJr1g)&ryt6lfAwP5dva-LCi%8H)(DC{`)%;MFNOpOi"
    b"Tpo2d`N*B-HO-ahku{$UnN^j4&PQeC-`R^<((WP)F1Nfa*nHuafRwlYX4B;t&b<0WqbvV;&fMNDvgP+}>paY(Ytq)d@{sc(*`3x?7ILm2uO>H}"
    b"C!f8XIKA%EdJ+!urv%OH__ZFPGe7X;ewKipC6K$!UCi8e-bl9i_X-fh^M4ZQ1^vgK?y|~5J!aNN9%uH!X-DNcuiVy|wUi(9H~AvZ;p^fVR(-xG"
    b";V!pqQ5<5$JwyPjWptseXC+LDg;{&qFS)(r&H6|P`7Flo5#v@DV|G#^>B>norVuvo?Dp)hY(y8BO_aw!-YnkP7?Oh{-)bf1U~_oo7i{s7Cpm4n"
    b"{6+3z<cr>HvD2625X<(=-{c{RJhx3DF5bDl@0X36m6;PD8~^nP$I8>se<d8AJ|W9B%QMd@i^87FW5}XAo-8%%IRP`PBFp{F@wI+4(QV}AWDU5x"
    b"EZ!Vw*$5tVB1evpUsgx%(R<I+OQgy#CQ?7Sz+A%Z7ZS&FDrO6Q*X<jZ?YkV3jb*pv+PleOJ9F&`8;OzmIEUEuq-<?>kSCtKkw4Eov&4vmpVtwZ"
    b"B|4U1nG@|=`Iny~d0qDC^*ZMMP3LmHFXxX{vh#pE)||Z#+iYxy=9lkqv@hS9MVdXCqjx44B>xcqzUe;StonR$UV2vZ>kDqrFrRwQ{7e@1bshO1"
    b"xx4&*E<7<O$BA<xcm0Y_S)+ZJje&VvS-bbs^drkCZzAz8TTqm?6|>ft&GYlfle*jq;Um#a{1L^DnXD!6HQ#q9Abeu9Q0b&dM96Pj`RjCa=DxFh"
    b"X71K5&DuEL`^dwe{rm)-yq3hwta`~rwpSKPj)mOR(FJ%~flm(itktVWQQ~5*IZx*8>-65`Bl+Y!j+~8I-`Q3PPG_D(j_NB9Hjg#`m1pXh%d^SZ"
    b"n)j89{^gA%d_VqX*rv9T93Wez?_lMZlcwZ?atJzU6Ficz<u(%*-es$P9!A!%)6~vQ=8@mXYI=NZ{#~Y*y_>k4^?fvFx|~vpCYRWfIG3N#TbQy%"
    b"S){Bl&pP`$(LRqcD=!-}C$^{aOP-J~{t`eACunk?EcYZAPXg4M%>qvcLN5ATJ-Bi#FApp~&~-5q#_|=Xe9ZdITFj3B^5%2#x#{fE&rxiF|MJSS"
    b"h!O#oOUS_~t;m08k>>s6ey%)3nN!Z;JhrSFYb+~KSQQBqp|b-8i5!hh8vQv3MlLB~T-uv7Z2E*Ndt%x3c@{ZhUKb`VJqd*g@L6nk_eFxlo41m+"
    b"VAUmt<l!fb+47^8lb^Z0`#jz|Ycp#s8!ypHawKcYADvveRdM!o;OE!xU;Z&!!OAZu7MwrtZ60}@IlTn1KD5>R=*b?E(&pdRD_PF7&&7I=@}4Ct"
    b"c5o$c&(~fOsK>#TgEtR5hlFoQ$UJiKOBS0bpIDiEH!Cs6U6xHQN4UybdW9Bgt{0pA>>ifrm!&g&+imS-*<R0lJSRWwn7;FdF8`IF^VkBHI_AyN"
    b"PxQ_IpA{haNi09zhRe<|nJhv6A_vU#$qhEY^ZKtZ-<jwA+AJ!8EaOL|WF2LtWl1E=UCs|HFAwT*tjj1a^+Y1lop?5-bXhvNoJ5@D`H9l!_@%(g"
    b"(bR&#S{Z%d$@-myjo^0<^8a@56c7^g<$PBbpdI1)=3XTyPmlS;i|qY8>m&Em4C}KE5?<u+d18qZpT(2&=}K;tAIS60<IL-@()06);1c$AwaQQo"
    b"J^O5b5?^w%S&1{jW{w>oqzpMAMd6%R`P)R2(}T~Fdw&ULPS4vCRs)Sjt~{?tp!8?CQ9j;oObF;hx)fb`rwL@DUb2KcWo3RWuTr*@Ysi=973J67"
    b"?w@?haP|xt=#da}=EN2h^AGMjFVKM_`N?UokX-7j?BN`=-d$dGKkl@d9ziLOAYV6g!X}{aqf;zShL@+3Wt8nCkmrQE+`7ajaV!fk1@M<8FH~h2"
    b"C7noU$kWYR^r4cfEE5OPki|SsLiLGN<^|=c<th|7B1K+_O3xXTP?dAzaI%OlSq0fIc|=)(ORaJ@wQM%s9g{yRMzd0qe4Ty&33yM!)!|fK=P$`q"
    b"o_ey#Y^1D)98HO!NlkLt<=tG$sT_|2X`X97PpzB}Pn63}Iu%-37>6=t`T1N#B53X~x9&JgOv%g7v5>Hrz}V9E6AKf-lRafsPj6^|0up%hG%ePA"
    b"#^Hg>z7i83xm6;X%Tt?Y&q`t&`ICV-B(j6mhj$;Bqi8BD@0{ckXGNdKnbJCIWjV|wNO{}2{p_GefVkD`Id*b{$Qu$c^3=0&9)U4;vWu9*O0W>J"
    b"oTqzDXv!}nH%jI9`ljYK-<i#x1SPva=U?7PE+9F;*lTE54*80u5Xo&itWNm?EWnDfmA#U;F(!w5UiZqiWD~fdSJLT$CAVHcmi%Ux=cfiQNRow-"
    b"Cz+pDZ=`J7dpxhv7Rwzas!o4#$t3gmq+Us060RMB5T4(w{Pz(;i8Lf9h?{ui_EHDW{A!){%We?Pq+HUbT=DQMzJfshm^1d4BAxcuDUDLe<Oya)"
    b"CX<zNURF*ban71i%qHRUu(Yz?&kX?NUF0`fO1J9IvPsT#J1+g4;NZEx&C3!<L|A!35d}4J(}q+JE=d~dv031kfO2_Ux!33HijV|lGmpNJtGGgr"
    b"p=|8@+Pja%Aq3g~Pd9${@q$A*gQNi2lF3e!2qnA;#ED*6E|+lr!X&J;uVL_27yhohF*e6!vfp1WFJUQF?N?+Xf!HaTsDFs>Ew7S#G!CXx`ZZrw"
    b"n`H|ou6<1u6WNAf^u5KkK1ainQanAmKu3vumpIc<ku~>Or*~>}XORm?sP@;{7mZyxG*U(?Jn~i&)$?9+Ir)Ozk@uRi<WoeYGKB8@94ex6c2BN6"
    b"+fk01!{88N6AG+uDAw3dbqE*9X0xl$X1|ALkj0hbV>SKGrf>*kE!yi@zn`eDVsgMI{N?0<w~Zz@`Dyz+9|_s?BJWXr#NI0Klm+x=D=4h9=bcAS"
    b"AwU=IC|24CkEcsnN`R~*i_{j*iPU!iDoXf~=Hxu>nFz4T4jN*OhdaC0bF<kRi3rJSb7Da*^PVLZ2b@JLKAys?31_E3Ayj95T{7#DfR<O49p5w~"
    b"ht=UhrdCj`=Wxp<=V?e2#BlezAbh#+mNCi86p2q!+(#4vAX(oz!xL&Qi%hgo9i`3$kUfxv%b7CYenXaKLXlVlAeE`h;If)VBjV+O0S;wmdDBNz"
    b"1PSE@*RVUYm{Tg|u|u76&!@C5%lQS6J$vB+GhbCJtRgvus@(TDP1HPjtF~sIVIE)3k_5LKMCEd?9uu##d*@_{ilB@qnb09z<ae@r^X-Q+TX~zk"
    b"mZK=YC*hh_W{zl~;c#He!yS)sncNpJ`N)Sh)z7Us7fuT;>nizFZ#%1{=~vb<RB=3A&xKW$>xpD%ldabV%71dQ9({#!i6Tf~L%^F1TgH?<2Y7vK"
    b"<0F;nSs)={Y$_gp3moG!&aT;8j$q@b*2zNo!0K6Sqa~=VnAe@ib~Y_~0d9_o*8)4$g$r<>?U=8+9NSs8s>JUuiuiik*~t0o+*1zY&)Nm1=NZEr"
    b"k5AX&Rs8nie_!{wHJ^XU+nfqS6_~K2IK03pis1sKx5LF!y;FkQyHd?h2m()Tm<@1$6wJs66e&-(lns}sn8VMH2w*1=O2snlPPI}_s}$sOt!|7Y"
    b"g`;TpHO{shK*mr}*+!1nWO<3!qrvBs1LQb*CD0;l?mxc(>KICqJfS?=Tz;NSc1ad{;vW1wm*CKvFyzlMb^m%oLZtKPMQg>};}C1qlO;`ANRpz_"
    b"{PI!5^)MAzaw-DFq%qL9lv+2e$4i(1<)>+KZp&A^YWwe}Qu0jC`N8wDz%*U}?fKZOoc#2m{>>x3i$mI7j}SfK&!^}1JsUNaiWJ3#0H0b7^G;k%"
    b";LV-q<Z)a)LVp70-Aet)x_BiXc^N9a9H)6|qfq}+Oyw<0Pak>la2~gs$}d|t1q5UqkdV{I<l?mq9)CzyGZhGlFlXwY91Z!|7hqD9NoK4?lLea3"
    b"y=74eXHDjl3nc^7=uqoO;_QZ;ekqKyyb~{>hrhhZJZhn~Rp69L-V*%Zr#uzp?9(TK;RC}!FyPjS%z432Ppa3E3T8|t+#K+P(g-HG(*e%P=Do!G"
    b"UYJC|oAj=dw|q`WsLc=Pmc`+uNSv6>{|ii{uol}~4m?wJ*kbDju=(#S(JY9RnyY6@w`&fvytp1RKP8>b^ZeC1r_G-mI9huq_Pqrmo%IqsTQ3LX"
    b"(ts<5vwF#=Hev$C%$45o^t_yW#SapFN?=ZPgha_%2anCSTf4<#63QRp3;=jotU0>#@?pf6lKyV;clM4`K8eR?AD#3k1;_$QWbtJ|{;~z6DKD%E"
    b"2y;s2ld(F@v*&WV&Xio_0Ha;X?nf)<hJoe`$gZ+nrQlh7Vt@>A^a`dVF0mY5n)Q}!Fr~_q1*lX==uBD;zEMEmJ!t)G6DZBWochnk`b4IjirMvV"
    b"Q&6czmzeB08*FTRE7zFP<AWi6=U+Dpt~|WRyBnq5fxLE)c0zb^#L1|CitQ!K%QkuJ)(7;SEu1^@(jL`<@-;X7JHKv@3sU14O|6=3A!mL!TKUQ5"
    b"<SJS@d4C7&O{dByD7^pmEcSD@T0+#>h?C0~D(<|}yi+Y9DQ^Bj7|Gi!ma0ktqrS<=9rcQsWzBo{v-qR1kkBsCeZb@SttAdCc)ndM7bD0+g?2g1"
    b"Q{<1vf)f^~A&@1N1=N}t)bH0)g^IGEXHDI=?VMAH$w_d*6>oh%k3Pl6tJj%WF@)zV@GN5JWOjkVJhi2cTuX;G)w6RI=pbUn(*tX<(^pgZoXgI_"
    b"RV4IuZ~>fc9uX@+CAk~WS6u<FPIS9k9E=}SQue7+)G{^a&w0qqKpH8iv(~bApdy}`QY@PW$dfP3x9N(B3L5tL0JYpJu}BEaz7c`*^T~&^+Y+bR"
    b"g~@|G+;GA{{>}Dtx5eJ_-juwyS>72C$0Eqfm3b$^<|rL)Q4OyYX7uX3oe&%_l5=0cTzZuSA(n1WE;EPI6nnDl|FYL%xl0QiDbLynl6FF~SxLzd"
    b"jr#<Z-ua*hR^*MOczk8(UTstILtpee+O_qlvLAMz;%Z^6w{j<;??%hLec4d*gp~b#l6HMkr|iJK=x3M9_r8DGe8Saq0neO!e@K6i2cY$v`8DB1"
    b"tICF)t(tYql)6Ik17a93t6a$~Olrg{QgiYrH^^BA12_PY5SSN)CSgQbm}(g*m%}@u*Ttz^5>OpiKPN(tA_)JwTk#3H5W769CAEM{FKDXM?^UDb"
    b"8@{zSP2#J?@QAiLVtP64+h|E$+WKt|rFH@7NZo|1q@6mZLTcXcZ#jZrz>yozH9<Uct@^odpQgk-aZ^{yo>o3RSrbn64HjUC<SnNJ{w0hr3FP$_"
    b"5*`AzKI5S<ymkvaG5N93yKWEQQNpjSJ{uX_zb)suNzBv4eG9?$$>J{Lp{T7}e5j7H?=S^^($8f2DzoLiCXLX%J^>e3ftm6UR{QT3yf*UP*y?yZ"
    b"oR&L|-2mOJw5$32{>5DO+ZF%mz2XUE+gh@xGxT=g6`N@7m<l{G=Lgp6;qZOJRcq|q!%4=7iy>9i-0l&c&&jL(fSZkV;@&4G`+D+b>pMcTdQ#-d"
    b"U;rK%D>j|V2v-L#lUqx@nOKk`>egU^3M~1)l?yZlci(DN2eI@9SdonAhc7cA&F5^F`B<$4FLhutX_eRmdCjJBPqQD5?U2ow11QG=yhy#PLvft#"
    b"BMQ>FDaX~o5gJ2-RO0%|#&W(T*-J^6`1QjC(ArY#_UvEo0(;>)THQJjv;1VtUX%vIgB#M?GV5r^#4Ni+$SH?#PR^Elson%{t%=p1TrroGV>dO-"
    b"3wL?lW}bew;iqk(gP_C)yy@NNQ?k;Jqd9+4PAw!6?kXohb1R9dYy~X|i$G`R)>`{Op9{fC!BxV_(mB>DO=8p1;w^v#dy>cKg$~53OBv7}fo^X8"
    b"*~i^K&>d_wZ!15mt9GFi<<Gi<KW7#o1=A;IOM=<Jm3e?n0=HL|h<s1|1V?$k?t;46%HP$-*WGCAY;0mI1B2weqH>FcS35|i-d(ehMy{UTy4SNr"
    b"A!lakLRq$shnyqX6UkHIjrlV?3q4ENb=HdlIiewDw;JklGUUgTcl*~zEu<XNNJtiwPfEIWqPq=H?{zmyehoEK{+i&U$B5&WObj6S%V)t?bl~OT"
    b"$qsIn4>S%hBXRx!5zpC}tk}tWy?6O7u<Fj8QqRQE8zmzLmhF<@TsXmXICOzd&hu-7Qm?3cBGdV^hn-_h|E8_Jp7VJO%au8Fp(dzpce7QQLQ>r<"
    b"KH%TKJZpXOTvv|ErGj+9Lk%UFoy`qWq@A<e3~+dk(052W9?hrH7=G&EEcbk;R%ptm1m{an%(f}LCwY2~jht3+t<ef5*SipJKnc#PKNio4m64tQ"
    b"2zytf+Q6I1nE*mW1Ob2LjZf)D-n$<9&t*+rj#kkS*r%V|q!AhGv<uV+w&T-IJl08mRg?Wx?jY(&w+0*mye0X(bSZPKy5ofjwdI}K^2MKrr(H95"
    b"U~$gtp=IIc8*GoP;Tzd+jLjNar7~*cPra6sXgsvpYT`!JQG?x0i-A|kLUPC{ezMi_V6XBx5(H!}`(0k}IPHbE_`-U2*H`j-H;cSB>9crJmPX-;"
    b"9122$r2SODtfD(TZF5Do4m|b`mv6v$kDUdi;JNW%vg6(!8jel0HJzF)YM=oQ*aPCs)&*OhcrX7RXXX92E(QqR?eAyJUa&7bxok;!+8@0N{SWi$"
    b"*E0T6qYm5vxWoNQ^p_5l{#)Mf0daD`sGKiFa1MRknxPBy=AY35{BJ8>Ue`u;F5ul1fTeSAtE;@Ke1eYo)M(H9k$<(NCdVsD$ZOlXz-icKeU_^W"
    b"L|n_O)ppK99txqNrg?MM28WV6<chQDej1=Sm(SM+P@rJ6?<&y#R4Dn=Qd5?U)WpXTbm+i8U6c8q(qXa~o;5dybm$iWZ8!L%;f;?}!c4<Pc{+j|"
    b"R7vl<yc}^&KOd<pYtyc_K$58?@|`Wcf2dckDyPZW?k_A+GuyeIsFZX?1JcRz+BxFig2=z4t&=>y<*3fN`r_t!qf0AHeU_IgrvVvVkUrpADN)jb"
    b"@<Ug{Vga1;Gd1@-hvj`w<bymzKXW^(W%rNjvdDrq0>mHAio%j`lix*KN&JJZ%!Xw(au1%nG_InJc#$t|nOBHndBg7jq&*~*ix3?3i9TH(ZWevH"
    b"SeQ*&j#7-F^dB3@otD}qce!y3hLr5@dCKh->@enEn?cFqd_KPAhv+<f&nt6LOe%Z3I9>oW>}C{3%Nxr(>|>G`-e(Wv!#@IRMHJju9gu-7gJXIm"
    b"pK5Zm+F{N!Yr3ywDTi&q6|8+o&{OmTc_x>1JH!hvLKRcV$;e7Zv(Z06RoUhE&J(d`Q42R!IJY(szH>edVJ#(7Pu``Kfa`QAZ)I%*OZt7w#ul!Y"
    b"F0AqZ)!^5|16{Q(nQUvE<hQ&hRmS5q+Xz;vAXB2O^?@;ZwGt~=JJ<U=3;pfZRoRlKenkF&;M1P;ca{_LeMP)=hEJ4x@hl0>2_n!KFL4;)wS(?B"
    b"3Kqjh3(^*!Edx~OQq&}bERjS?)(SSkXuM^(Ija}o20ok9yX8}U^TtBI069O+G2D(eyyWqA9Dosb>G(N2bpIZ>pS_yW*PBQ7b<;)Hrp%@*8wU-8"
    b"Jr6kX(+N7zPliYDpvn*DH4GVUnZ3J5nIrMU(v?IYE!ZtZNgjzGUYr9CaXuU36le>5qxK;1D(NJ-Id_(v><{Eh;+aLFe9BQNOaj35mhonlDLQYt"
    b"F%*dtfahK=&Em$`rDdLT;HQ0(_1|hc2dSD>UqtkL8)C6+HQA3@8l?2~ISaxo-LOE!f#G=lK_ZbOR<Vs71uvjii{^fd)vdGSB}Db7#i|ogdH4Ng"
    b"#81;6D`Yg|l!ufld}XmZ&~W*n2x7=jp0DlPYss;q4fJ|gqBwl`R8udVz!Z4O-g7f%=Jm&@b%r0={0dKXQ-ZX+QF52)b^%K75;@Lx>QXo7{=OSq"
    b"Po%(#xtw8*Fp#!`_5w7N2(3{xkUJiTTk$8reaTh29ggm=jAKWS?k_4+KESHRoRoE*U(b2GT8lN`SzHL`2IuVpI_fTGFDAvvs!6^L&v<O$taN0@"
    b"R^4Z5WxyDm!Bit}#TVEv$nyCgnm-6(XGzUDwB^vt(k(OIR>Bg*g#UNzxz5d*PFR$W!HlptY>_ObC1Q}v92m`5ZMOYcmSDDK3!eweu1ufu2tI7p"
    b"%?D4&fK@F?Msv8E{^C;{Kp~J0Z7@th&BWGA8X-x#Y?h-GC`UVz<bVf^wkWWZ&cg8+JeQNWxyV;xg>u1xoV8MZ?K4~Z>cHqB{z_hM0)?jf?1+6A"
    b"v&cf$GKN~>Vkvp_R1(j7uUAnnEBGxc`Kag%z~u3u+(F<iX<4(7_4KuTsQoBC+H%G04i^s`n3&f;3W}qIA9X-`eu}Bx4mgwp`S+|NNz%JD4+|MO"
    b"*~mFtrY>g_s?w=d^}}bB_p3Ir)i57{g78g{>WBG^CShOxn(&vv`V@iuC!Qd2U=r>|ii7dfKYU660%6H37tPJJyGMr{bU4^YQSVD%teHS6^`QpP"
    b"0mu~{Wqat_jJ5*-vA?swk2jIWR)jJqbN(ui`ts7eR(aa=J6VL^ySeeYly4iTl}71iW)Df#bJD&}2YA1@524A8V=E>C;DF>pSNXV)*14!X9Jv#s"
    b"n2H)dzDFBu&XMb-`V1-mgTmGWgr=h@P+r8RG|1TkD^$t9M*}>{765swF~{?i6{P<Ds&hdRcEZ4jkSZV^i4h4PvY|W!C3{)%*vFU3sEiCe00l6x"
    b"8Gh}mq$w)Fzf8Jk|2wzVtH8*oXt~RCJfHShaq!Djf14>fcApl$J}e8s#zFeM<l)_QszP;f!Wuq^^zL`rkgufLxsQYU5EUF~yNw*eE?!PDt>>q<"
    b")w|9I?34<h0IyGUlHw;FNgxND-~r+GlF(pI$`IO62QlG%q;`a3PsrNy+-<2tcV{Iu-EYbpU}}Pze(*m{);v<pE-jBr8i2@$PTuUZa?t9Q(*dDd"
    b"qZXmo7VcLLgArSfU!~nqho}u6$@h)Hf0UY|+kt$q!{7zjp%~2yo2pZ?&lgzrr(>Ka@aR*}?FljXSzr}9lN&-uUx7TQ`-1XbD!XJ!^cX|&mP>T8"
    b"PsyD~Y-O$<D5tqWo$jnkSw?=p8P2*(-}0%>R(y%xqhOmXY*ZVu^k?SoQXdoN0XEYnR_=LRrHrPwJupr35xXC8kG8PnHQ%o~vqVaLz1))Ay)fGS"
    b"cQhPlTY>)k?5DlF$=Q+uvk_;ywCKe8OM^uNFKO%{cgc^Czbt!OpR6P&9iA+cr}UUn=Ef*r26+oVL-KfNnn+74Wh(jg0+t+PU@*zjpPuRwK(B=}"
    b"P>OD0--@rOB~iY-RBWGCTdE==9H{T_h01-nx8!p_joESpKH>4C;hS2tuXb8H!+=Op^K56sUT{uBi~yrq`3NV_iOPC}!o(K5QtZN)LMVF%4-LF*"
    b"!RGoe$AUEOF3+P)s_QQ6gnaa+iX9-`c0*u}GGpPvS#m%;G#^z8TG_;-9u(2i+x8a;Y<`)}X2FiLE2p-cP4!`}uO9L?l?L9?L;XUP5jSU#qZ}Uk"
    b"ETox@HDy22U_f-TE<W`(!Hd*sxcpI^?JFUtGDL+10%A$KXuGH4IcpEEJ^S^i*&qQNpbX(i%ky%2<b;>55lJpj_uZlP5i%Si_ZFjSLO)PCTSF|9"
    b"+*jUH;`fK_^Y7FkzfpG}L}#fzxDwiEFXVcb3sOSvceH$dHZb>Kw`%=g8?<UWMfZ`GGz%P0B8gySaCg;N4>{7r)w`?V+clonX;#`Hy`#jF=;u6C"
    b")gN?(Z(BnDum*J>sAYdQ6)38E>t8|*|N7W^|JGers&;TQnYYp}rT=Uwyr`od>a9iSgIjddXO3#!BoC6iycKCt>&F|xv~fzW$g2BF8Yvwd^p=hH"
    b"bM`|QWpUkGWo_qm%+-FXdm(ZiRlMOt;}!O(N=Uljw$UH-gtHJnrOSgRP$A`X!7>#9AebM;SnHv%9`sttA__b0Rap<r7R2ox%$)$`cIAOiQVIM4"
    b"8O^QBu9V&g#%+aZ1vdw{N<Tmd$-S$1+cU~H0DfeIqQ1;vh?GAdEvER>CK_;7<NvU!P;l<@qqT&7NtkvQVw5QjDZ?kSfGaSxatU@z^D1jVx;C|5"
    b"pSSW$hjwzZ_7&9AWsv8n2hJX<Hcz|!$o$4Wkq#=uu7XpE4$`QK>Owoj<i0dS21$?YkQ3ym+3rQlvrfq%qJ@b2+sL;B*tvIm@Z=i;NfHl425kn)"
    b"(B=yM<=mM4&kiS2)ggg3XpTbPY~?}|8dtVpMfpO9(h^@V`*#wBAU7;};&SY17Y>Eqj~EP(6WUw~{aNsUqUZeU3n(+rN{LIRNqE%D@hHi+vNN*?"
    b"oF9%?!1R}8`cOUGO$xK?X<G!muj(TU!=rL#FS<c_7SB`O!zXMe5bZ{r43da)l#G1+u#oLhocaU?004%u)(9x$>EfJaUi`Hqb*+?dUkNSRYOfa3"
    b"d2OOfj;JhAo#TaraERZUO!msJYWq=K0+yaFx!zLLQKB5+5&{SMeOJ`=uizZsMp8C`<pdFyAn?avF4=xby`QnU*g2!Fh6UwbNzPT{DLB7kXNVn7"
    b"yE1;`hf9+LE@#fDSm1|1Me|Px(NAo5<keo+hmv;4e->=AT_sUk8x-Y8lb}eKsCz?`v$B<_H#7s#gqqj}Y>v=ua|gi&!$6eP=ZvcLf6c>H2!eL$"
    b"tB?LWjxT`@-2%}Qil8I!H=#!4Yq&M-T<d9nl~w<+uE`-`t-XD9FWBw3%g!8-XjAQuA=#2oB`BR0!wz_AF-!X?uX@xIAxE-HlKo$;f6qcj>yHRb"
    b"Fav1T6_T5kM)+(p*QGlqX@z|KHXFW4cTEqP1LT-q?Sr(ZbL>X59q|zyovaylRj#dp%U8-9?ad9Kd$nd(@wRJ=!5$6^|JrIR`C}8xfeHZZYm>Ly"
    b"*!;wvyQp;c9=t<)SRGjSbiIEbBL3G`un#QpBF!t7NajW@Mw-ZK0c;8bh*w*U^7L2ye5)Ob2rr8kfkaQg5?3^D-QV}Cpi0T+1;g8OVqLfir{-De"
    b"s~>2CG$)(CMiGRbwQ>0Kk)YUVOQ7da;mWW4`3Wqw57CcC$;#Tow@gtYNrFZ`h&I2gFs(ZYCO}xjRylZ=xLa-?z~B$!&aQi4Ggn2?#dl#hIy6nn"
    b"OE|zQ5WG^<0F(7$puMGr5Jj=wNIWkukC4f||Er7__vR`QPInt~Wzq@|`;kUE=Vqz!e$V!!i7QFHJj@sH>VtRVTiTXl1h3^%ww<N05YyaVS=MTa"
    b"YD65XvbCP#z;Rt3d|Wx^SGZT*aaW4xr40;z)Y5;;t8OcMt}>%^lRniwU{~McL+>k{MJXnQ1#P1dA6RzTs!ayBy90vRE2=7J;1pLKPn;ro3d)LO"
    b"GwJ%wfG00jt&?0F(?tONmCW#ippo2b-Bcmx`CXW{KuZ|EhQ_g*zVc%y^HWe85fCOjg+FRs-H{`2PaolD{W7mv;9!;drPfLi`YL-qXX^w>U0!n!"
    b"oD}Y7_5As#gtcmD7qTImcw_M8TseHJED?@?={+$MAz3X2^Cfidzbbjr5H4q``)bS`PetHThJ!hSg6gOU0?(pp*MqXtR^tWAkUgE%m;S3lu9rsY"
    b"3TI^Rpz--{(>jm0tq&ji_1f@e?%G*=C2e9e{DyQywSuaA6ne5SK1Y|}U~@e6SfQhWIt`9D@2_?#FF&5IrLT}9fQqqY(IIbqHQI1=wAlvW^(qRy"
    b"*@I6>pub{(nh6BO_^sMOhr+(vC}n|G0pROH(^YQY`ZRZ=8rKCp0uQcd{HRBcVj0)$Q<ks~SnV%c=cNi*zEd+6hwUlwP3MR#-Ho+L<_wFF<A7yP"
    b"En6gkNG?M!c(ZDE0(x*8*hqu?1s92tk<Pptv_G5ps59Uh-Ww`!YI!SchD>g@1|`#@*Tw2_Ns5q@4HSar?Do9N9&Ewgw$if|jptPw#)o50x8bs&"
    b"7Uy=IK~Q{m-np(qu9&R_)K)2oqx>F9WRm%N^Gn4^;sZ>1={$=Qxy6=U60U-%+4rpGg%wY`H0X&A$tEBr6@^x{-(eB;iE{WLJ;G~8<w9vDlX)v`"
    b"ls92{;bOfG4@Xxib#HNu=cs85VDr1HPl1>hB^fx@uQl^Zi9B&Qq0p&L+v3PkOAv=1F(;hKU*1TRFVhkpCT)Y0s0x>!WZ6PG{a8kiQk?>*8dycL"
    b"^HO(J8DO;}l~c^NNB+}2v)i&*3$&yXusaXFMXf(Sk}Z)(H(*pOAg>_HKz~JTtx*1`q0#tj;o(+elO+6OUug8IfK|mm?~+I&Z&a!3&Jpa2D+$S|"
    b"TeDOYxN!591Tf62q))4WwFoDUq3<R_0cu-k+c|grOBe(}bagErEEga2Y7y|G`9KS!9%b}dw+{PRuwPTJW-4Vjy#sq_lrH!{@8>M+R~Lm`#asKa"
    b"rV|u+3$kB3Gl=V`YOp~5SGn~rddj~fLphsy!`qxd_T*PPkLm=}OK;aFZOV9S!*o(!QiNXZkEv`+GCYV)G0ve#3iJy>00wj;$*B9)kGYT=dUkAo"
    b"F;w5Ni^_J!oxFO4j~<35=v5n{Z6=lAMI2xH2o^&*>CYq@RKXWE0es(ilO!0@q_5K33*aQ`A|>e#iGNmJk}15!s@i`#B~miU=v$JM=(ad$9kfT^"
    b"-R@(-OU#Oo{{5^(zg!vuWSyx>w6b=9UD+pa73LHN@wLX@z-g;v+6AA>Syh`jSGl&zP_kCJ5FII*9l-B~;$B)x8sE&jetzP_ZO5+G>t|`P84W*-"
    b"%U0J*ZTZvgBMPzD%C?%+vRYjFFYjG~FtW6+7)fYufRac`G)N84_9C)8H1=DlNEwb_wa$=`+PMA5=^s`rS<xOijv0Vmo?JP37DtJ_N?iw>1Jzbu"
    b"HAC_K{un_8=n7mvv&9TJt>;G3sTxCJ3XKx_?-n>;`<z&IeqpvSsM7VQkwb|l%46(pVuhp9<qxS9J)1-rcg{OPC?8)<+pdDlWTm_*7{zQ39+lT6"
    b"fT9zTbCya-3{#_tF$=@L1hIKnw|%Lf!QrNKH$Ya>lv?`z3Sg9ofot-Qd^QVDa|QtRtGCImefqSelvT*Qt=MxzF6=&eAXsm-iQ|2}V?#h_6(C-H"
    b"ntP)diZ%2?LegJ#s7!zQ0QO<RQ7_f32GYWzPQi0oC1)ETXmJm&L7z>rLaQ5}v^eppK~`0EGe`C)N|&pN(B)WBi>o_d+5D;f|Ki^rESf${63pUD"
    b"iC}s0X`H(g#u3oTf0q{Am-n6<-zA9nO6jkS-Cc@pK3Yljj|-3nWZf}})!KNZCXy&pK_ZAe-NdE545z%#%=i142i6kM?HA&>>o*4hlTjf<b8dSj"
    b"zU9nbe3W!9HQX<xVZTD2aFsE^l>-<Day@I(cRI3Z?QF{GkycxkrC=Qv$WsPz#mF8qrDD7E!{J@`7RoD$3T<g?IkFmCm35*z2J%gAxy>I=o4n4B"
    b"DuZABxCG<u0~GHj=R9&KB=-p;(FX(!X%saMo+Q($HkU@*@Mn2lxIS3EUtL%v0(?u3IuwdNUn}KRL#iLu4UI<1=wgpkb7ad;NxJWX7O76i4aV;)"
    b"4C}#Afbbr}x~?k?y|-MZd$2xV)t~V@IO@(gi=R54@3A%e8epn?&W(D1Bpx>{ch-dv?Eo!P3gdS(|IzF#o0q24m28w-Egkb!Srpf=niKz<Et#H~"
    b"+E!x*|K%xuK`eK+Ry*2R!GNok0G{%#hjVI=YJVf9<iV#zNN}K5a9eo~08F?vwSF-YJ)#<&P;WgR)arqPMfa9>eQsOBmyo4KI6p*75GSW6rxX1b"
    b"d`-Gm@@&qYvK-%^%y`v60G3l<Bo)G4+_hWf^yq=KO(UFf^{g3HCjN7}dn$vHq!ryPy~<}<*79#L5Q@or0+{IJ@$#>hRcO|TyMzswE70g+`P$B|"
    b"gBm~FDW6mHWlD9SzF2SB6wSC%xzMsM6zqi8?2Ze{UX&1uR<puw>Og}xo!4aF`)|AzCMEY~)|^Ui3<udX#KhezqLRP<N^QZUtEwV36psy=L3zt1"
    b"4)H3$v0@6LZBd0tQYXaa%lgYT1IUqovEu!*X2W~7Izpg$YrNUq^q$+0jz;&ZvyW3jj;{)C;?d^4W1PM2tS%q0Mg>GTUFtXcAb22jg9Tc(syYH#"
    b"&Mn+qPax#hc8e7YJt};j#a=H>#qyLB{L^-O+eyV2tWyrE+MpQtqlDbla)9I7{hVz!Uo8WcMr*yT$Zh~((r(8*LRL*cYBwZ*M#wz>Ym{P`4f#Wb"
    b"Il>d#K=l-u_jCd$=d*3Rap-%!=eGEpO^LVluDbE9lsflq@y=BRWC4U}=|W|})~o#59_gAp?D@VP3&-||wAjlzwxP5;VSdGdpW-XiHlVX-V^H|x"
    b"saTXt-&Y&jA4|2n=4{1<N~YObxpDqgnvj+cK?C!+3RHB7k3^u_jT(7Q-E&<o4W<|GwVr!l(SubOo${p(GQ9w>GHSNxqF2C}<17cHyBk?N=fv1P"
    b"T>R<2YSWNwlN5fWrTnZ`7lV4PT($PFbt*kLk~9ptADY`$v(QJeESbeVTLh_D49pQ2z|r~dh)=vYs;);Uc=4~R&48`F1>AN=tF2i6JHJF@#jjLA"
    b"(SJ5akm5+;f3?+-%{k?MxIX}v_v~Aw7evn<NJI7i`Noz47h~_X%So`^M&{bq7mNkOap*ma=Ywq@Y=vC&QRalr50P4HuZ`KP={~D0`N#DL5eX4M"
    b"`^$3R(cpaA+7cl~i?l8%HD!FH?>S7!0tgOVBDpMD<fs|!;6y`G=*VbhcacfJI?fFcpW6ove9|PihO`o%tniZ<+sl()V)u|&=Bn$Dsn03%hYA$5"
    b"dbM*(<Z2+@>Q$>BEA5AZM!!DSwon6{YaDZ-ZZW2lA$JB`vmwY6reAtC??9cW^a3B~>eJe+8mVz*MLFTLFzOz9BU<JfO0lNaP^{4lvgEaS?*b^w"
    b"@!?e6<~{r$Rw<lKpl=vg5=nWO9A&YMfJ?nUfH{8EiT@-mz0{F4Qgmws+<19!86&f@qyygaQ=Q>lU`GC6zXwkOY}6mek2Ztn77N--m{<^`O?+&n"
    b"fyE+80`skE<p!n)7^)r6EPoq}I!2Q-dBd^2Yk}cM4ZZ6t$M%rF<X1lr4z9q?Br<m4U9#DCZv%s)`%3Wpm545l)<-Wh=VKWlk^D30yBIm>XI8F`"
    b"3$ABIXmXa3UtW{+6Yt?DHVX6A7@8GfKBQP~w&gxJr$tTG+N>b446~xZqN8mbIrM1ftN=4Q<}T57rIelpD$6CEx~8QWl*mZ0Qa<rBYUny3Ih6!-"
    b";{%n8@;xkd^&l4v>*c(SV_fb|^Ksl69y{%ap85dXD0KT9aI7sv@;o#6vZk#LI{2|U17@gZ4{)pqC=~lp_}uH=@(?c!{`PITwl*mnt3RfIRxy90"
    b"bH4->VFv(x*)64`B*g2(&#7p$Y`?1<t)o4Gw|v<#%Er-cbAK$bbb=1QPAkJi=&lWT87D~w>hLj(I+OJ}RN90C4(2RxIaMxUJr;Q&2#z=Q&i8w8"
    b"N_2Kep~?nii^?HpGC4ad9VM^QlwrDr*IEm>1*ar4@M87i6LK)13VI^&TJRI23dg(dTCxVf;?yx*W#=e&R_)9mH7gkWfTH|LFKhy0nPQq=m4(mR"
    b"-_@DxDLZg0A#uU3I;Ix9;?`YroU*v&<>%P3_vPNq%<?T;Pg~yf0Lg!?<0R$SeiuO4V^jJ`03T|U8~GgnsfI(ksiZqcJFt*UslUyccu-rw>H!=u"
    b"+RsJFrNNH)l6z=`7KYrcNdfBYxw8kH6?u{*Prk|5uNKNBJ=jfK0bXCGv(~dcqBtY3A~X_lI4C_Lq7VK#uZ2<`uyDTeb9H1!%`*wq)!VFMgs}?C"
    b"YE;z4`)C&)jb%@%w#U;Ju!<Y{L|Qa!WmlN$EHdMRl>=?l;`tF2>YS{`M7(dSO|*GxaI@-=zDzl2501C&RV3}KSAq=821F8KAHNxYq(EKz1hhXs"
    b"OmO)MH|I``ur9Nt0G?yZo|=~YM4K#A@BC?Jl4{gJeQmH5cBFOUQB>HEBMFW!*Up{HI)&tgWocWJhk}!7GR4->lC_+bTHWLg>lC~tHx<2g7QG$f"
    b"(f%guuM;avX43p{P$yN-3MgB@qV20BLk<RdoDQhE0`OK9saKr{ofdTS^Qn_yGX&k?Iv20KAKI?a-nqa*C9~4fz67N$VJKCHT1Ak_=h+z(X-J2E"
    b"sWD)o+&5J2M~_zv{Y5cLcHKTwoiFdTi;$jkday3`ruiotpn_z-@PefW+7A}j(mW`)!b?_X+;A~QKl%r(ICc8zpS?zJ5reg&!>^Y3A2Rt3`_xN9"
    b"q-;frUa@NKTf-t9LQqppJ#cAV@k1<2VGN)z$Mf6eG)r`L1w~CzXOx!pQ>Z-w2lHpA!Q3B8ce$(h{0O`53Jco@vvd4KQBUO|oVIr080JlPd$1KQ"
    b"Dz5f6L%c~PyyA8LSeX-$F@9n=!*PV-;05*ZC>xc!wVF)$M{8{ASjmFgw+FMQrIptG4bcUUechGXfu#=Vvb;Ypn&M-3#4aY;7{aIwTeG7S$CH|U"
    b"Tbz9xitCpsvmmyu6*H;Ks>{Vw%{H3NwcB)WTbUbUcR~;#;_wXK9FC-|uARQ<!*KjIeNR%t?shv!k%+0Qb)tU;$0)sP3?ly0P~hSzRh+Z9`uyRx"
    b"Oxh%bGEz}-)HT=Ly7~98z&Qy1FztTmHxA@?ZeGq+Uo87))h+XFWMtP`3%a`3JAgD|aG-T03sSswh1Xp3u(VVwj~Yez8>H&w@~bN!3)*&qh<jE|"
    b"?KwK``5tZt12iW9^Bf_q<{?!qvAU6PS42V(g?Lg>wH%|j)&%0n61|#5HYlL}W46j{JM@FPO2L&pdwYM$ZM#|8x4nw!$pp3++}n8vCO%-+nO9I_"
    b"c*xJ%CawHnm`<zM;9$tJRYJ89ffl5P@r`!N<lT(+Kn2JEt=-51v5{)MTm-;2KZ{sx(l=!Uwb!V<4;z@1CmrDIA=x0AD<UPcI)R!E=AD6%LYrvI"
    b"C+k$&jDSr^sgPDN8IN#zX8Q~@;tUj6I*+fhq7nfZz*V|U^^L2}yYBS4{%8s$v(DSE9W~vh!}6>}*}sziX&-Om+3(x7sPz`BM_@-r)Yz#6@6^_+"
    b"^{aXicpPsGwdN&_m*trj!`cUxd23;`9Y9oPog6Cj<ziW5Z0zL^r~IgY;yk+vD&1tRfs|UCj-&b|Fa*TI<zYPTKAW9e1|rn#<rE<VBf7t=pq`B="
    b"io0X%eLn661rePlMdHKb3fh+c0PdB%s@y_|wJo`6m*o82d2AcL4HABUi>gIgJ>BJ`=~TZgq<PIZ6OxCpE~&iOJcOg1evkdwtTvV+4@yi6t5sOs"
    b"%p<HNfgeS;4V|0^zq|a8cN^=C%}uMbJ41*fiT;gUgvyu_O1=eSptt_D?V_W9Y)LYer{<OSS{t{TuYQFzAF~~313QC9P{Si-zy!sU51#K{VfD+A"
    b"Cmm1I4FVEUCE78ajIv)xSy?;@z3R>ckyC(IY+Ae%<@}Z^p|N|i_6gYLD@Xj<s&qU;GFEIDgz8G2D<Spx?9{X737rY`L35A0N>S+4R>24XSKkn~"
    b"4kcYfBxW-RP<QgG2@f#?84qks1G|%7I?xIXL;uQ-x%03z6qf-awe9SflJ?%THxf8YsMlF91!)J32L#!17VQq<^<UJyHE9ENe3iT0<+_mZ)E8)%"
    b"bhU`t1Fp6~43J{gxiNd|?ZHDEG`2}{2@Fr2P|F6EjUA40$LWusm^$p;n$ZNoMi+o`QWrzjlp&f-V-N1Ik!QyOZ7q9N5Z;0DNY&OPYx-(7US=3;"
    b"pwBp}u_^&LE9{=V7l@hj9e<zk{;Fxxx=I>)`}<~OjdD%UW@bBD{N7m%&F$z)afK{@l(}D?HN)O|4F5y`QlG`9>G$l;zfRKPlzXizkIl6Ef&E(B"
    b"*>*pjb>6rK^_RgFHBo%ErT2I-nhn80DT_aBMi#2;OCoZR@>48&;mjRZ9jv(T&azEwb&V^J$+?|MWyyv})H4FSb8J;=wp6_YqygJUl3$}<i|*;$"
    b"CKLjiZkBomthmXlmDiU``<5&t-ZCq#XC+t|gX*lGr6tlFmmOLnf|G1&x3MP?_J|X-a;X_>8Lt&teIV<K8_QwTu%%mZa;MXHMG?H}jC0jf?b$+Q"
    b"!n{$KMux%Jce^f(X2=|gVUYA@U;t0~X0?2FF3zeBf>*6PM*hYx+cg7Ii+~zM_2C>+Eow|)b~0fkO8fy{h>NdUz&xA$Sob;|{JZH5|2-iC0Qwmt"
    b"rUrGy&5mKn`_YA8l{a)^i=yoKvyv!f1Vycylot3!@0tnWKCeon?rqLzf>1eMS!G8H3o?Ow4?84u)R#UX#8Wx#Q8udHPDIj~^W0{vtDM+pTe+^;"
    b"f}$;S)^F_yIYxoG_ghS)!gKg!$7OBrFS)i84X%TLYE%gmGI?$%yA;bs#xzU?Vfber8w$eFfsM|+r#9?0k@Iv%2b$D$o+$L~=mka`+-^ROKyVOt"
    b"Czo*#{4T2hs=ORcou@wYGo(if4EBNBTCwHb1-*QBd2-hNrlkcc3L^Jc`atQePlul@jGxM&&bA_+g?R!M=D(*ME@c77KSy)%I?kPSCp9X?d@oF%"
    b"WeeQf#?JT^I#eAGg*~yB@7i;hRvBQ2T(u+uG-z-9s@Izr-}*t#-w6l!3CbBYxrU{!CC@Hk-2Bq%%1{HIy*l7fS<oU*L)bB2Q}|2Y2h^k?jnZ|t"
    b"PY8o{q(CO-c5x?6vTR6GFGC)%0nV~Tmp{Jk?Umn&V5nzO@6P&QK(rYVJO)sejD+KoqilH-xyaQyISy|viG3wF+p~Q=5ZL!@l}p03RbJI0ak{A*"
    b"Pkm6?pVm4Z0#UBl@rO`r8#qlnG2^Nk!G~)(N~%VH=!3~7u{(r}rc0*GkcvZyO<6?qGw+HH`UR2Pf2*DJ*$rg}U8)NHQe<RrK?Yg~m(z&^5@VUP"
    b"TYsy0v)Z)w{#f%`zkDFrbk=ZIspU)tIy5O>n;4@kHd<0X!c*Qc*9wt`(TO!wLm<O>NNGxdsI_7VQz|Qd8H997mAgt8$uq8rIXzUrHQlL!UK7~6"
    b"tQAT4RUgZ>yRdb@mwVSVa8mxulypzG70*)}tQQo15$RuT6(RJ=@ST0DYElxbEhRYj5H|;K)&mk`GdmhKM@%hOh21^5l>M$AU-Hkd$DN5KPX{<*"
    b"?430Wc=%cy&G0K7Kq^}cp}*-h=hmi3RiK_cYI>HN4)E^kDQBo6`9j)NMdN2`Y5~-*ZOOJeD)Iyz{n)+g$XugLAxC-@*|nQyyNzo9Y@q4vDtk9I"
    b"yx?;^){bp@2+Uv4_9({=y(@8%;!-gfqtbp7Td_H|Rk_wvbu>%~SzwvbiFrS8$vYjSMk)VTS-y%0@8Z`r@a}n=R|zrTKsZR-rh0cS9M7y~8`s&v"
    b"RQ-CjFVW9-2*iOpFq0t_I=vlXxBh%wM%_z{tZg3-2BXna>X{S+L#I0iDePvlBFtG;oxsO4vyvSIpNeY=!>?lEb(|&f?2NhXB;C0$WslNii`Bay"
    b"i)D_nyH(^J4Rq|r)TRBUqt6t^pUvN~IVA!ekK1t^Deh7DYA{<4AY~1lVSoXSxu>SAv7KqX0CO)|6?FI;WJQDr0x^JGV;iy6RE4v75>c81TUv-u"
    b"4vb2><onscKN%aJgRAo?A?}C_7lLK27D@&~6?a4!V{vbN!BTO9Ksq3850N`7SyEd4yJ?hcGuo-&F5gX~(C*~zXji@E8(YecQ84$jSsxNhbtJ76"
    b"MyB=#$43k+Z3WF}l`Dcg5-fN2tIBIUNlG3t`w!YqZYX_EG~%nLZDkB1ln%-RZTdk&uR6qTsG>7O%4vBzf04>ssWdk-uZ#nHvRTEyM~rd9xL`=i"
    b"4dr{J&!_?8*{yvwcGPC&*-{&LL+35a_UP*L)V^9*=~_{d7-Lmsj9qKsfurpso~6j+C53U!nWz@F3VV&rZ9pVX&<(vSB*8y@s3$A<&AI%QKg=QT"
    b"u7y+?Z6&$aNb{>#4bQw6t48+#se178toM(<6gP1V>aR7+=lsf>H9Bxz+t34FfNY*^xQ;J%4spOlizn+GcXeIs*j@%$+OPo(+bX$`bQIH~+FfOd"
    b"lM@Gz7bmYs^Fzt@+ey4?uxu%!|7ty;QbE=3-_wCZcjrMjMV%GvV~2In)3*m4)r3>^`5aYQ)-hVYO}}!Y9lXS4<em);pH#YDB-{t*wo>lZz!@8!"
    b"P+`m11QUQDVTT1_Y*oANKK~|o%3dBrQO^1hh+2HWB+fg(Xy+952W1?#M81i5$R=!*aI(!0RtLq{a1!#ncUeCkZuh+Tb$n_OL`X-}*8P+1OdH8V"
    b"QJ3bb@?dNxyml^#WA{70b}{g#iur8r{e_}ZqlH3R6N~HGGeX*JoSO-*7clnZ(YZ%Ge<cJyrH|~j@D&##qOsWLF6(v0Sw}hnk#IoB-^L-HqUGp)"
    b"$CfypT}!43z4dkD!p$t#tmO7^%pTFm)KaZR?JQd_HzC1t7Ssw+RR%w;-wAktAPRemlW~1YctKTl)FFr3ov#uNhR~rEMfQyM$j(HSZs33${A2)6"
    b"StKwb$Xv(nkoiIXxci>vV;R-=R1fhmrPbZ6muauuAX;EE+t{aF1yucty^KadB<77PYBCr*I-+G(TwKHc@>b^`TDwY+!W(1oe3m;<!BUP+l%x4p"
    b"jaWST?htX=ONY+!NYcicb|y@6^!{pyhEP^-#%;Pl7O55cRD5%F%;z~f77`aQ*%jDnfpZ^rUUT=O8(W?43{N@~(Jlg~{ju)BoL=#R@M(KAbKtdP"
    b"#J9Ybze#zH^M`=Er&Tdac4}i}2spd#f<^G%bGwk^ghHNbpHCi}H_xY^=1z1lnFiES`ab47{&gwM>sQZVB0Pc|8g1+;5*QHmPrQ)Wna0yJm6<Kl"
    b"K=yWL<nk8Q>@E68|8vy9!Suqpmw+%sQdG~FVO&rdlSc_4jz4ge0(HyUkIs4bHone5;)JB-&ry_Nix`27@%2O*Wq|4?V5iY%-!T5wUp2+JG_Gzr"
    b"wm4P22phMSw2Zwy21h6gJ6`|0sY7@9f`HPVb^O*UlIx@|az2TYY_;YowT_aAe}BVa@ge4@>BoPS8dkK_VYDW+#?Ec~-x_Kbeqp^m%Sw1F_*Edh"
    b"9Xl**_;n)p+u?aE7iwJt&E7AbB<JbG*{!k~U=AEl_B9}Otx5|>YEv9TqlFucIWL;!8ls65h@fX{qq4go2Zr5UCC{7W_0=a94A+rcU+3T%f>Ko|"
    b"0bRxNhOaSxEHQ<6@a^dJHFkdfAf_QGG4ZY9KjrZK)yV5>p<Z#X{E06DeYZEgCw<V^)`e&C*t?ik)-Q$(f&Q#QD_WJWgW_9vSEx`rtBU)mmm!>j"
    b"YtC1RT!)y;4{47&Itbs@+c2Y?Rj%gPQB{O2&$%_*0A+B@pherAxlG%K)-i+s*}+YtF5UFzB!v7MIFDa-<zkpp*Zh*A*pXk`lB+Gcxu^Dh+q$9u"
    b"zzz85{Kg7$&RX|(@cXYqc``l>wXbt#84vI22p!tE=_5=I&f);}Fmu*w;Ev5Eth4I&s?%}Me?~RFI}nJ-an!d^B3r9{uG*HF{*_`^pS_Dfqe-!|"
    b"<cXd9*hv;|=SnGCq&UQbX6+!k)VcC&u<gKTofB5>q-Qu32dzsnT7wUHqZdtikbmUsP=OK%E{@7$&prOvo#N1Bd)n!{@`2i|AnMm}UyM5Y#Ta3@"
    b"fba7c4GcbfyA>L>*Z>^W3}4%VqVq+bT4v^TY%55sDP`$db0vvqIX8weK(*$z8wrL%jwW8U)UAVuUIBjqL!3~UU^cZo8k-PGpK#-T-C(==n*ZP@"
    b"%Hgr0;EyrZ!TUaI3f^+pu3wFg&%@^x@3zz(%ZYj2o~fDTcoiYUeY}3pS+fE$dpoT%d+&ks=lw9-1>Sk70u*Gk_QA=ss^|wEg9h4HqFw#CYAAP0"
    b"=m2@;;*xTM5!;X8#w{QWx@oB-&(SuPIxhn}c5Oqpt5yz2snwNn)djMX6Tx;(_F!P0_VLzd0LX(MIvbriB5~?H<~BIpChOcX-Yvw@^&z)x&Dd7a"
    b"r?>+J{PtMB_AFMf6>VQR+7#BIUs?<bU}CGBxn@oHnGaPN-iblkMaau*gt0Q+%IgP_t|Ac21Lj)dHB-ZF+(c)+nu<c_c-s0f2ABCEUih&4Vc>_d"
    b"?_m{I&KO!T26|rB?<rP&^^V(^-y;RjGQN(@ep=X#^=)9{c-HUn+uT;HUSZ*C4{1*)bt3*zW=4%qadw=hs40e`=_24$Q2vw~wQ81h_JFubrMkDw"
    b"((sn$UZ4=TFXpjOwy;>c>rTc>k!vxqt24R^N}fIOxSqb9#;YcL_ZZ=d{RntEU=9nEZx570ok{hjxMwe!ojyp39EVhTdn_%=X8q<DskFuy)mGaZ"
    b"rn|o;k>54K{YpN!fwVkUhZfb?^sa3r<8f-un$x3p;UwQi82|avoMlrVrA(I7yvp>YOTIeW(g2U@slHB>VsRngu6j*Ie4}GfWKv6#(kdagN~Eg^"
    b"DqmBty1qOzDmCj1pn)9J*ty~hZjf3a&8!jZ%X&rI)U#|hir)8?S6qy^V@enX*G-h=-r24odSQJ$FEl;_03EMzfF702rfa@f|6yj8Mig`i+q0)R"
    b"&pmjhSIh=x)TU8)RmY~okSndy3?qmy8G(HEGLyCQzRR7_uaQb~^REvtpzCWgQ53zi_Sgnr9a~x)s5~Mt<mzO|&Y0?40pRXgn+J1PI;LanPAP7|"
    b"RTI@}D`uxAw;|1nThAUugK(f%HZ^J$7WD6<_Sx4K@Vaq?^p|L}?2gL5j_Sl`2OR#Zde3}7{k|IIn5Cv($7sFlgL})j6o560lC8hB(g&UYN=ee!"
    b">3SE@CURIo`9Bv}9!je-;A_^#9s4VhCcEnCtnoH5SuB?y4<Xef0xov=Y@4k|o#FN&#Pinqe{P>=0PU)#w_~o_Uz9muOQI0YpX64C4GH=I2Ax=C"
    b"+)cxL{TuoHQ}<z(3j9tXuFc>%=*zp>gWGn6cbBt*`Kc`fwZmPovU{ZyAAyN~$2^;{uk#vIfbIW|_TVr-7Ta^rZPbl`XbXU;joH!PGAhH{L}-MA"
    b"r}R|55~ZP=CD@Q!|52`Nw_BebUdI%EJ5=kw(;6=<f4yzAkNRbqRmqfHQ;ZBvNBG@?f4C_bIX3p-nY;6VtE)ZNp0#mZjTzhLfeRR&EqW2h&bruK"
    b"oqdOaX<1wizU(#@>r0P$lh5yt^wkCJ&<*pbgvR<dZN6fcy!$!p$O>5mBd!k6t=n7);M+N)J={)5tol<vVS<(2{p=-V&fd$fzp&4!yn^RQ2_P~+"
    b"r)2@CI_?r-5dN^xBI&rXn;fBCGKSY8hCbBB5Iw(KH|V1yLTYo0Uu~y3=QQqS{cguL^r|H~pyS(qpKZ{o(9WMZh=~Ws*AaA}R@IsrJzVO4Iu#$G"
    b"_gP&+<LK%dxtO^fnj96RaZa_cEyT_lC|4vK6DCHHh8#g&uQ&R1CIg@UuReZx$i#4OB}r92saau`N9Sc7SkvWKcRWEV7fp)yDhK<nM`j)xK5cPc"
    b"_y=}JM*xXSM?26&?k$oPmoIp=6UddwwbmsUt#5!V{47nTrw0)Q2eYS&IqS4i^%}9gJ#GJnPja{Ds0)r!9lzO$UR;!3BS1O}l{eZ`QLKTr3`_1E"
    b"&UI}Gwjqc*$Xx7@;8aJR7XiiBXYy@ETP?9_d%GRY`pK{U)9A`ow8#=9s0TKd@2%1U<$U#X{@NK3u<YUWt9%Dn*2m83H!E#l^<!(?dfzUA*^W_1"
    b"drRIpc;G~wwRoxmgh5RGIZ=q($fVb^H>^shL{$;zPQ(e<K$J=JHiZNRXCrp-jREkdO?&<~`QWN7;jN=Gt1VgP1c?>ceA);y*Q0F<+QV~u#Fqm$"
    b"P3L>dKHEMOU=71bKSZ1Q36=f%?J=ChqFBt_Z}!;Jv1heZs_`pIr2c*?-0wI{)?l6R^?R6vY2&GEdbCTtG()5x>xaq2L7#LH>02(R#nY()ZQof)"
    b"O?5YBd)0<>d&Y5or0Rk8skG01YTpieILxo3ncIOojf3iwbK*!dH2pdjj`e;|=0+p^2&D7sTpjps4&fiTj$Q(Eah1RF$O*>OS~Xb1nyLlYS5dyf"
    b"s!2L(PE%fl&XqX(IP>>7nX{(qYx|wfp0-aVM&CX?k)P+e=U5&zQCMMD2ZuRp>b`*E&1OTCSDgcyT>^#wv4dWfg(Voawn6P3omo`bh`D!rl*V_J"
    b"a|wkvd2ik|`I;RxSKVFv1Hw}WcD1GLaDTQfI;J!FoW}p(G?a7G13!~5yB*JtaA0j>^s+6@|Kg=T`T+&%F#(f;uIpyZ4)o}R2;x#ro1cu}1K0q*"
    b"?!PIIHvS*V<_H@l)0A#ng6Q3oxhH!cO=<ca#J#oc%|Xx2seCnM_5{7UsMhkY8jH?`Jkc3Chb+(Z_rVfB&kLhS>gb7xGxMxatU5(}xZ-uTb~(p)"
    b"3E9=ygQM@wTG5*%X{#&JTau(8Q4L(DurPVr&b~z>-1oq4yY}?kd%ISjHJK{3@i*SPeCb-i;)lu$c`Mg+8A@iG)}LiNoz$hWGkiK^{-%L@JC&*f"
    b"<v%fi&(%>P<m?9mcAA3?9R_Y+sNDSD^oNeJS2QnbkYq*+P)UD#ZR1!tX+yHd*YLZ#<F1y9SA8WN_Rj9k{5d+{?x~lbvyD4H%;)Qj1%FY4$ip1H"
    b"-`7G@e4ikoPRr3$fk2-X*J)AQoxz~F3r|7RShb?5)Sekwo9B#{<Ybm<{RZT!P$IM=)lt3hjNZ|Zdgv;Cz0GM>jot&dSjYHF<)i=Sl*eaw_I9dM"
    b"?e6QF_ia)pzSiBD5Z6;@`R1{Bin+PZ=#b;-e98HA2%qK*62a>50%Sh`OaUVfRt+yG;Z@ihh4{5~I{W45YHaeeUC#PP?CCsDM<I~cz?jH4JE)YX"
    b"&n#1fX)f+=Rp;;Cqd`~UM%&NGS0%O1AGxWXe+`7Pp)Q^d2JbZCIl8w|b8grzMx4%=RHT9Ys5OF8>MduDF3C8j`Ys;Zgzf4eN6kN3>sjSi50Sez"
    b"BwtsnU1}bMqL@_l?NRBJU>7O!;<{+wp2xXKz9=<1u*txGPi5rwHmF-dJ)fBTPb8f~0~8d#y%;*V_&7R&GjElMMqFh~sDHnTzg?YZV_TiNHq~(g"
    b"RXc5pqlK=L9R*fvq;AI&`uKG!3ey@k0Z?W9D7?lpp**IJVHutCaW*m>)$odo_2{;^-`bA;>g(dZJ&m)~*wt3ZS+(51?FP3x)^oRx<RXm7I&pvn"
    b"CVb%mbAs=xnV+>`IXn2OMp9QPtEkb;!JEyInRcd5`{+7|N5?yMmS2%D;hh8nnsRPQu5o%bEcjG6M$whrEPVyfV7WT4)E0dps|NJ{svRQ+awe8U"
    b"f-OfcI_j2FNqpH(q?S5$v%|hY+yh`!kk_~aphojC6J~T)I5J#Sc1t`@5LrE*fVpxSq{i~lS3PL?l6oa|<wkHQDRW%v#bb0ZrV{PmFgtUfw?+kW"
    b"Pfc%><ke*|YOa+cX6vhM_`<dYNuI6afxCW98-R~zeP_6S)*eh?yW6vFTa=?jT?ues4MR8^#3Y#(HD7C4^D!FIx@9`!xMQR&97#db)md<|1!t9>"
    b"@{psWh0EULPw`X|!7~ODU75C|rOXiB>$x3Swff&Oz;d#^9T421)rR%e`li%5Pki+htz-LJsyuTK2m{~o?W78l>BvdlGc6;K%1`uS%Xw^LGT?jr"
    b"xL#k8s}38eu)c{PK1xZ>MK793)jU#1vScy6OA2&@UC3VvpVTnK{t|&?B!F$(;cez!CoA%XVSp&NHB>2*-<rH~@8aSwF-V5SGk8_BOO<O_S^F?Y"
    b"Jwks4w>T@3cjBvXMJ9jv{&tla4TxfA$8UAU)Sjk!Z__QBtXJ;^VYW5i%ZrhN-0HDnYDwP3+bYx6I0eAQv#+Mkh1O)tR-#V#tnQXLhl;EgTW#y0"
    b"t6a^YD_-poJN<jTanq*sR9IS-jsDaLxLhN9YJ1*$2W$t<wI@Ne8?4DY%HKCK@+OLTn|WUqkQ(ibX1BnLbvn3V6iP@+DU^b_y8~ZkMIef2{K(&+"
    b"GZ2t6Uy04i-}>`5<La@tufQrPksqTzS)J92%;8KUl(*N}v0OeApLbLPMv^hKpuvZ{4?0qKl)Vi5DDeS5(RjgQc4CRslPx11#fiXr^mo81n<=!)"
    b"$%DNQVF?aOo$U=eL`j_t)!CE4z~exi+L*CpDZ^`aT6&9}w#B}E{`Hx@ZAw456>1bV&_?N$hsvJ!E&yL1t7(Ocp0W-XJYIEpYPX0)K7Y;&Zg0fO"
    b"^%=0+uT3b0lb_`*AERTak8LFeey~^RYDv%Q8e;059{5?ih~~yd=gD8`LG((vuTUGBYFlGC9P2&iZk6;q|L_mZzD`A9DMN*X`p{k_@n(K?)oNOL"
    b"#EpY3xfsD`xGJ}|=NADIR(S!%n%Q<HRc%4dV^d!0wy*t?3EL^!tHIvGVmjlbV~pD)b!2o^t?frL?{iNACSmFP$WF|p%6V<xGF(SFmB-tOCcG~_"
    b"m{}PLO1)8(4z-)X6t0aEzOE__c+7s==X;>kWL?|1X?1$*+j8rz6_X#<K>WH77&_py%^Ga(!3AH<<uK`MGovbds>$TnhAyrq!FCv5O|9DYa9gx8"
    b"tNOc|(gP~^;+2{1Ml?T7Fa0%;zN+zAJ!V-LV=M66wFLmx)1>-3({K&UD-A;b(6*}OnE}ELinm$eeF2oc_tmnxE6pCzVfpbIKKSJPHvnC8;o!sw"
    b"KkGpBl3w>5GstoW3Vn4eGp894PtR4G94V59tghaV=Pev*QcpiW+1cB%sbzc%(x`fh#6`sq{e6+%9HZPJq#w9ud}$oP6}VIkI||14HJc^>*7M$!"
    b"BQ7Bwo6xyMV2`Wb$X9_AB_5wteYt;XYz)tZCD|VJDu7@#_*avIy6fxjby685YL6oL;2QPXf7?*GOJx~<y#y56x4hc7?eq`S!ob3dkU|Tm#<Kim"
    b"jt>6)`QXJCWp_~owrtz2aCH%Kdo)4Eg>+^pK=G3MKIErg#nEpMb1ViCv(uDBw+a_)rKcCb3;n8q7)t(itX8LQg51cAtZwQjPIy!qC$n&c!_(=2"
    b"D!z`CBqQn|`*ujr^5##>+JCrum7eqBFjUwfNbS1qaPMOevvR*ow#{8J6$>t@f6YRDZ6Pdijs4!~=)|)1_TcBC8DLZkRojAl8?xX4t2z4Dt~6>D"
    b"<u(CG=Y}F#Q)jM*3O;{7LnS&=x0W@;7TorZs;Zif=!8SO&OI-Abn3)|n6tXZFj2&=me+{o3AROO+4QuCR-odp{hpddcC=k1KwVIPKuWr^lU5!l"
    b"SsiEzRAs9ZyR@fo&9J{pF5fCt<l1!hLe0^hdgGzkXybMoNoP6z>r_g1d#qv$HQ5Ec!t0{2nsnVYHo@j3>wW7pF_1YcQo3p})oDJRSwu_QsjhRU"
    b"JXoq%8+^ru)vp_<sg>wco@o7b%qQT4%748!N<iF7xA-tKB)>bYV=EHMzA)~0;Qdp*7(iXXnbd~IthvQsF(!_8+Of=eY9mY4dw(@rtOd|p%Yg#8"
    b"+EsU<|7{-!twyDKD>LL#up0D#j6Fx^r&jv^@2-H1?DgKVOASzyW8^Ey91J{3UTXh#@*k@LE>+y$jE+W^oe`2UQ<ZNYU^5PYb;{#SlJ10CD-Wqf"
    b"4)bX+t;&#*QIUMiOJU*W)CbVOs45u-+s}4q&XS@NvzZQhB(S2}uC5jC+G8=fuUU#9oY_HiRaJ2ezdQOFjEC7VIzUnhtKrI1;Vab?uyK}605s$j"
    b"M@OlrJ3F9raL;I*ysE1sATe!gT-yMs69ssu?UwP~X6ws^MzaH$qbfU!8Fs9S$$HeB+>UCONtM@ewWG{02kKKzXyYFqD?fs3b$YWguC*?{YQ|oH"
    b"q;i9BumeT@)kzC<LF;wbd>bk=p60(yG-aC2vp|qAH<M~u8sB9fsrE#i`RtiN#kh~Yb+ewU>(z4@dqVST$`_>s_un?`0ju9xIg;#9+Et5)Uaq}G"
    b"QDX>6U%Vu|rgpi_U$xq1V0OF%2NP6-a#^;w*#o&kh}5t^o54x!NW|s`cMIVA*rRVLB09n7sqbT%HqPb)tY7xzpKow?lzz498?mQ%?(k=xEHORy"
    b"_H=g4KdH_??y#qJ2|XierebI|$3=^MYtg#ubK@AVt*G%{j*Vka+k^ZYNN4}Z5iwsmeaUT9a};<TZN+w{59?K;A^X*t%AwAu0HdbPg}OScrh@Xx"
    b"jxyC%?}++YH}AsFbDJ=!_@Ane=@%$)E7#czo={Zd%Np-7c-0;Sg{@AWoMIZjIz3_gZy#4J+UDBO3+I+kdqW$j(kv_hI?!qoOLNi)<b;E*Tsg_8"
    b"xOR0g4Y&i{LwtCOrl}XlCM_LTiB@&<a?X#rEr<T?x4d?d(Lu_lV%;^M{N44QLCvH7>vRWwHGQ-1*p2d0mxp?flQpi64gCsQde9vs4^qDVv##x|"
    b"Xl^s6WSIT4Z4zV{Eh5d(NYH@pb;SF<$De%Lm>PWhHxL>q0IQ-S)x0-nv-V#gKr^Vnj&9a7bnbIaQB;$mf=_|CE}@X(TgM>;CsE)llZmPOwf!By"
    b"Z491rYLuFdV>3FbSA|A2hJ{#nRdadipl2N}sw+Ns1|WC*s*W)hO}Et9g<0>DJ9}>K0!HASoz(c~0$QtIr<19ZFIH)=-u%M&&;8cOVz60GY=i|6"
    b"CKY*S?CjCbxYj!TwHp-1@3xETLBU4hEI(q_UsY?z@HQj48T5$MS5c;|y}!yyxH}FDF}#+igf~}PB&)4f4ePhw@u0bOt<~I>?p)<P6H~PFRmw5@"
    b"ZW`FJ#|(G0O|92yBJvE$tExMk9XvqOj`UZXXvyEz5lg70KT;6{O&Ys%&lS0^znNgjgB_=h0REQXQ!i7QA4ozO!o2{z>^4g`>F`BqN_lvoh^Hd!"
    b"THJ9fvd9nFNOk0AwbbShcESbQsBg7@q_GC*g+QU(IihiZxgc6ghB0X0s}q~*E)^x+$#qqP4d^lCqsNwPMIULjo@>o<>NA`$(_PPW(p7a-ScRQR"
    b"1D!&Az?VBa6%?YoI$G<u#eyJ~w^2}QrS^4mTL3&n6p}6I#e;T90YazU0^}tBs|xYc(`b%(P_c=sSm>h*1T_r5dG<S0D-Vr#Ee^EFv3tah+MaEl"
    b";`#o~t6Oyx;aSzNtc7IoJbECuFuL`qRR~ta*<8{tT=na#xc5*)b7w=fLw$Kj#2pf6Lp}Nsv_u5W^H!4USly+$&#I0u$gd9G(qaTSjEd`Ud}fVn"
    b"o+^sk0s2fCEP0fknc`Guw#?^RbY@$yJ!l1l>%zBYb~KVvdK^LC67HYUr-~8sXYoo-xg>Hb_+gvGznvrUukNgDnqhTypzI_JDQHdhYMqTm53s1&"
    b">$7Wnb8~Vp?9^*nv>!C{Q|^mj%@<0|vkICYnsdsl$r+-Ce=rHoc2Tr&AI(%PyxWw7T1SF_woy_CFtU8zN;nAyh3L`hslG@&xW6sWx;?5F`b|MF"
    b">udynsL9Ie@P^s$?6)U=Vs~ckzvw*<$<hF^No%xo^we1GaY1>H)?y3^vm56vU?2CMx^8{~qd8fKEOC!0V5IV^UB@0{lf>vVc9kq)R_`Nc;i6e?"
    b"HK|2?raKL@MM`IPh`t6pv<5*?b_7u&o<J>rhrhd{4i(BhhxH>I#e78i^a*i0tDw%hEGnuctC|P)_my(}GQ=|UK`0X)3$QYE88wC|&%B5eQvB$^"
    b";f9o}9)+hZY|=QhVHEalgK=-3qt*jYcs{_~Z;b*Rbvf5FdU(Nh`TzoFg;l10tFo9zU8b2Fdga>{{cHxv5~zMMvuxk1gOGk5XWZoLsCC7qn!7r&"
    b"gl8S~%*Pi)F^5=uU4<A%Ez?M4*@@}OX#tcid-?^;Dk7`9b7VUy@IziVGr<YsJ*!hSHP8CJ>h%-JEmVH9-UtosiO#dN3?LIYH(TjKmy5d5<Jxg&"
    b"p_ohTOz7wjy@6lr2a}>K2g4bu2;lIyP6W2D@M<X{A|-W`;oLR%LEmBBep_INX|6}LSDuF5*r9e}w}w|G9G#nDK>Y_d17|<n1#Jbjv15?RcXd8!"
    b"$95j_T6OPRluaya6BKS}X2;lbJk<uP9<5JjPMg7E+!yxi+vDpuEBE2abk@a$Lj!_!nY#pU9e=3%^fxk9e^68A+qSI6?|daK=9h_>uR0f>%;qK#"
    b">K-MWuy1}!0i)%uz1dkkczuHI;`&k+MOtV4Age*G`p6ep=VEK;xfFtjW>Q#5iF)k0UAA3jo}1=^fI{_$ZeO^QPNS*G-9dv!>1>au@}yXKI>qn0"
    b"?r@ZmEs;rVVCX38Q_%`$to&kaA{9b8U#sq6RSgGo!<cLN{oAViP1AaI)pu<>=F)lF=*r_YJI@fzpN50(AK6bCHAtFgn_r$5CpP+DG!Dun57yXb"
    b"7q*H+wE^tQh>g$M9_v0~MzjtZU7a+dmyS%8zE@Q(<SIy2|A2nm;FV&HO$dVLF*~|mi=>Rmrx{s?_HyT3cH4aFL%LB@DbtAzeileQifrzA3)~1t"
    b"MNZ-uxg93iYWKz%u0QdchQPxg@NLtz<GN73bxncIJs+>mB}E#+i-WX#|5U~{AbXZ-gLSi*nXw;*WV8D%Cl#x$+?ivKSlc77W|1`gJUnpAZMDQ6"
    b"&VwB<ZH@Zwm*fY=T}4kz_43g0C6u(FB<cTyS%tg-Ds=!D6#ru!LGe}I5y3mb2%hy<w>V67w2IXNc^faEMh4WoQR7p;z1>O84V{u%gE(FUhu`lK"
    b"2mZGU3%q=On|VIZ)*sGZgeL=wzQ$<OCktfM!m7<2etP98{3s8YB~VJ=jE6y>$Y@7f3o`Z933Vs{$ae*)S{9dFikS5lBCLlp{(Q3sXvUl+_Mdy&"
    b"2pJNWocG$|o2$b^Cd`u-*uJW|>Xk@Crkw_5l3bz~SjP$ZbUJ#6pf%)5|K{2@t)1+wg`x7PftTKqk!;6P-(+-c#x&#F6Je`Bne`}aql<V9>;{9Y"
    b"shz5^&{0k4@mD1tV1pX&N(b<PkL|uH9Cabh&313K@}JQeY*AM4AVBX_UO5nZKpVPPQ{LBqejR<Ny!%Y70JE7#a}|~CJnGY?Y-WUJB@#Ncj?x~n"
    b"sH6-Ve?4(_rXEij%*CH(ZB8E6Iim`oofud7J=jqZ7pQhh0|4oq|0&RCwc0Ro`OQ^h<z}hC_NPd;!sZ`+3ZAzig1@ewlKu6II4kHF50;+&SX~q@"
    b"Gh@#ap)fJ${ANqUPw#m<L#byQPXC-6lOcV3YdVY_S}ce!hR#4K+{~woa*eC1biPY_(YU%-N4c3hYs$BdmsNe4B1UeGIJP<5<Xe4Br5XE=Ug(};"
    b"uApPmRJ?RnQp!A^>pOnJtdy84hVV@hd;OWm0nkTjkVjQEvxYjT3$3?j-I&z0voDzU!mBWOJHTn}x$G<+_*hXyCvv%quXcS|Yrh)B8gus66rvK1"
    b"W?kD-zcPxGS$GNS;1eS5Q9ctPD>FZM07;m<kdjt;2tP7$<Jg?2dT!O>4<n3T5Y1`lly7_IyJ>dTWbZ4+jraT=mEasb{}m6bwg?uK$w&T?)*4!Z"
    b"Lfj64UQm(j`je2GGd0j{tNRn+m#uOBmFED!UBI6;u)8|N27LDZje>e+$G>&RAVo{9KA$aAmV9=UbhUth{!gumo!D6lIHLH-d(ITmVaJr}YYM3y"
    b"&<A(<y*0|&mgrQ9m_E2@72vO$hrabNo?xi6$q3KnRl~W?c9ZKu(Iv4R)yXy<d#+B#=8G`))mSRQ=_U-QirTRH?e8=?O0}gj-qW?dJ??Jv4h)6q"
    b"^UO-AQ%s5VY__4)deDEdwrmiyiyP#%O)gkd?c7Z~$W_jc+Nr%TE_(a>sRtH~qS161CqGeDVMK~o;Pb#JbfS1J90u52bYfj+E!1U`{-S8sSbI9N"
    b"E&)39rWg+@c<Z@sYVdVmL`M&_>+f0ME^aCMVR-Z&WmHyV3&)#^1;tZIan-G%cfz`a4`lgHL@ub2<tX2!#eDTE#K1%XuJ-!0FjG34K<&9tCUC$o"
    b"TunrgW4n^c4(_Ywv6WhlI+v?eI|<K9@mGSrHfGb=)$w0H^S$^yy^^uo@)yOcZ_3xI5CBOvMz%Wo62a)a?NoX{1ED+F;cf}R`D%3@EKsc8Il8y2"
    b"4ErDF#jCv*zO8g2P6=eRxmzT}+_L);tqL_6WeoZ5{P2HTum}iW%fD;SN~=CVc{-}f6%Gic1iiCHk@^uQ9@gbxSq1;_K5Jvhb{AoK3Mdzm(rDlI"
    b"tnud_Lci+x`E<aRUvAIHX606by40Cj-&X0#tmQepHl97S@vXHeUS!XJdLy^$BiAg^L0em*?f4=e_~-^+N^v2zO6$?V0<!2?GUImW#>En_E5xWL"
    b"%vUBY8m&~5BNl6Ql-{CHXI-3FfiUFk(0egjVlj6I&agk{J4IZzm}Nrg^v_P=CW0>B{%m{vyR!l=`hb=wt1P>xGd%%>ICigzDkQ=6j-TDs`~f@M"
    b"l)Su7I3B0O+n{3y^=Nau#I&}XVE<Q9OsM&6$B<Kldg3r52fxd>Gx_sbHI3BZ>$p+EHhYO8pK0IRMxhEfw2HfK8b5P>YfN0}i8*cW_6Aqq`|)bL"
    b"ahs0nt-D5R%l&jV-)g&n-t7UEcTh4Cfo>pTW!>w(J-(6ASaW1<I7Sx8=l48G(+BE&U;fpP5=IkF-vh`gULd7j9X#->9#3L;nsJ0-`*llMB^}+y"
    b"Z&6Thq}+zL;P3ZmMBPn)KI+D33T|hI@=FqbrV-D-J%IEAD?Hmgv8<KK7E~hCvgYb^4H~*q*ZFS?2WNq8Gj9+*J7@&X_Ux{wT#*JAg<c@Ow_S9y"
    b"R2{LU;X!0vk2laP?GN_;-J~AXW;5C$30m~(M`6Ju)kFZJ6?^T()?<%p7#%8iYwUe{W+l}LVPz5he+Umyv(b9u?Dz{~K{`REb3d+qw^RZ@^S7)Y"
    b"4EQ?zoA`30ZFiC!<C?oO=Wbc*@i#uI6#I@DSOw#q$jsajcV`Wyq+M+o&`6fJLh0TGXZUo9m`A-+VUKXbE%1J7P4{#xZ};QfxonH!?}g2;x~=h4"
    b"8w7}9rmKiv>>%DwF<i}iwR!n{P#SLQbqBNoNEHclnWY(GT}^htF2nId>~{W9O=_X(r%YfSm0zeUQl!7%W^3VB8@pBqjE&U*&kL^dltpUP(|9@n"
    b"X<J!2hnr0OWf{hNe4PjI+a6y>Gp76|8G8pXzwKkyd8E*C_1vSAT(v#7S!WHCJ)o-!siQV%wPE0-cvV5cwrJaZz*UN;7AdF<_N>L(w=EM!C!kkw"
    b"AZ|h=I7j+yxEK=2s_S_DR=se#ZQX3mW6sH%LqDG1Xso5Kv~W7)uk?GJ>>y@IuA3Ro{au`={@?7@{Gb0fxc?^@@3B1Ry9b=`c*XN;e6TSz-a8>S"
    b"Z>AZvC&vBE#MP@M&0E(>17u1Nu8z3#xI2~9JMHkmtD}wuZ!@2mNyBm8GI!X-7|~T%HQbc14plCg_0d7MhXvP$l=f8XgtJfW`VaDOTcw7oqs^nc"
    b"w&nzMf7Fxu=xi!{-*c0c3;q&rDBo(^Oo&=SW9_Du4z3AVp+*U-uFNoC!%~kL#aCSS;dJ2KaofAa!Le!DvljSY(N3tI(~lZOa~G489RT~U(M~sX"
    b"a#szO>C<H2I@dY`m2rEz+G0aGJIh_`P`eICEejj6_qG?NVjmr^=o?G3FzdzSn0jR3(-H$4w0-R<Mhq5a&v(&-vK)NKXNxuvWrKEAV;+p$*mSqx"
    b"=uGTu53i<y=P*JF2UUBk2!R~3C%megwn6V6BY=~yvn41hYrZ||E{o=6Qe)*PUx#RLtM_k6&z&agz%oP^InwJcEAC~LqX<}?>1eH+-&q%&+BsN6"
    b"c^w8Z*{B5*I*#t?^g=zuvLd9wV0=}sZ7Mq=<2y^)XB;vNT3#)|M>|G)HuC8EJ}RQS>VE0e!nmD<d)ZySs}oZ`Lzp;hs_K5)V)(FnRBYQUj!p|l"
    b"@-E}GzLQe8icHovEf-tsAHiCC?@6N5t^MI@YvT62N?FxDRV=o7T=_1=;N5xiaEH5NY|b*FO~1o#>uC9{X>>kTa<GS-cYK<bO#Qn|;nwdTYqMjK"
    b"XZeP9zVq23h*Fzl&%G^Me^oPqJa2RmhrU|YE90a*Tz9N$3S;%gHXY|SL2r20@Ur&8Q0i@g3Ux!9L`|IAGUe)N^Ar4@qu!XmHW|%oD>~3gb1e;|"
    b"maD#7T=k56JL=8RZ3qEvqvK^0{LC$At<w&1qj!kb0qRCu6;;5K_$^@IvY3yO!^;V@WSj#mIXZ~57O%(M(MW`Pd=E;6d?-b#GY3s#*0Gn}V~RT("
    b"V$}7opwm}=hTfS{Ia^PCnUueUoI=WAI<Rr4No{`QY%bDa)8=xsCh4@;CWIu!*DShIA1|_S_8YZ4peCAiYx=kPF-+O-r|o(?6d8R7(~)S2glL(2"
    b"eCiem8z@}1#B7HHogcM=J(2cFyS#hUY)7|sS)p{Wh``lF5!}0B0}Fi4O(xXTQonN&nT6EIri90?44bCpeCB~aR_$gSvp=I!tTp!N{D4kMQTCoZ"
    b"_T9Zgvb(>U5e7TNbcd`-6SFp*JZeE6^6#Suy*b?NO=98!3k{Gah(h;=N3wj-#s1eIc)-xU4v6Oi!cVbH8NyymwT85ka^L)v(aY7qpm*L{595YC"
    b"^4pl*JxfC3VAUzIMQ(nHS5K=|%RIF*i)<938cS5#^45g6B>IP__$cS0QUUz3dgIgH)@#;4leafl_pmxf0O+-bzh3k}5;PrHQq9qp!0j$~ZS77A"
    b"Z;Yqb2AzcXnQ1HoHr$EIV|K7ndw?%B?o)rAs!q`t@3{$@2(k9bWYFLCnPj!Aq>T*cgju3rTc8Z5ex;W@vjfVivnV}6`(uygAywf;Hg}IyUz2YZ"
    b"3zh>UvFB|#NVT;Xq8@MEXlYE0#Dl#{)Ulf|jcPqNj40WD6j*!w_aS9XLs>J^-cX=-80FDf$$GM0sx0NM!n?j#Z&e~SX*N;Q0iY^{&%zkxW%S?d"
    b"4C;R}JCVA%?oVqFh?3_&xs5iE%1G;p)Ar0}mjc>2<@41up<}y2jh{mQtabRgr@kKrs5b5RxXLQrJao7{cME;&b9dE>w4&M89pXmsnib<7HMS#*"
    b"P(HOtp~f@1>Hv+Hnew(;mt0Dr2_QtXt47lfuw^6@29AM$oMRN>?VCP(mWkuDT~{*rV%=rBj6bs2)0X$B+NaE*+AjXf!<V7e3w`ZzUL8tz)t>FO"
    b"?^OgE%u2P{h_O0O7%cW-Cs5DTLu&4xNkx?`g?=X5blRR-5dRpib^c}DKlJvV$~TdE?(R#PFh#$K113CH2=!<zX}r~(12f#+$Og=}dP!wbfC>m*"
    b"j7iLxQ1)Tk0q`mbFk8c@f>eP=?P)4P6P>A%Ym8nykzS5uk4oS8ATY5kM!NS@Iv~Jy%$4%Llymwb{icqZH@Ky0l-=9YrD1~UxxPCGqYXWb=C-+H"
    b"z=m)0wxl@sYR$*>qC2%&vmHqB7-iT}U-gGlrlSj1MI4k_)}n6fU#rArKyu!j{y>?j{38TzFH5J=G_6M+ew7bFATANw=AF3VSG`cy*6mwZs`k6o"
    b"3qUv5tced;^%_^kt17l@JAk$MK#5q_?OFjCYgGlBK56HOP+JkrtUAG)H2!p|(^)m-Qx#4{*a)v#EpRrCjSgD6z8&*Xc}Hi1X&*hE<lDw4P}1ZZ"
    b"2#aCewJ)!^T=AZ=Qe+pJ5X<&9v!q0RqLUmdLtF5xA8IFwy>;u&_x-P@JIj$INs=IX6~90NwlDX;Slc6sYG6KQrm8X{+|5*FVJ7A+<KTN;=IZ&A"
    b"%$e}_d%PMb31eZna<3Di=L@%WoeLPQ=`0;sj1oq(@izJ(0cdaz<`%P2jc_W#_ZgJXudX>!T*MW6GjP%?(VYc8ri{M80*0E$O?6f8p5=21?wVFj"
    b"t6GdtS;xyr>%NEnij4rN4)4yI#G$8x{JvQFD%Q_^pCCv<%j-yMpU^SY<pKtk-eXwWMtm{{42rYj;Ef{Cd?G&y^T_uWJ*9kKyuX6uU97<#N31>J"
    b"2!HcQ!|MH<7$%98*92?RkHnE6HlEyx@5bW$T$EcXeeK1bUpBRq=S>s|DO(TK?Qs=nrX#ecCbUIF!&Y7bpvq`aD2daf4Gno$CrHsLnMK*Nq;1`j"
    b"*oz38g|UH~$j-j`W$r~b!*@{LMHYzCqI@?{Vz-qvu(~{a<d+;eQp_!<YCm*oMhH=)mOvn{kNr>_$T+9ReL|fiTsCQX5?E%Ixs%gq7@t%rv1AwW"
    b"qZEbY3HtDv<#~+M?Sy<+88620WX{JjG8QZP(%rw`{=2Fnv^DjWwBAERgb211e5e*M62B&Uq%O8?*)<8JSWSE7_@3evORd95MTI*R2>tg0V1<rY"
    b"-jN}d?kZN{m<gtt2g^253Ydn5;<ci6M;VE$aZ6NSid}JxmT<P2r%M?*TeXpKSb&d+N7Z)d2HF1(|J)F-N9Jt*!~5#jJH}8==5-eyfBo+0fLBwn"
    b"yM;d900LyXZW&9$EbhPb9<O3nl6O>Hst;L7$DiKa=$C3vK#@{g`Lr~j2dX?xmcm8;MQKIxuU%vDA=fLcvO=8(o+MaKBsGVRHrTv5ugm}YFYQ1D"
    b"JvqjI;lr-PZr}eGZqWqSJbO&qGM~4niQ_ud3pj?S^4}d~VShL8)v3GB)Xz04n~$<6^DH(&Uf4R`Nr963wmp+J=Ugr-z+`a~syfu3;zwAP-vkWs"
    b"2f6Rx%9IfUxMf9jdWn-hTf^T4$2TCBC$3;uj=4F~+j@S_b!M(V)-86PtueJFVH=)EfM-PhP;x8K^nu%*>#2Oe!6^PZLPdVn3P_*|vTu}^h>Z}%"
    b"F!lw{@bISDQFVNO>6Jc%I%J)0fs^O!U95kgRgS%k>is`{B#jTbSGMdhipnOayEVmpMd?5F*msO<1v6-z6F7#BR}MIJ9o0V{$(pk|HdhNAcGRa>"
    b"l&h>M;ecnp;WxlRWbPJ*hG}Yzp9(bI!1p-5!xy}gM#8YsnBI4SsVmxqt(4VU_&+43H>C=1hu_+wC9f*}*r7Ztn$ECP8F9w>L6=_|QqpBmEtsv9"
    b"`7Br`fXmtGvq!R&pCxwELK`{Dmk<y1dHxbG-=@K&e6?065h^NvMj0nR$WWhXQ^#{+gJ0gU%7W1Jtcq9qkY~b5#S@okFn5$+J4q9~0Hnr<TAq^1"
    b"NdF_~6o<E783sx1%_C!4t(gkFT)FDrK-0|Poa!>kw$V8|wrL&OaxxkhwMP}biZDOSlzx5}FEf2u21F8$iD^xc)1F}|d>pSO<R8+|nl$9!L<-k^"
    b">3G98U=E!jYA0igcgn~s^b|3dFo<>7zFLCs@RMa@VV()rHYvVX+J(z*(^q^X9w~{F?AOQZ=pr|8VXIC?6=|tx`DMeZS7f&3ix?cfA>U>BWL#2V"
    b"i#%8JfGzlg)hdX4rb%nEL)p2sK{+G6pC}+EcTj`;nyiG_<Vz%`mRo>J6KH4z61@2|tv)9><cb`27U9hrP={;lQRiblYOfyNI_cOIw}>nu=cbkO"
    b"g52Yunw>=Ke=1`{$YNQUcwP#eGZB}T7$4EY_>{3x>NAECBi3F3g#m&Sy611j_XxyeOc7T|5{-!)>h}?HmyYY0^qi$3o;Vdaau(zW;X<4_L-Y^m"
    b"pu^j`)7M-9yNdTnxS4+un@9h@mhx^EXj_FVO1EQ-B1y<_{rbKA5WZ!0&)uS~h1KlA-wp=^rN!Mug>35c9b-aRN&3aMPB@(Psor^QnQ(<Hr+usw"
    b"=HAm9=*|XGeYQt1)~=@A0?%?<8^h&Z(17?4=7%ZpFsIeAWb87u_N?pmy3fgl+3Wrh&M{Q2>GOWi=yB1ao;Cz)trt6>BXS=h7gPIpDVZ7|9n1op"
    b"BZmw0N&Q?bE@$8!@Y~b5gs<JN>=7BQlp@<oZi<5CWN`GqQ~>ZVM&`9rdUVlbQWeO6t5yXyG))o@W5EbM{p*y<xz`hVMWj+?RSLqMWZcWZZRZI!"
    b"smWy3xWd*`$^DW^Z?S)4=hJT8quUXxV^UoWTTN_wOn!hS(8Hf-?lQsMN^UKY<Y-0OVE8JG!5pmgRujpahOT%KUt$7!yLhkD_u_313DTd^XUf>Q"
    b"tTnx57$G7Mp2~107X>YV?P~!QXdK_U*%)2-o+y<g-!Jq2$wF^Z8D(cfF;Zft9Q#ir53Ye*wY7Sjm90rK3pv_m%?-yTkp|9ZT!rnKmvrMcDj1U1"
    b"2V0yq!@K!P0&yRyp7v7Lq7PF^9;3x|5))#P>mSFw(+CUS&6<wghnEVH%bgV&*R&I{oFFX*2Z_^K-FE(gb)EkhAJuwQk3+;2C3N#XVuBH~tS!gE"
    b"Tocr8&ogp<Ux}qn#4YPhy}G*9jK5Se))Z1Dy2h<U+08VrZsV9EA8*NS*O2X@$)j!G2e#zK)MlP_<7VKF+PjbmQa*EHod-!yOp-XC=KT(769}kW"
    b"WdwN$A%h;0zih8F5LgkWz%f+%oYmxeO*VaX_qlGvC3lUrOt>d;R5a6*P13=k=)@6D(7x>B29{p%dqN|b<n+(B@J*^U)CW7QrCd4~5iE0;3;7VE"
    b"WR+0}K&bshA@DBZUr%Q*xgy(#pRV|BmfoXU;b_&eEVKHO#>$ktOy&kN-0AqsG+QnKNFZRS)21X91BhmueLbKrPfXr(sMMP_XkmqH<6*%17$vig"
    b"`fks!UU0-2yl-UQyI+USN7pXc(oI*}a72=hmilzNCzLXnxPb-A;CeZ<YvG?DRR9K#3;ZiH#L#hX_7ozg-&0$jIPY!aU=GJVo6WA#lM%Py-di1<"
    b"(rs|M*<(rlB@m&ySZstOY)`?@zz2@~M7LlJHPCGJ<`EusZNQ!5{GY`g%-EfYm)L^jOGrux+6B%aT-h#AlVPs6Fmjx>on*_K5S+AVsqZG>$9@K*"
    b";dU@BS%Hn-%s~`UHcl^)OmfoS84PJZ&(YiN>|3o=t?jPFI}HyN8c2|O7oYu8vNSh^z&BI;-n#x?<;|J(JwoInx5URVvfC1JNWz_74-b_$|5ygT"
    b"d^xC*1m4NYh5P${#2)6O3ey{u9RyD>f$g3IrWhnrBL4R9JlD8w6#eAnOW6v$#K7eHS9Wa|`Hvcug=&o@T^iLf`kC==3MAYb0B_@WRe&7jyq0&i"
    b"y7RY*pmm3<S_JQgF*QH7UOR`*=l%f1?b6AMLW)BH@t4(OwDTHneAkXy+m%+}pUWWzy%X-2RO4wV09L66G_B>`_P5HFEW^FDE{yG?OoSjQy(3v&"
    b"T+e5rU8`X0=Zyoojy{D(btzH^O@;s7)Q8>ljyl5wu$Qj4U2JzV-8s|8n^L8g*45d}U8Q;eM=V7`v_hRAB}fc&+v`d~Zg@Ml2%q*C3JOVi4c*Lh"
    b"OvN-kgaBoF{j2FBLN5wL(YQaQrtB#L`4I?U`7QWJQmi1}rP1Of2!rp|eJetaNfu?))~EpmXsih@b)sR>e1aw7U}HM}1VCyY(t0_mTV}Ih^_Maq"
    b"dAW4g>9Bw-%M1A)T7~&(D9M2EeJo0T`t{CA#sBk8tGNHYz0E<h_3)p$=eUu!VCHxZ6OOYRNu8N?-(28#$e%kG6tvS-t||#6H@^Opn|<l($WN-P"
    b"OJZ*H^uG6h6~fXQz>ThOY2>}N`-3;3(K%W0+Ay$~l%T*tRc>V&Sms7seo0@B?Nj_jq@3b*uELc3IK|Id+E6`$+0t8HOki>~-YzPmkO;R1kNk*p"
    b"<8n@0YhINRTZv>Igd%OW=r0xj>m6#DObVDl482bO34QDX&lN||WbmCX<tl@_-5{F_Dq&&f^-zWg_W-87j9bBtCSA(xI4nT!qD)6lnqd>JPZEhg"
    b"Z5@^ibTvfk(&F6}WVrac@!st2pbzcO4D?$HBTqXRyvN6yzLg!Y$#iJy(h`YCj!^u~-8GXAws?iK&77b%+75S4+2ZaN-+MU(V;Oml02TMxIF|H#"
    b"M+O|I7~9y(1@8}}dNltPsksDyH1O_ou)l1b@zU9!vHc&RcfTjeeTptV1-Cun*AWxa>+jX1s0e<UP1E89x{3PL39h^ctI`Qr=9NEU&Tz)mTgmoC"
    b"f0}f<=h;Lp-9-s^v^gCOYOOjDtJL$1gujLcsbhTr@~-P+$qS_#nLZiYdxC&5S9h>EP)R9th1L*T<%UMEB41Rb3;f90t9e1u_}-PqI2Qlz7k}t_"
    b"+WHEmBfRQqPIB;$HRfO5%%-{NV==f$4zGKXKGsmZ=pJ^*JdOo1WFjg~-JGq#dEY0u2JX!fFgB0P)$K+XV`ch=jpp)RL(=$0x8SXGDr~LcssA03"
    b"c(2zAD2=&7omwz3al;o{+q{B)e>&n6fJ+&k562>T(=(D^y39A%G?_?}u^@&=xgLvB&~aX3$~m1WMMwT!lP)O+besRh>Rm<pkYktMXfrX&D-Fw%"
    b")UC$K*h7~(ZhteqcYJ__8XtL91*k0X->rW~GPjmYSw%0_kll7LSc2^mmD-8O+uMqis^;L1_6b0T0py!i+b!hGP0{|HSH_~c#OsOnr0@#-X&#|u"
    b"6?ks#d#}kqysABfcQhq&jg0b9t&CxGeaGb8>FLv?80=V0f-67aP&xE~NDbClX5YUXcjZvg+TQrlxxXNiw8vQwGiI`ecj!4N`iKpp-e#$uDvyXI"
    b"QgdbbKsv}jAgCB@Lm(sQDi!vzWtJ00zv-Y3q@N|I{*qJ!1^CHd4AF6L4+Z>{u@cE#pY%7Q8QAtE>W)Z-a(<3orhNPLH>yNo+@&fT0uc$Xx~53!"
    b"(EO9J2?clM)F@QgkTc<Dq`iud<md7gsOPOre~~AOG^}MOXh&>9qM<iqUVBOndf4;K(74^8m5!&3Jar}7SH)pRH4V!zMhC05DTqxb^rs}Pwl7OD"
    b"bO#pLBsV;Nd5v4S$BIp#Ysw(Ms~MAa$svTw>+D?uF<1NAFbiQLOe`(pXaH$?{A(_#<LX8J0hlMvH;FwGWqe1%UL#=Ymc@P<8M$!_X)$D&i;1e3"
    b"d!NL#JLFb{fg~O8tmvP9B(2Im>==~~-qv4);8Co~HLsCs*%9)U_Rj6}i~)shlaHkTH>I(ZxH}2F*bL3@O=NS2bjN_$<HftgCtgWEVQ#%onsEcc"
    b"zXa^IHgv*ok$(1!?!}u=KHa%V`BSo1bpi3Cf48>Ml7u?q*6`iG;0{aD@J1bRVt6`ce9nJo^ls7W$H=vSC+GKCbEPpX6cosjRTj^)R%mU#tWc+g"
    b"J(CDKoz@@+Zypsz&ebRajnX8N`wwJmByp{2eimodFFqsSBvl_1UN1;XFedtaI?uC;@w<*E6KgFQ=v4%E8nZ=WbvOYG;F3;Q$R~C8cRGMlevRN)"
    b"b+%ghHB%>&Vg3U(K8I^k$@9E*3~L$5jLPQ5>sX5l{ZLmmD{wbsYzXzsk+=irG_dK1pol4-GB9Zu-}g*|@F4%>J87}*-GA41ZdaLSmy1^RrE!tD"
    b"0tlnmKB*FIt~}p8=Q8=NWpkX3PRTo2l3}JQ_eaJ=_Dd6SmC+ST42<z@(H0D|bR#c#9fF3V7|r7k2bG`%MSGhF70g*O3FE-6e1=#`@CC4L|E{-?"
    b"G|m*;A6#(r50Z_&1?hSPzwkQgziC8}>=>@MmWb?=yTvbe9ty{idlWbY<rS~GcrI2q`(FMkt7FR?*8;<yB`Vk+yXl$pEhya}GOxtZsbwuU-tY=<"
    b"c@VLOc0Ty;4>^%}PHU0TY?B&#Sw{Qi#FKGZICnNhfb$1OEa1mcgz<9bpEHU^Z7Ke=IXHt0>c-Wa0!^^RMZj(bN_!wouDovM2k*?`?pk1qR8NgU"
    b"A*jR|73WBPYlC9cpqRE3S;mSko}_45I3wn=VRLQhh*DZ}Oa>BkePHMpfIutl<8++A-QT9}6&&RSN_4!RKf&?|fKV1o6EOo(YThLYG3dAK#U<pj"
    b"rO^H}y1d)sflg3oUkZa&dk0+&F<M~7Ro<BjF88neAinrW#IO7KnRdQOnWOlUD)%o@fy^$OsPW``8ARQEH~jBKE2vF<XUIgbbQj56lzqqprvZKN"
    b"#rX7Nj0qIKW|aJQYFq6DFk^qZIjeJ+%O&;LMydIVEQ#2z6Y(Y&*R~pYm`Q1uwdApgui}GEgm|({LUqJd-hi5vgKA*Q#92BqMTHSPW3z{vYSl~4"
    b"utSZn#Yz4%lu&4vNW9CgJPR)5ftvY^P+#BgR#bc<5Bim<z5Fefd9-YXT3ZSuPkrkuNzD&*oY?`brhWj(Ju*?8-rpbE*Q-z`w?54u4Z>Ivn<f{{"
    b"hKP`q$?onbx5Q+~yod*}fYMEWD@tye!kC~~OPbn|bTs9+SEJbY?Jeiyuxe<%$d>J*eMi{E8s0!~OA_PCxQYQSi`Oo8pWGQvcvTTxMWC6xzVrJw"
    b"m)Zo{!91Ea0jgYU@_k9Ys$;~t72863M@-a}zZD(x6wFXMo626nK3XPsAgCiL(=o2|bgn^3?mwn>Jffq#(RccTJyz$RuKb=LwKM6}_kCM%66Ccf"
    b"C5Tjz-Gw%4c0wFbK%aKtDd!lBPnx2A*ddHQHoh}|pmYq>EcA-le_|BgRAdI%$H0Yl_BPAjb=;~E0!_oW^cuY9rIJF_tP@#+>(<QK2>G|CTFaLC"
    b"CoymeM%zOQABD&>n{m?)(}vV+shbLGPV}Bub&pzZ8}vLQFgh2d^V57=dvs(Ydkm$ypw=+G_TL9fqur58EliC-Y(S3vnx@=tl?ZwO$4{Y_#mar3"
    b"=9{$s&KDe7=vhNi)XbC?MQVF@vK3UJSudKY0x?AQU5VbOh*V3i!R(<F_ToQT&e{t*roeVB<-vuPy9&x71k_5-_)Gs&1i@>vJmMX1qy|BKM2#d7"
    b"j`-f>UcnmhKm6wv#$cGld|AX6`v}K9_(z(eCJNcQzL)&2LN%PiY=37GDHxF&UoY^EfQ1s__2Qb!waU{CwO=NO)y<mc;r<da61%XX$%cCk-DHb?"
    b"r_-iE^b$U0HhI$Bo%ELz%^{1?3eC53*lLI?Ni$XeZFn*AsU{nHvCz-BCGK#JLZEMd77eY5ohd|%N)rRCH-d%<v45IH#=LrqKxx22`>`=?8xyhi"
    b"i8pZYeuo*@_{El~gqC3`X)&mEF)8#M3ZmIQ6Eb_893SmJ_an;Z67fcju@t9v#w^V_69dLtU!6gL>u;cGK1aG|;g{lgnRQyBVQCnj0sy20@)tr8"
    b"b-$>8z~xfx^ro4C7LOXb0#Z*GZDXs4-b&0X2F6}CeI0SvQQQpXiOqvSKh9($@l&*s^$a85Gv(KjCtQ}F2Fxr_E!@^hhkd29_ThTO?hG{c#UADB"
    b"iO$$M;0!h{%>Yykv(-e;5UMxMikMTs^p4p{##pgA*^KLceS>#&M8EGpr6O003yF*7EEw)oj1-yY!QN|hIWq%qpnX}TP5du`7l7)0l!BY56I<0T"
    b"R6i$KTcxfp9UDl|DQ$H9{J;%58&#BT)4>))x8zUR%bmc{x?{e(dkNMOEp6dG6mnQ7VjJ_Kv)&MV80s0-(q60uH>v0IQaOvw(!}vK+W0qZ{V4r>"
    b"6BwPz?SX)~I0bNd{u06-wSL0jO9x_u1k=Du^0NLyjG-tmlMh#027a^+Qr1#!Nz?ti`>+MWg?VgQuoQ||3l`T5G=(NOY4;0qSDr`VuXY`3g*?P2"
    b"Cp~?xKP~N1W}V><G6FMO+of$8cAa8FaLkrHKL87d&V=@*(WbcyLU4CAGL#p2Nh<gqX|0WlR4{RY?H{E!QB_U}qEI>NOgrsT4Ax4I^(HtxzptC@"
    b"tN^~OTLqVMsuMW>47HWAeB_UrltD_vX+z%t#ulPiPP!+NCMkXX>wkhzjO@SLex38e<SND2o@o^A<Sa7ei9l#(OfJCKNSBFtk4f?dbms<<)9WBG"
    b"9cy&-pgGMlE9-k7_c{dtF(x8%luG(#wOmROP%{g01B5f%*gL?wF#K<|_1$TK)}E7B^0e*iPo+*&x9(F^?t!?r+%5%dzfn?_2}CwCBa0Adw<RTJ"
    b"w@l;c5Hx?^hp<^72cel0Ab?Hj6?>s-T#~Xd!Z4~ot|F~TI_|R^IdB%rsjhZF9on8ic)a!Qk%5lr`^b+rT{`*$RgMRj6qDL7ftOi{+Y%th4Hwu!"
    b"#lbB5l;i+?vIbdh`(cV|Pc2?(zvoa|iUA-LIg;Lb*P2S$h`r^p+CUNZ^E41M-a+1uu-BDK>b|~dZe(qhFvwK8$|R?|rRz^YwWwRa-$YaFw}Ic="
    b"(krj1HSYwlMaU!Ywb8ZDGRat@i^gvT{-Uje9i8Nd-bl$cCmd7ahmvS`P56gj?eKrP?2=e6YL;gpGuOn`CL1~<kkAxSytxQ%lFR!(M(@%%-k`zn"
    b"A)wV_?~R1C1nDG^!O`6bFL*3TQl6}6;}QbN{Ox(vQc^ym>z23J*1i00TZ|C-0(28<n$s|D2v(&%&SBY{vZcLG;d``<5`!kH8t&pc?<vmPVI7m_"
    b"`IJ|;C?PG(mRNr4pFs17<a4HoE4XjD{!%PzwoHpbHtjf&*(fpyn2+zjv8=^}gS%o|6-3{%V$UY}1ght4)r;#4xiJ@;KFee^s3dtS;`I;Hpmhs0"
    b"=gx4h0U=vI*Ia$CcXmiRa_<p*+5YEfWpH%L-4YvqAtm`ZwnB$&4HW=-n){iEFXIW{+?fi^cHDQi1x}*mzbBpVD<er4!e@~(12Yl@Aj7-?V_1f5"
    b"#3jc;m|U`n&I0d?F1C`<=N^W@K+#N>XX@o6m3zGBGt<nt(w2t&u26J-m>jnF>Kg^R=}vBr02org)6P6HUR0vR8F1KUEKIXg#)IAuh}~$Boh%`Z"
    b"sk0I38x|IOORwQ8S-Abi@w+a6r@0S%Esz@!k)6a-%j(9L!)6pJaPL$&8|6_}UvplUT>iH>eM?t!IY4fx-$KjqI@1>^4Vvh?%$=M+BRw3iqUlTy"
    b"u)nUlu$)-mi^E=X{mSs$vVPQ`l^3g8e+$@Ec6|S&ge(j74SrpdguQORZ1LtEnB=<4Nw4oV4|aghnAG6Ms##XZK5-Xu#nc3M;UxRg{K&0=Z9;la"
    b"uc}uf+tu@@vraxHfB<4;Z4T+)xwfIpif3S(H!)f&&uv?Pn!6frJ_hO?4no!mO2#sze-yV*2sO3elLd7G68ac6$*-k1zDYW$fxfry1RMd<!Yl1W"
    b"PcP|+t6X5#vCJ6*=E6yG7HBdXYyL$xxjj}W(OF`$eWLPS3vl?b(c|Bt*UpYUq&UYnBj1c^p3v=suSIfW=7Juercw+MTlP@{ZXD@mX`u}z`GprA"
    b"!Q+~|K2~R&+*RZBmOX>CXIM2uA=arj{RXd==7tUXsLSqAZtRnxZDbDa9nZ!spye)hK~$@_j3XN)wsK|v8gHA|kjRJFjVrVP^(*@Jo!x96Ex80&"
    b"VmjRHUeIlifvM54MxrcQ+ur2Q57*6S8bhujr_jpA&cZ#42Wd>nw6ujf-n!5f80I0*K4*4hjH?akzazhjL8A}EK98^l%K$Q-zFyDlYO>jDg+>Rq"
    b"jMP_(gM-QHUDA(dUG&N?VMnX-rv<)U6{?^%njmYLf~DlXfA%a!n6-B82k&Hy&kTgF8qJ0ZUqKB`8IJR7sm2c)8)%D0przBRp5rQ&G)UKdx(iK#"
    b"QnoBj-WdMQF0m4)tP0wl(+`}DT9!#o$4GV~JB59a-}j=Pv@Rs^D0^vb&ZW7hwtZitC6Sb{`WS!)FF|9N%p&P;SLw#qOYi-MpEU>6DKtHB^}HcI"
    b"$^;Q&GIZS&h=bYN{2C9yR3?Ad6%w(ys~xMMRA!_3r;#S7I&!%C%x$I<E?2-b#TeFOZ6B1>_!<(ed&Fie#8!~%pceMy6oOW$X#dpwvSR`ZvpL^@"
    b"EZ<MkO(3UgiL-7t9eMUBBb%P-t60f4$vDjt{}qpJ&Lse`4ZRuTF(gk6J|QUbj%ZoZ;OO>fZMYS>uS#$UxD@~~*vnH@X;f{lfCA{-ErZdDtb~m_"
    b"6@~HSudt@%IlY(&0z6XA!rmX*nTDuT0}@)G&zx5%ENY5W0)c<J`HX-{<+1w~^=X2(+Q3;8x3{AmeELc-(64NZfAIPfO6vX(w#^jfL+nWrih0De"
    b"oo}V-HO93mRG5S%zsF1;mVAg7A?o2LTP;lR_Z(Y0u%&ajefO?Qg4G!JHo)MTYf0%yDi+Zei&W~h&IxzYslltd5Wutp3ouTllx~CER2oCLWteMe"
    b"0E3m4se2ciR^pmf)pF(){yJ`%a$7K=bvDq1IVo#cQnRbs>J%~y4nn$unWI^-(_yuszOe>`C4E9EAh%Fg;|1=G{HTlAx8)<2RxBf(xwwHFY?fz<"
    b"4A0-PhU7G0X9<u3mPKa|wIiU)wv?vwA8Vt6q~*UqAt$qo$>u^W+}P!Nco_oB-EgCkmHKsk_*Q<Wctosnqww-(`xadqPbVyiFmc~k5hU4P?6;S="
    b"2vLp~g<yW5J1gljtir>2>f!MCQe`BE@+B-xj!?%7AH1jTZvB1yop?{Oe{#50(elVSacvwEQ`F<C@fNa8iJ^N~8vmd%ds_L*x70oqI~&to7uC%3"
    b"<mk4f_&NX;Tp97JDI#N|0MBwMPo`N^=YI;ztK?slZt6;-nf8tV3`-)*EDlc@N+e`gDkZ526{}i8CO7qA<ApFS4nJO>w=V6h#iO#^&4N<E_>Q&v"
    b"@F$v_wexc=69;m?n|W!c)*+$X$c3rMpvCtxF!+Ehb{fzg-R%|<HyHMFm+~#zUG1gn<>p14p_x`Mn12+%VLG*wjSNRtm7|Bnw{Fd91ns1)S?SR>"
    b"AtV6s5;t%nGysfU8+V>jDAe9ry21vZR~_rW#(@<zfI(MAC2fuJQ_j?N6yI9)JSj6=R@u)Le#?*-46p9k!b=U*4vyj^l>mH}98@~_sug~ga(R=e"
    b"-X$@5-{=^4NeOd{ef0rI(6XXBO~v`~nCcKa0INN~Hls!7DC0sds}C;(`PZlLP&cnr!LN-=2xv^qv0Ic{X<anOQW;B{`FGE@=xJYZqX^qIK?KbG"
    b"D%(;sq&L={6j+G1Bu0-)KmV4pm4X!?>lcH7o6DF#9Yaa2JyP}iV41=043i*Rmy{_HIw%pF$Qrwqb@>;Vu|}%wmA~q{7lQ|+3i|*|Ii>^dqr>;w"
    b"z-gl_;xE1u?8t;E*TMpn#gNhqC!WxsGsuzeym?#1$0dI<^tasc#)@yCymxB}#WQ>|Wg&nOhyKRmrcc+fD3Y%2m}Id$JN`T-racR#W#pa+v3MKp"
    b"BM131@-t)oZ5?5z)AK5})iL3)64mXA$_s+o+<9odd_}_6c>*K6<p4U>9J*{k4cu+4J$DO-rTz>;<NE_(8_uBUIbhHP-!VCFnMncuh5jzT`;AFX"
    b"_4*7$L_Ca*99$_~<2~~I#%9LWS>KC*!qc*IN^XJsapgd{gYCT<<kn>STw+==H_C7(9yP}`&9O1z;(sm2H*w>Q@`2g;3|ZL0^WXfJVYzKbseJ|n"
    b"1xC~2+MQ+KH2aY2%(H(fJw3ykTIm}*<-NlPeqe1a)p%=bDJY#%c-flHjyUD5+hvy2D2{=7W<JGR?c^YD3XW!N_Jcy9f$uU8TdGuGnixNYp)(t}"
    b"|L#eB^<5+gytg4vAGseU5zgc5@SZ11iUn0k=!WP3M8JDvN7Ggv>ubtVEx{k1Iw*(Zf96Cs<M%HbbPqJ>CV)(`u|EoOr@MUbDsorQD~9t;k8l%@"
    b"IFAn!e`D5lShoV9Lmy6XoCHV1()f;S;Ctm$>FSGys}y&p47<M58KIDG>qOlRLcizw(?2h1&lz!kAbD4lioQ{mj3DtX6=Xw~veD@0&;%!FdWj6>"
    b"D!b2Ux$lT6a6?;}0NwvWmk@ni#I`11cf3luJtpMzLOIe^k(_*#m^SG$mL^&%_Ny}b9^|frWX(<c9ReO9h3%SGW^H!nlzgr5?jmt41k=#ajut#b"
    b"8_)tuALSYMa;Rr5PCbJ#mg7_+2N6JM2cJ~HP+57hHeJ0MmG7;c5f21h>E#J<gp2Olx<Eum>;`>LemlJ2Hw(>@zuZw}@)xn(sclI`a(R%5JOkOF"
    b"@i95z+;Mlsgq9AF4JQy?I$|{%?+NJDX`{8}aELIS<mPRUMg>Am{$w`j7~cXo47J9?<}cnShV;pBN)AXetc~fhlc2K?`no?@a@&2(J#%M@F`e{%"
    b"TIj!HD90u&VruQD#jOp3^!$lCulBxIMgI}|e}87ppsYh99ic|hf&dTh5WD`xN{QqUz7Speyw8abT}XnAUFynpp<4ERUaXAq7B_3=Sl}3;SRA)L"
    b"8M7FHAxo+rtDJYD(MVs3RonAJlGz(vBgWfOmDbHo%<i?M*0XtaoZbDm=NNMx`9#VA#_z#M9>;u7-Tv61cB6jCH_YDKXYdq$AUo%oX-jr-MR%BH"
    b"+h9kJ^kOr~t+}QvWIN9hr8#dX#*dM6+qssLqMi?8%6x82gJgi26EI;!!pww&E?C?8rXDxGbLFN)it;nKxHe_M#d$@}269Ro=sl4b=O6Uu%pH|R"
    b"dZ^=hM42$+qOF8;lDxU@8X{S%d?o!5k`u@FHwLC}==@VdpJEJ_3Y|Y%dzG<pox~L1r%BwsltYpC5m{*~GgFhOT-OZ{&)KeNjzZlT#K#=;sk=zG"
    b"_EnBsl{GBu$oa2=F(~vQK>JN>uS%LYE3b76Rwr+aa;ne@XW2x2z&Q$j!arpJnW#B5b?uYgWtd@__RiKf!)UBCIu(n_VBaw8OX|R<>E1pel`V%="
    b"hu<rrJUS|=C@;@H4s@|r&M~Qwh>|b1P1+!yGL_?P9cC4O<mx#axKHiWE}vU`F$FXk?ko0**`$1}*ej^hNG(=?uSFT~Y_o?9cWXB4ezz4XImNBQ"
    b"qH-*i?jTWwxXZvaJPwv`Ja|e^g^+nPdmm*r;$o7=%MM66YP1JrP0Bd;-uL~P{WuhsGdEMTeekBAfK`q4+6<V|;ro_gCrf}QJ|O`(s$*b{5n1}g"
    b"{uR{>Nl)w7-1$(PX{q0)8{=AnP%>pL2lXhHEm;WVf$}=X1GV@=&#4OgXE28Kf?Y*{Z-HPzeGlWdJV-#k#1mVE1M>?wc{DoPi1W&F*0+{b-G6HP"
    b"IAC%u#>uKfW@6?Lc2q|<feeV!^fg(xB25`Q#!v`DcJYTGn+<4H(&~{5^=K^I#n~6!Xu*!s`?dao1|+jvQzdr0+UZIz1~f8~<l3~awQF!LvGGVD"
    b"^NL#|QAqz~GLzQ(gcFgOy(P_Y)p#HY5AEYvaCa-vrz`RYIwp@qJMJ(n!gHUjo~nED@ZTXpcdv1_`ZB0AP=7i=@%-%t?~;=F<q9F1YnWj9*X9JZ"
    b"`4~LAX{QN>(aY-sn99%2^9<ToSg6&q57++C4~qp)pV28vpSDf0eOn8-<c7~FbCk87E15*yn`Wpt0Zc7y^+<&+6O+GH0<qTj@vs^~mPBQ3_*(Pg"
    b"0cP4)M7S?Bco7--XTI+7{29ubr{|ujvebJejinW{SRmYR9OrWRZk6;-n+d&Kd(b0FDjnY*OY{j0tn6Wdcc?@wqlYKE-a8(S6!)cuB@>8os=#Xi"
    b"ZZPKdd?vnqQ?k<m<x7CAC2#mHn72$`@)g?0L@J;P=hz9CD4$%01YLPiTK}qg-e#X?$pAW;x9}-W>#%sS+%F9nq$oWlu<ey7Kbypf{sMzS3aBzx"
    b"ikJ+V-B$>xF3x}@t-REeoWj8<19p-~6@x+jfj7E^W7Pg*Vh$Q{nISHh&CjOZ?tGuky#1U5@n}ztC>qF}17>(cI^egP(z<VLEJB2e5@b?&%LsbB"
    b"(bSwkvbJuqY?clgpz2B7B62kQ+cI2v5t1P^CD~Jc{nR#kOD4+ZmUkrJYs84ryb&J`<4vLV`xcyyQL;&}&1Nx7oL~DO6QpPmw~cJUTrfQgvo;tv"
    b"+->VRzZcDJXJ9DZr8J;_=8Io#>pk*#6rg?c;Z~<uj`B4TKq?0G7<bO?@2sP#Ugo<q+INS{Lgf41Ii%+(q>ef4W)1##jj0mSAl^c0eM>z2zL0ZD"
    b"Wqm0o@mHzF7QD9t;yY8<ls)De=g&;z%_;Ck^IY0bQm1Ck)0nG3n0~H|gb%{=)@*tiwlpi*9s+JV#>9mZS9X066c%DsG;<#MT(Tg;u}GwD#*zg8"
    b"5<SeZOxG#s>yMV<_wgIIzJm336LbbTyt1BP^0+BkC~eeS0E%l8`Zc@kntS*RUNA!A%lc8eF&m=nZDoRBk2|qDX{0IO(XPt|YYmKYHw7cuU1E$`"
    b"$y3=Fp@AsLZFW)xE4;fikh{zP^eV#4`JI=zbVW6*u7%M_sT-2A1QDqb48tXcAWkTSxX~#x6lc<*_ifhr0G>~nS|^PnD@EM<OATnZbxp~Ml7<wV"
    b"bIO}qi}c1oHm<$~XfdqD{hibRZ0Wl?|B1!FX9H9<SN1#X9g4;uOTeXP@+}i?-OcX8*X0;CtUb>$SLLbT7`!H4kyNW0FBwU)<0^R8OAm0Nes|!3"
    b"E=2OA(m^Lu2H4J!l{D&KURZI6c~thqu+H?l1!JHyRq|%aWLc?9@EFX=I{%t2iW&BsD?#HV()jA6GWgV&`#J1*s3RoUY?C2SL_&9Gu^P^B9!Af@"
    b"cN74~I;2WSGj>^U0I3yi+e$w0#Tw^G9OJhRf=;&O2alLcCbVWx|6XAhFel)xb#KmUyxt->bzxfIh2X%vSH)w$r|3A#qA+Xla4m^_pY|oQ!hSu?"
    b"<8ogM+4R$!b2N7#H%00$MBL>!I!%3pfsu_Z1cWc?2##}1(F(qNb<q~0h{ZO=|EnByxxBE(!Uy<oH;w;N%#+V=i*=MRN#9802E}L*X%$tx1ual&"
    b"f#jaH1b%Ee7f0lx@{EZ*%PLy(JNQ`dtbt32{omk9NNBFP>b1xcJ)ggm&NlJ;_)v+?@T#VK?Fw+Tje>_WXSSL{WibA08D^<B+EY^{AH|1ErVzPi"
    b"k;=dkB$a$%kaA0V0T@08!ad+LN`<C2GN<0}4X@hGExX7aBbx$S(QG%Uex}xV6Rz$FIv2qjZWuMRPr3kJPagrU0leeRoY$QCdItHWB-hAI+6*4j"
    b"YrwG^E368|BVAhtf96vz@2x-{$vrfym#s7DglOW1pVpRdSjw-e1L}{2qtSG%JCUG-4Uk#MjC8)w`B&}svSrRdZ<%0@eGQ66>9NnKNBMo*rtnE-"
    b"*}^fSG7I(hudE1nZpnScsJRyWW_v)hv>W?f-f1{}APW920;S|^67H5k`N=6<!cvy8`D7}T@!_hA4nL;t_NeLBafyyJ)yBCAhModvHZDJDzDMx8"
    b"qoL<kboLRqEZjR`ErsV3@=~I!V51vMU`w_5MEQTUOctb5`;$0aIa~i>nAr>JbLuJ<HIOZRNhS*4qX=BE4W#xeFS*WSK0lMXJ$Qfbdxsqz4k;D!"
    b"$~o^oag3S9LwH*BE~&{rF~mB$dmr+od_#xoJBjxoKpwPp@F&Ev=Dik}j71k%Lr^aQi+p}edqrmwPBrBW(!(Ymn<NQ=)PkFac8u>qzvJ~E<7lN8"
    b"b}j!g2`+U8&GHqP$spuvQpsn|`d*nBZlw$VMALkBA&bkHD0U47buAXx(uwEBlYn4eS~|s=o$B=Rxj%_|qef?@MlUEQaUDt*K`)4Vdkdu+vK4`;"
    b"m=Na1<quhP+SAfOg#kjs!xjF%`8`)I6oh`9E31&;?|L`6k~xz+^EtBnkSYH>H8`xkxuw(Ubw8Y@NNWgaQ?ZUqdflTi`iMA4(R{UH9H^`?_N32^"
    b"qnL|4rs2K@Fx@i~n%5_WFpdY&zH7#L?2tpgvOYo(TUVIb+sz<@X9<RK?qed8)zo-_PRe=g#WJ|Q%9Xi8G@V5ml0Za>^Z)vl(&$TT_&R%EreNrc"
    b"W-cl9l><j1Op?gnvNg7;gzB&NV}z|s^%6f=1OL1+V`zB=_%H#g<6||G$eVuv%y5>_>!jCqh{mgPWy5jr?LN;c(ID;ZaUxR6&W1Dj=|(N`Q)(r5"
    b"lrDzO5l58J-f0@vJTGHoRZCRWoGU92+6?%^vK=E8;0(ioAqgxTn??Id{AkuB4&W$E$wn9M;7FwKow7%VZ$Yr@gqA(bYftEHrNdg+?(91aMeY<l"
    b"`B~3(@~8!7Z3HdHz-nYklssdp_Z@9HF=BCF?H0z?DGy`lO#BQ6euR~wSgb9d*j9Ud?pN!0mWp8ZZ~tKI`Xdli4I3%6-sLQi7gQFv(;e!idD(G<"
    b"0KXz1d%ssti)ta=DL54<%_|+p$7v_ET*Z8lo1Fotg6b~CkG&x&_rMQUeAhDO+`aGfO>;yPhU9Ud4SHN*K8S#cDk=NB$w=Tff&zBoYcrSxo;K)="
    b"hbA14#nN6#Nf2!+ZyqSZbmij6^-GafwHj*5RjBE<<20@K5vM(Q6G%&7G{ynTBmJEt*ej#*H0W6(-~Kb+C%-<LUbi<f8v9ODd0c{9s~WbyEjMt~"
    b"cWiZiSu?xi0S3MY(&wvQMC34mpQz8`u-9JsCkogzEKPsrF-8C0EZUbU9^tJrw)@pg8`W`$IB~a`)|iD5E8ne}B;lELJj2-LlKWm8n=mH;6HKxh"
    b"9zbXnlG}i`TS4y=NX>e&X1y9$x!|uWTYDK}X`<Hh9rVCUCiXPROBDa_b7eQ>M0=sp!h`XSt^NGrq^xUhC+$^={1Q^<_!>qJ*p_bGU2?v`=zrCe"
    b"=l=hIJi0DM)0CQydLy*ZW5pC5g){sT&}|9wOSQ6|JhTWCoEll8sw_ZR$wp5{#zQaR$-1Jw?hUK&rU?X>lMB=M-8O6!l>pDWg~$-{Mj4WMd#m$H"
    b"yS^38dj@l{kC(+;#AJR^-J^%180o;LYo<FpU33rN3=q+^tfD}QiGle6zGtNw_1ezid!;!{+^d|v*Vry(0ut}1fZEHY*I2Y=T~lpO16oqTU1sdR"
    b"q6?m8i(4lc@7ld>lc7r~ZlUNKW#yxV%cIW|JMI?>D{FZsLX#oaN<ix%Z3d|Jc9BGbc|iCQRDZ=;Nq~D7v3iGmk6Ko9GjcOxj=gTqhw9!Ln~Q7e"
    b"RO=H=_Yr;n7RTY%s_tzl{ftdiTjf*`XgEPoDQP@(T-w2MkuFIu)X@y9;3Ed^K0xLxR{-ITCGsx#uVQ#9G1R>H{@LMVfEXJZm8bfo)VqbnRX6ms"
    b"!Z+MIJ2e0$sKjjt{MuJJ>*TB$c}>|Q{qaUDrL>tTZ6yJCjx1eI6zj~NFmDcSB`^K7)%iK0*^>~m18I@XK0fD6eY&mh-n>imy~g*J8doJn?rM-E"
    b"w3~yHCCbN)Zc2^<t@CF3zJ|EeaPH7c0XUriOe8&Pr|{awihN!J$gOtOOi2<mBE0g2OB4NF!|c+X<F#Bx(wZ;ueiTV(RdFzBJ8a~La+R^180m8q"
    b"U#ZKF_L+dwW@5cO(7|f3bJl0r;^>l`Q$?k(N7J=`E{B3djzJPjBBdZ(;zkyR=qX=kTX>XdGGU!KfId)@JIzdndibYec_`T_7#nvptH$uUQMVY1"
    b"v>$9c9?CTs%F)2x(#L``L$gOJztFbLp~#T$8Z}2hCKbt`D9xLW9O#ua=*rzilfxAy@uI6hBpY!>9pCJUYV~9$HWhu|*^4s$;Iq^L#_Lwk+*wi}"
    b"KBc}K4NVA`jWD+O^kj78*!z5;?-KAPz70PTbG*?dpAZ_Fs<NRtIKws|K{;<6PJH0@4h@@&X*DodLzw<vE6OdgRL~}RMHPJFK_tj4v__<!0<plo"
    b"dMI%NzPjb!=BaRR@z)y^**z^}9uBagkncS0D)Mr<19{;gH*mjFQoDh5rkO4McD=zPDj{3dTX~4anBvFkfvnyvrV`lJqG9vbuGw4I-H@^52>;5&"
    b"GvJ%Q&Cb8PuR)uq4!px<;039MA<@4Rms2h7!7b@HDAUzcUcbA=(gG^u8}MUYlx+z^?l@hCXci`htDgUeOYi^oy}flzvMNcr{-%<961G^As^GRV"
    b"G&jvUEbjMugfZn(0eYu20t<E9WzrDV4IQf~=VEryIl(q{%)-&M3Tv6`g@V(}xe=<tD?zS~f?;ywF~37)c#7|3avF8Qx=X#2^UmJDWaNq2F(<wb"
    b"fGJ|q1JEC{VytPnY}*tvuKmJ7XdHzX*{k3qA`*xYF9YLuE+~D7w!Y?KS$+(?TMb^aL2fOKt)jS5T<{N0J@!$EUHKJnnMi94nh2gv?tI@&9u_tQ"
    b"bl=5+qP%nOo`scK<?N#d`l_6}-03x_nB#y^U{}~yXdXY@YMS5ooO!l3z!sc+ol0`8ur*lrCMxIPV)9tMxl-P(|9+Cal@U&vIF1_i64Cd}pwyH2"
    b"mp!uunC-){=h$7!VS%w@oIY}kQrq7Q56%tDH+7o)65sOPT)PjFT#WR@4X&YlTbTv4$xK*|=2w-N6L?x{zPms1oh~77u6?7r<C+U3c%QoH?cc--"
    b"RoNZ2O6E8Ud)iC;sPD|WjzDV#aa<+5Mj|BDvku$C8%eyrBb3QxcIbKyzrTQKw9H5=lJGE|rh5!@*PjZBxrRBibivD2#<Ukv9g_v?{?-8Be+eT5"
    b"{C9?3)xCL!sx$e5q1V-cbhW<mp}v!uXzyWo&f??$#G$b7a8;~U?13vo^ny1EDmB_cTiENqzziD_sbI!qr%)I?*7mlB*&zkbR{wAELe_+}U_Jk3"
    b"Reu)fy<kc7;H75$3BL&E+89l0lAgI>UNU?xeExyPWI-YZre|5Ug$uEd3Eu%}gj<0w*Zo-XAK=a-=Hc$|No2x9Dmw?-hgQQ*&*uoewWp6Tn<`w>"
    b"F|?6qQ7`UlOjE6fNVmKEjy1t|d6yvqj_!yxiZ5|pPf>>3mO{}A@%wR1uC7*<>AmV6*8*GDat^kHWP1=%^uH(ZpJ%eHE2$x>m$JO7=+ahL-DqGq"
    b"BG-~=Z3xd6c;CxnN+pz7vHMT<vFwH<v6h}1>ubW>mu}pBR{5;?aVD+`pM<|p?k4aG#@b&IXHWUf7eKs-7?$yt9(VZGKf7PMg2G*4HVoLG(x7Pq"
    b"98))~NOgVds@UOYfy&3<(xjEDr;jX|ynf59{e)c*H~#Y#mt3Vf`*)Hwr6~5it@Ozjc<n8={;<1`n##s9lIi9hLbMHgZ9liiR}Z1?i5diPS%WfJ"
    b"s#;}Q0J!|gC)EYvNf>rCZdMMH6!GrC-?sQLmY?s42X&UxMu=}5LYPkiDZH6t-fR(b$}feCKPZs`ReZ+{^5CN#f^@D+_MDp5>qt*+9(0VxwHyb-"
    b"JA{QYf!xrmf&RLd<4CDwN>w@=xws=iG@l>nu}E2Sb<7-^lZ{-+&&ToJ4Erk&aU2LTiPp!iHymUsc(#y6S7&G?*I9zHrQ8%FX^MfeTr7P|WhYqS"
    b"Vb6DChiN}M&&y~npV6U4dX_N`4a7*$9EWUY%LiV_+!Hnbmy_P<PyU!r0EvsZ;hZjKO&4y~b{vyKu8iY@HgOJOYT7``5<D_r3YG2p3=iNapH$uN"
    b"S%?L$i^$_={9^Y|3<<p<C;@n*hWP;gI_2Hqd>tC1r+8(vk+6Pu?4g2ktR2e0-u@e0IA7nm15Z=LO5`#*jySqUA@^LAGUm5g|LY|5%g7CfN7;J6"
    b"s0cHAT$ly>Ma=A)n0_hUD4|OY%96(8s*PID+%vWGvk6H0#imufR`6pjTkg_3MinfOkNkIrQ2@Cxm>=c<d5>x``7}4*6~59$LD9Sgq#zK;3aLa~"
    b"TDo?G8jD}?X*Ao6#oaF=GTCqunRzY<n0{}j+aiHmI_ZCVgV#|IThsKsLj|Ws;VdELDNFn3WGZ!@p%O&zE$lfs_`GhZpeVPmq176WN-fk{c~Ek$"
    b"27k1MQ9m7A`$fDX+lHY|<C-e+E)Yo}YFydfTdE&wB7nm8BLg&;vM`t};gmsbv{6GuCEl`3+6HK!XjfO__MHmgFn4vdKIN_icA=~#cTY8Y72XRE"
    b"D6P*Hg8s!Emj`1@<xb?TduuVM;$6e-K3PT(RZX7XXt1=cz(tU7>*RW_B@CpC-X}c7-q_wdsE~sF)yu4EwNY{KF>sgADxE=}FtbXY&n4k6zDqQU"
    b"f_7J9-a!)IDD1Qr+oZc-uh3GIoOmH$on^ONl}u!*R}ZCa>jc-{F`yLevDP1xr`G&dc|1T(`u5mM@A>Cf3{wf~H+v(;Nm{`C`7QwfiVOW#8Fz=q"
    b"_gjinTNU<MBS|Pkd~rdou{2p;UySsI^RB6#7dYyD*>5BdrjHF~)8mXm>>Zsvn*cugS_UIS{Z;^n2KM_g+*+aGmY=FjZFP<|ixa;m`hLe&7n$vQ"
    b"TRBk#GBW6x@tEaI#MV~wn+fjwyBZv?g*&w4;~9oWrC^A7clB<$sK3wLl*~H7ABG6t+=!@a&&$e?^Ru*k8z}^Xb^5}YFj~6Dsf{#wCTdHreeq_G"
    b"Bh1v{N$s#2P%p<!QB$v=NO`BbU%Q~H&Yqwbk5?<5@f~KN_TiB>UqH{khG*yL*_mVCtHQ3^+r?xor2-SH@byXR?~Rej&WKRsJB`@WuW%_i82Q${"
    b"4_(;;9ZYV>uOsCuzTM+E?RK}>rnVlmxl4V+X2gL*<HvGs7;>eJxXQYZ4T&4s+qIMy>q59`vA3;Z?e{ZN#(l*D)rLyS)<D{cGH|A^+9pGfTwJl&"
    b"NMYl&Z!_38rZ3>vI0N&8{_NNX1nh9m1jNcZ#<eG?rZaS(qDxsw_fn@s#rA!l3~?|HU)5Da_ZD`gk|(LgV>=Qb#f=37F}a?{EXx>^Z`K#%V6zs4"
    b"iH0X8_V|gMQItV24BcI8Ec&drs*a-oue~_0WE)#rv2o&B+wI4=gnoGdF2z7sSE^PDrKiX@3eNnK11Fj|DxSup<yuG#qEAy*t4ViCQ;H=`x?D12"
    b"K;NCQxILa3C-CM4;@#YiS-Nqns^bn-YHYluB7M8_(Xk+Sig&&$YyrmrDKmFS+aSrX=)og>UHIEo$h+R=jGS^KMVN$noe2Qdse<+V8}Niz?6!{G"
    b"WO!%l3z-zfwIYE1;spkeQrkCkdDB_3Y9alZ6VU<IlpR!>`3P|XY36wW9ZDsAcYkl?qPoo%(eU0qbDuSvu`VXImtr`nx<7eMSS|EWp*eBiTM8=c"
    b"M@KT(WJ2?%)Jrinm}T0OVt><Zj_vBk8|d%9%Ozxp2Kb}V*Nc;+s5<B#bh0Fwl19FQ-pr@r;s8c$>PMJy)EJ(DCJ8!LBCd7s=OJfPHeIF5b3-}x"
    b"_dlkI?FH$;)2zx-a~C6WkIPdXm&PXQ6~X%$TG3l93mW>2(0aE(hrtCLTN}VdIcMQ6Lsiqo6SQXXnKip;W@BJPMW<8AZP}K_pvEwwA77$+Uo@}5"
    b"qkg`vJL+YG2l6^tB+qpHm^ymrf^P(;VKHZ2N3N&uea&0Et4-KTJwc5w5a9^A<6K_Tf4|g}E>+H0Z*fX|p>{_M5TBWq=3nkL6CAC(tBA%iKt%a@"
    b"%|Cch_(igg={(6UwPA2BiHa?&j;u{8L#GbG-o1#7YPDuS2jC1sv1pzPd_G!}52=n@crEu%AjU(#k1GO9LOg+PamPG6!r$|L8^oOEBPm3xIcBd2"
    b"x&{{ksq0YLkeS0x6@TIuc<d8~o2bEWU($HBq^zavK)DZ91}Cz=qEFIDssy68h6{J_eF9A*=@uyUJ8RF0t=u4XCb>fhrYAqMDI%@YohM41Lq=au"
    b"komKEV<91;Pw~H1DjP(mH#ZaL2J13@3CFFiq;uTmfm`4AZyYTg=bl6_`d)9|s<3j~6r6-_YmNv@T4N-?-mB^$aeMS?V7m=ppCG62)!AhD>shgQ"
    b"X5`<_iPhe7QEdaT@-vz{ZB5zogniG+fx)%?l2*{r56-Ti*!2Z8!LBcn_IMKQPagf{!kYvYatCwY4J$<6xmLjCW}{+mMF(8dY`>_pR5k#$c$v4-"
    b"M4w)CHR<zfowZ;cI4s&iiyvXt<1YD$WYBBN0P~i~2rkxK$<c(ulGt=V>)=0!!}sKaNbmA<<qc!uDnsd>O_#`}xxrG$nmK24;l8O-Un{&?7sfSZ"
    b"CO>V?D0$iBH7%r}1=r(G8K}&tUokrgop-i`-I+%N*{pV<he_C$SIabEE8d2HLr=iquUG+p+9X-F=%%h+X;mH0{PZd;0JUGCWk))!K_$B)3bbLa"
    b"Aq(D0bIL5Cl6C35y3b`Qn=+`fxHOVseo9W55=YzEM3gct0<?F_wf@f1;ywc#2@3mpM#MdwUb?@cq7HOfCJ~Uq(YpW4!*Q01XhZy)4sb7f_4|8Y"
    b"pEmM<n`N$5{jEvhsTm{iCe&6s^U&@?_fBQop&!HjJB4Malo2Yf>QPvorO+ULG$3Mfu@NYRDNdqUz%ywn36iKQdt`ppz^`>xn)e)kvLD2#ukl8G"
    b"vLYKE>c>0L^F1zCcU-R*ku}=T%QmmfvZLSE=Ew#`N1MyTv0vBI;@*VRL%942vs#)FT|VWY9@al9H<UBOKQ_4X>`0WU^3L!w{*Gsf=;Tm2%1E*g"
    b"q*-~VaCV)blI9~b*4_(JJZGmi7puCdaAKbV8^bZ75XZWYrBK=zML<e`g53V)!6Ks@hKB79A^dZWI~k1VlBW2*pZ4Ddgt0!>In$Q{nNm`G|I(g~"
    b"e%^Hb?VhgUFS^otW~;|KOFq%x%%4Iv=Ub?5vje%(q_#|T18FiyntdG6FW=d|ujKlBl+Am-)@Ag_2H8h@^~C#TST<}$UY*UROu7|<y7{$rWW)A*"
    b"*6rl(zq5>S!cr#a&MYH2Vo47WVM%T~rhcCK;!wgXwe6F!Gvxa_OcQ#<#oz_H9$c~Tp-W7Y{XjBwk`iU}G5e<y%eJR!DI?L&O~>zl-;f75tISpR"
    b"By<##$C8u}d7o%KK1+)_OM~_bN5wOl)RH$q+$*qKK{u7Z*QCAgalk<`d)0Pmnx(f%H;z5}D^h9?e%ng>X?&h}?l}hzWx9aNeg5eg*w(Mi^{Jpq"
    b"z3%W^ho9u$Vm8=pZOL}d@`aSYV=0m+36Sx&XQMjW({}Q1iZGVSb}&2~g~Hj6yh^{blwRB!F=E$L+?Q5wvHV}d5gx6}OTCZ$aQyX&)@JT5;&FQP"
    b"MOf0~3FxWYOAUV6<(I%JN9>`p`!KhNts~X-yIVH>wD&I8^Z7%&J)Pz$Hmph=B&UTrI9}<^Wh#@-nLNHloYZtk^=|QR3k^b&YS8SOM1QcL+~KoP"
    b"x6`^yt`K@9OHns_$D2q!sItYxR^44i+S&i8gA=aYa;2{h|9^%2z(K$L4VkMzHNTSTDLe?+?T@Sk3zY`(5Hj-qfpk?Y{<5>6y{+A5t`cNCR5k*V"
    b"qXIUr=iRmw*8ls9u~R7HRO;5anye)t!MT?ocuky6C8bmCs!pexS5GR1ma=g3okcJAyM5OQ)rqcMf9+^l%N~dyyanG2eVvQ!&zDH4y2es#cWIVe"
    b"vOqpVRjPS%k|FSq?_74-{`r%whM(*Wdjj^;N`T;==!aoon*apI{M{{m_w>Xsj->bAv(9I(4S>@;H$J0dDD%HqEK(0~X3o_!YN~cFZv@xLI`f%5"
    b"JU4xm%uuh0?Xa&0?a3xGkM6>IK%j9HYxjWAFMAA7^IM*k{rI~kHA@zQzVpNK_!>Qd4|C6)y_#*TGwY@;U>Z6qw+h6x+H<Lpj4hVdIZsQ0JEI!Q"
    b"7{VsLD`8Y86rpC`YY7bY&ZZHxC=^5(vT7{T#w+|I7w?5I&ZCzD2~)kSW?&5mb4!-{Sts*-ZH!N6(Hel@j0NSb`vF+rw!Z+LgMxwZ<Sn&m>m~sk"
    b"NJf^kwuMIVE=J{EV@PqGCLfgmGEf%cus>r;jf&Ihj<jM0O*(q5Mb6dUmwc6PX{clNT^`K)Z;$&p&q*|XGbX;9#@=s7gu&1)W^4&>XUuYr+vn&P"
    b"RWN(-P-}UA@Eh81oIx_577ZiKwV+$dje$WF0Fz>B#(QsffrZcabMo=@%M+39ZSt%_@61~u7+ZVP=oW7PhH)caC*#mR9&i2(FU|TF%HY1iW!rzV"
    b"tWJ{RTuHr#*^6Kub+t{q>A=6QwlsrvseQj7=Yya5c&5q8=|lJSbu9F5<|0W~87P&RmoZ~~*>_XhpJr;#8nc28#ISN&uJPVNo@^loxuIuuam3;<"
    b"C$v5j@fsb$fQvt>In#=wbyXfaV*osw!DZhAX)$|yGEoJhMZyD|IEkgstxkYw#R1oj!*42WX%C@t7N4+GVHOtonzp#w%2wL%spill-?4v$pJ}n1"
    b"@+G*a>@nb}ZA<`V<F;LQTxi<Wk7rm1d(bmL*^Y&2U2unFqZXzKNbY229NU*NhP=zCtySdT@S?Jr3hgLxCdUd(%9E%d{3Mm<(X_8QvOe_i1TDi+"
    b"GVZm&woCX<c8<d%_pQ=l$w^rvl6+krt*EYXz-{#L#5(!kq~0|4(7=kU>BxmUFR@!}kL}*$ced`<jlT9{h;)pfN9D?0&;OlI*r*FdCvc7Xm^_&X"
    b"A;ApNJR;YV9&SyOTCyDCmhBK_JQVp;mCTEeeqf*6ShInIb?ec~6ptB{Y%IxwhL7?w@+%vE(IDDM*pdVVrAxKy`F^=2M0A>eI`}h#8tL;w4|lBp"
    b"?J9Hue-vQ?NQ+=rjM})pi7ye9956Ldxe`uirxi1-?sy&EkICNAm^@K`7Y*RyIT=0_2w@NJF0d}sb-+k2OhYB+M-SjO*fdN=lfrcwXd9k}A()}5"
    b"GT%ofy61b2z8mQ7I1)pDOormwuudZH*?`X*ceLk@tZ~bom*3Q0(>_1g+M0EFYcPGL%RMJ_<T3_-b{*Fb5!IB$oM&1<{5ZfcCq&ZHB_N}Pm@9!C"
    b"_zJIPLVjnXJpO>01_x{Va>(LCbGFO_>~Oq^hJWWCF#{MjQh-SJ5wtTcsDr=S2%%}&(<R3scDHSD%TB{X^sT>%G%k6fC!_OJBU}<-reKC~Q}*&b"
    b"IN*X3!8hFLfO>Mj+Rvas&1J2s>3Cat(s3}*K2HD>UpNQQ9gv2^QB#;Oom0aNPXl8NSb`YhyQ@NIEg6n-@WD3Xe=-}97w-?cGHC-HfXxhgS?NY@"
    b"ZxsA9&c}f*Ugl1TNNiAKcF1wd;|R14yrTJ<JHQzUl3K1Y(U)-OcqLhJgW_<Ulb<tJ;QO{=*m5`D%~9u>+9TeX3V0yhlKjy`amr*{N6&_>nRF`J"
    b"o*7U2j;0AiDE_yXhrP86?@;fyzpP|DXvB<C2~CnOceTsyEP;|V!XNd0LN2T|HHWU}G?79LZj!S4I-{9~in~GTLHdl5vRw)bzrM4CN!H0ZS?CW("
    b"w*x*O3&XowXSR^pO*1vbv$4=|ry+j8F}TTT;VbaB5`VwSZdTNu^Rq+<KbWeISkvx?{Prvn(c}(nnP`f1{d+@jqAh3M5)WLjiUWP+La<_WO2l|)"
    b"z^fwXMZB^|^<X1vWJcP`QF=<<`R7movS>BQIepev(QN4+ztX`9rPHVh9T-;oFIb;5*uxElx7-y0zedkwgwH;KcISAPX9u($g}23C3}8qrFJ8iv"
    b"kGV>fRX7%p;}Pxgt?)vWzlL4!lC`yQ1Qz=B9+Q7$dU7VRQWqvRT%|WU0O&N<pI=3_vONKgkn!x@1MWJEZHu2V2_)bK6<LEwe0MBXsH3dwHwo@;"
    b"KQNp{;wcNqXjW!l7**6~dx3v#*0)01$SUskBc`Jloi>7-jEep5*f>fl)9s#3ocBiQ%8u{I(Ddl&H4_Q_uku<9T<%J1zlfLmdWJsvcBa2AlL_db"
    b"d%6RIB<g90*jztWHjFT})n`{J8Es+4vHXwRVCpS-9a3Rrcd&NY@l@rK%8~*`qfAtDhl7a_s}i&HD;7v@h#<wc*a@zx$izREl(1Y&M#SYzm(E7C"
    b"Mu_K{I_gkKA&Fj!OenA7`y>^mopWUdd--e?WhSc3tgsZ|jBZ+*D`gHq+7X$Nb`io1TZKpo3Acow1s3n_3RUonDGuGrlJ-ni8CKkrft9laQ9%H7"
    b"0aXhLOA~lvT6Y~@40e;1UMoC>`CDjj^t!r?@;TIyzRYApDg@jBUDiEr&<VH`VplO7L;y;Ilw+BfW^dm_GGXtg5d3?-bEujGRgz_Y=F}WN8f!D9"
    b"OWRZ7mnBjGI_yzQu7<$qA}0QO@#3g(^olBr65^cI)F6omK?k(?O_coS(8{HrnH;PUU;OMjt(UA9w#O>Lv+*Arkxk~&r=lp30_xc!^*_T9zD`36"
    b"q@oK?-SOLNCc@<|ztaY78<Ele1|>SmP#z7eWbJ)gxR~PvP7iq>2lgHKOT2NT5lmw;Nw%9kI`-FP?4k>_oM~A#znZQQv&lC&3)Go1C_^H-z<T~s"
    b"hwhXfMY1;uqdmIXcW}fJ&@mxVz`^ZcUUrSIf0BSbvMO8MQb-r^3dzGp`=R8hOSUuFjYbVe&L9R{Tp&u}6C{&736^U&G(Ah9I3+_h7C6hNCn5V@"
    b"zcW0<(RaDT?AiCc#9p>1tZB;j9|w}C4&{i3n>O+M<E6gA>K5C~t;`ls5RI~{%6*L~Pt+&*)>PQA&Wy0yYN&{WZqGW^;p?qu6)1iS7;t$*Mw={6"
    b"x`7I$*gpEN-bh%MA~N3OR;YI&I6d!H;)aS_Or;mNg;e*Q(c2bG$K0bDZ0nHhJ}D}4IVX3GjOUS0&>#8)$6&CrUImO1k#`PP&fjz)y==pIY?B)t"
    b"_N0D<KBJpA9s{Q$p6;4e0$idsYMBi~Q%sqzFJuU03Fa<qn^DsegmA6bca+m`kYhGS0pJL=<(6NHG5I-Gb+<_$nFh9`?sn2`U)+q}F-#2P>Oq>e"
    b"2{&8>>MRxI-xc8%x?Kj3>Fb7@XI84>)&8D;9-1d$=$72>xF#6Odvy$YaZB94)|4iq<M^wo-Y0S>6x$8K^R%Nln#OOLwhDmWVmDi)@oE-Ty)=aM"
    b"I;-4>kotl>PNn>oTW)gcB_@Xv%KaVPrufu;>c3@@+nN;tKCDqeulO3T@WCx~o^iI&pwoD2WBXeN(F`Yu&5Qm|T*poJy;BvW;+Ws;6f=A?q${KH"
    b"`{{T8@pnX+<ll`)zc1Ga0<Jl%1L=k^%bzWRom?wkqbylI#ss^17i*=5c{4-%%RrJ9VH|q);kv@zx3&Q+G-mA$o`d#b6qWV7JPi?w6QZawd}L^|"
    b"{&Re1)lZ?x;SJ0(oTD?v^)Z$6nR)N&<@3&_I%xqxz5DpzIme$Z1ayS)a6AZ;ihrND6!aptLB3S#dDG}o++PE=^}tXcr*4oZVPWZEHh(FQF|)p@"
    b"qJRYBB2Vrjh~XLrg`;>KGx2ex#Xa(k{WD!7jCIQrQ(%03-?){|;a3|Kb^e2@Co^=Z?`({Eg^VHIh~~n^FGiVcSH+J#X&K1$P29}D?!X;8sh-xR"
    b"c89n*!)|awFpvm!#g=`CATCVv9g?P2=x$BnSBTX9ha7?&@LqE@2KrM)F1&7cV0uPYl&W|cmTV>8nvzXaPOX$pJ;b(|kb7C-yJobWT&JT$y1r2I"
    b">SM;YP2UP6xJ6*<=CC+mUu_{UUwRH{XtNh-F!tAP#NL+e(Fwgb;RvrViL7uxuPld`-|u&pZL|k7ie0tzm~XR5Mmi}N=a1X*v@OW6w~^KzfzYzr"
    b"dQ6VH7mHkyPWK(FJMK13Pkw6W@=-PNgRGs-DZ-ck;vDgzq1f9q1NM<ZYtn3ne$PwD(UIO*ze1F<Oj5y`jPP1wU)eiVv>iX%f2;5;7Lu&C+2j96"
    b"Mz#T(A8F@F8UZ337k}UE`IjI=vXs~6sF5u$a~s%AmP!B{l4k<l_A9vpqaj5vFuU|6z4>Y60G#KT__Ou!*ux&iePw~CuHsJe<$OQoofUH(Or+I9"
    b"377uP?!u+ZgVvb5m4p44BS|A1t;HY8`JD`#Cw7wS)|R3wq4gbF%^ph&Z2v2T_Hlln!=_Y1P%d2sBNH=pIRR1c9TN%hgz_X7^(*ML*r!waNP%<{"
    b"A2F>q3FU_WcL7lW(!vzBcP^aUBM>u`Pg75npxI$z0soFm?IAvfq5<`4f2#*JOW7;<LFeDJG5##7o^-r-f}2U0d;Z`~po3^e!MT8+(#o{)NF(|y"
    b"UXb1HT1U<e9CSrJB^vP<I`)i1wl;GDvJ`xwxqiZR%$|rk{aPoa5{j8|1m*44X!|I`@+~KzkQLNHK>a1C!roX>jk|@}Slfh6)b18oLO9mn9*>M-"
    b"Q<-er+~chq)P9#alIhIA7(x@9sDBN(ic4@-iBiip^HIm-z6Y`apnzPmQ#2tggy4IZqNd0T%uyEG&$F&gvbQx($e@zzkWr+yK6}{VbwB0AE)2Ed"
    b"_>45z6Vhaddb~!SLtQAC8dJNZwydBb)u?<8agC}B=C4>761;Bb0L+ssha@E#1Br(+YbnJI!SI+S&2(rB7`)A_-`=HiA6l9iDJc=qX#0e>XJw>W"
    b"M^=84k~J{AM3?ku1}TKP>#yy;)yGkZDYJJ6%ypaWW>zs4Fn7cVQZ;uXEgEMw&AU;^o7<}rMjy#UmgUfxI^iB$N||(LyG#yF(M)8gL{G6Kp1haa"
    b"s4TV`P!oJ5!w;<*F+f4=nmZ|w+1+9t_)m0@Mon%Lbyj(JJW08k_5kuk1k&}k;ab2^zyQJ4{KV}9B4pAH8e`NJg7nNowFs5ChFw~&QjSfvJ2XIC"
    b"6@Wj5k^087#OosYfY(<_%~8x1kPmS!SJMJ5%%SN%Rv)`mh!^%!X!Q9qTUaOn%t>Hg@KF?_BZ?&u*~01f{Kv%Lib}Bb<e;tKAg=YKJ;T0YCA{LM"
    b"w`7n!<)$9B;*ux)=rJ;(XchJT0i@8Jmh>&-@txUcA$=wuy2^pM`jVE66AmA<L*)uNuP6HZKc3!xe5n$8`GVUM8Q@)6yP8i*b1B+dH%0~!<Us_g"
    b"kuXr<5-Q~T#JP`_NMG+1&O#Nl^uCSd_@<TrWMoGOT9VQ<QC}5c4qfb%Bb(#^ymt$9lwi;JO9u5SM{AuqD@P|`_dezL!<Yax@QxttE!$86VqyV<"
    b"Ij*04d)~-f$+H(&409}}*$}s`R%fQK>CQZZ)!UuaVQ(p?TwgV4WJMBF><_l-Hm$f0d)b-Ky_`m-hrhjENtL#gwxKNhu4GYz%iwg%0&OXuC@o8~"
    b"u+(E2NPP_qOmut$TAVYr{yqCJ)f6k6ZM6CMA;#~V0A0w9Bf#NR^{_>ZCETP?QB0jpR5V~mq0}KRe{VELM#Ii+mm9e<k*V}F*6!zTL@xc}_U48Q"
    b"+1_%7URWvZSp59>USD&~yQm5;?Q7=Vf2<u+YnX*ZvcID&iZ_)=n#Xb@l)HEo3EEsdO%oflI#_P?(OD|BnN#6V-vP<?e-%NB`hG(XAI;_7VnoeG"
    b"TL|yk7^o@w|5-@E+uXHwS9MoJ!Xj7#OLx<^*0GpS$X)X4?>eOUEOS@b>ox1{GG(Pc$Mdx{qCSF*wxb2M3r!yt)Ij^9Ogh2G@^US)a7bt@r>{Ud"
    b"I)0Q<`j9PYf6-FL6qgVEZBW)GLt>{<y{b)c?*eMOr%<_aLqUfx46+klb7uuq>-?ZkDTuekPVT;Y#Gm4ruDzaeQ(h%?*Ayen9AySr0cO2lB9fWI"
    b"B7h2=5Qg;>GBP&@=+o||cA}zkuY<cHw2cI;gl3R6SxAKR^5Qt(emFw*CsYezB^<vqH#OX;BX%<f>HqE%pDJ$vs29k#Sh`F7yAEKQJoKmp+0I%p"
    b"?VKNfZP;QU|0`$?!R`<3TLe2bi>;TnE<|v#jz_LI^7VB9X6R18JH)7$>WVLY?vtSm)o8=@2!TY^IC6PObF%~SH!p@#&e_-~#I;MZw`kC0Zag}_"
    b")WY|i6y72`if$xdnQ7YH69r3kl_JY8P=JJ1se_OPumZs#%2GWAGq<Ju0ihs2uT7iRt>_R_srU(|c?m7Fx8sO63V8x=M<Tn9@eL>oB1``xdnK-z"
    b"A$dFzztwDb@wp;&9AOXv2NAFmtPW7fKv;3eL}wYe90?*-iu<&E_Kq7_ScY*v%n_sfij{D(%A?enq8aY-aQd~ju%nV`&9Gnz{DC2*zIV~^N(DGT"
    b"NY;(<&05pAm@U4(OHYhJ!_A}faWUOG*AZc@{+Oef8JBLtxx0NCwS_+q%fX}*E%SRQwH1bv`Ju|r2!FvKr9u4uTC(1GiOf*&I+LF5&1C5XC#GHU"
    b"$W!u|Q<WIK)Xka|?}ZbKPU#m%ET6j&SsvFnzE>-Ks_X9;F!i{jRA(9Z`y;EghjdMoz9VR+1hd{(AJ@om&y7TNe`etMBqF$$w7TDc8{F$D^()oL"
    b"l_#cKH}UdidlJ8nKwY4EW4mpnVaq#|&OH_SA5SSBu`gLwXzjwtS4NuT)y5PoPI4P2hjhCOQ)*H3Lr&5v*{6nfxrf%h<%w?YbO!U<-iAst#&%J+"
    b"U$4U|NKDUaXnb<9_LH<+;q)oUCfP%?(sgoL{u$)^h;J~93;@B3+FRQ}8bPu|d_OV>AN?bR7uLl{6jL|3T@}0pYU&eE>!WoCsg}b{VP)Epb|i4p"
    b"mPx9vQS-EhiM9m&?usM-;kFO#@!ZCP<xVp-VN7}^9N>!YKdK{JzVCa)4U?i3Q(gDtN#xD<kD4rU$S+@?fBBS5!Njo`%PF=5PB2<UhxMyX8X?n="
    b"^PI;-%Vh*y6C1e}oSNX!vP87PJM3=X*n#TpWF_YRE*a&(uFchYK6m6Q)WbF4)zUa)#9G^s&i1sy!OJh|Z3V%}4$0?3&KA~OPBE%Ppq@P;odv^p"
    b"N(h@rbNB@rw+JN#k4-%D@w}xp1{@PZC`q|(8e<SSOQ-O34w7>S4!%7OHASmjMg?Bd5*r~J&tnTj7}cUc3K8~ywm0&o_?A@YC5@iR6A=f_Gqe8r"
    b"n;UowNcpR!<5B)TN%~@<2qI9g-Bw&{X)W2m4vRC)zWfA$3%6>$3!x3(8h{6OprD<r!tsqGv`l<3WirUXWFh}xHJs%v`q8B9t-qJ^>PM46m`#B^"
    b"!66P6O)_G5L2l<=xVPHG7&*6B@|0&{sOqCcQ#|`fun(Rhe<^jon~s3n0XOVtbRJ_<p#sZf#wr>W#80_t=@g&Rf4V{mp3M21Iy5&ocXG^v@~ZzW"
    b"5^GHslSks)7UwKqMkhMj8bK$-noJdXecbTEAsCiC$I99ygr`8@6}9faNCgWlA45H1X#TgTK=Y%m39znY*nBu~hR)+Cw#r=N$iF`}a(}ZTOh5SW"
    b";A_*qvf$^8aBMw!A@1npR<Cc{H}w}Kj2#)tqeMUVr*BWi+vKZRGXggTzqACJp71T^K&488r!`6A<f?pj>#r%IPWmH|dfnhPTi!jO*moq{t;!U9"
    b"M<{kL^tM)PUqhm*j88$l2lOR2IgHl!!G33<#dTvcu2bBsAjoQq*C9lP^z{hS%ORC!IJqWG=I}E)Tkilr^jB8>DvP$Y-Ue!c*U8vYBhyKBm!=ur"
    b"p(eB}&&6tZ#^s8|rbxx8CTDDmK`!$AC9z$}Db(i<$-uFJeN#N!OIa;|xTokdT$G}F@gn_d7xh{jT0>;Eg7KcrG~ZQ_h{b2?uyg!zd24$2U_c@x"
    b"E|M1o-)#-0(TB@>Ty5sDcW&Y>FS%@kH*vjH1PbH#hn-Kk@5Wtg%jE)R_hf-8za!M1X=<>uzicXQVeBU?wF0K!NG=6^wpVK%@y<TazU+AZqIwNc"
    b"m+n8qBl$6Jk&w-GppO>5N~h~T{&S(}NK_ZNh`z`5)iqCP)@))3=&LY^Vt=2G`L!Kbivt)_fGgfUJrp`8!;D}Fz4&FP_J(!lLQ}r)@XcwnlE8eu"
    b"1^vX9!6qkLznQ2HkN?&n4y{kxq*jEC5n{(bbAEQHXPD%4L+O$kOn)7vn88=--&t}b1Hcx96$LRK+iwi23`(eon~jiC+Mx15e)v8V7GGabq1|Rg"
    b"`XvQC9{XKvo?9#m&bCB3Q6jEE;3XqcRhv(wgjeIgg`2wZh_%eEi%XZ#ZnJ2@iQXJyg=vp{<z$yNSYF<-OCETeg~P0KLXi@o;S?1PA$v*Eu>nIy"
    b"eb#vHRPQ#R_L{Qnj(41cJPOa7I#;m>IicNl0AI`0AvBr5DFkw+`@YVCb<{^n2n(>z6%Z`dv1wvgwpntmvPg4M>OE2PUf`H3l#9)iRQL>L!T0ZO"
    b"1NgNdwA)k^)QB24-+4y2dscnhjAHdlV#(-Mo<jGoeFQF8BmglJc59Jx(<8K4v9Mx&=NwJ_jbLElh~j4G*_fan49B3PWBxnE_A6|3HXyqb+y_+<"
    b"VEb;0Uutk&;GxV7%~Aw)eN8>eJ~r^DAWUevD_+*AY)>6;dKx&Ke-n2kVBObgyaWKgE;r+G4*Kn`y>=y~EVMZ9i>GS^m-y=~FeLEgsy^;q4hb5r"
    b";rUut9W51p_XNlpd9RI7xU$bu)St4Dk=@LldAHxvaLc0EW3>=&Z2XNbU>Dq;_7lwR97~(ri}NfZx8bJbc9RInLL{~_AT*2bKA|3QA9#Gt8xrLZ"
    b"ubYP&gSfXzJZ{Lox+Q;uo7rL^eoB0cdbx%SfESNoHWrOb>V>p{j=8JFuSK5)=brcp3Ru@uF0<)9BWDRxlq@!y&X0ZUNU)RuofVzdZCfVtdP!#)"
    b"qcn|sv0cLs9bTxRwaD!AieTxG@MXk)HK@(w`yAzpmxBY{|1(TLLR&L@1hBAk;w7_`YYgy?0A2Km(w}#6Nr^(1&pfsc7flehR~9CP`<N22e&%<V"
    b"+-5>E!(oxkmQTY^vD}yvj}M4KjhNU<r|f!Xj`_U<E}(7z(4)Vc&#O3aS0?sh9o!nS<ZUZGr2(Vk6M{XD%~?8ZMfCSM?1gI-lBm3mT0^%DRn#V1"
    b"(uxB7Cbl9$#@ccUpl{ff`k0E?F7Jg(kdI0E;uQ5(GCy}y+HRb*;gf4@J&!iReI}szY{<XOmXqqsJDkd9p{nT|3lt*L`E<v078n(jFqtO|cUDhj"
    b"X7ODKI{GCQYzwwP3R}k4bF|Q1PBhE+*T21g3cRgt#u?Dchw$C4r3a|so~~LOyd{dcgI8lJRm3u5SqoVpc)Dv0#6SN6QRL7bediLD{(E<jWqM4-"
    b"%yOt4ad*$ioy3~;dl9weJu_+ofRpaMG2H4Tl(+S;?FYtWawiQv5r)?WL2}M+7+@XZIp!l#2W|NR`6>(ULd;##Z!BGTo$KVdes}8G$TbC&pW5$d"
    b"T>O+)@;7$4%DX)N0y%Lj@dOL8au=$l+CeOU{9BS2Q}{DFgk7d-%TkE6@9AzL=|xS$<8*1!u4w|qcxQB^-a4TlT~47gk#o<AebC5l(3;9VkCPww"
    b"Od4<$ih1URm67TkQHQmMGAxEyErwJq@@dn=uEHHpdvsH<9)Au*Ti)_tYCQFD`w{POZ;H`_sT7jY5g>7&^x4paF13y~XY*EX+XMc+2gq<uh|ZrB"
    b"yDg%IXTBf=!J!!j-9`=<!8Y#@<*ocftG6{au%p<p$+0eNW=_F36ubUp5@26E_RSVFs85cPHz?8G@QI{q3Br>YAGaw$cC-2!#ulf!dG_5U;yyCu"
    b"HA^rtCMM)r_MNUxb;g_F3Un2$(0qmmQor4B(YeD2UZa?O09%h96_Xa*hEpH%qc!ht2}$RRwDtL3Kx%<xd&M=LNvLjD-uK%!1OS4DO65tQd@$i`"
    b"(qQ38$ZV4C(v?u6q+v+24Ee=xxCQs3G@5EM^)1ijWVUgT3gAm$26BBBuXHzjJcp64KAm_YUhyShZx-(4=7-v4V0Shi95kh?$fR%#nf7=qus|);"
    b"_6!dd$(7Z|A4>2_30z7GnWB58df2Ao&9-$G3U=CaS%BmX+H8x1e*YqqJCtF~ugst(srC+NM`m1>%=^U>oo-TPw?|rhQiMr%yaVNWahSB>UiOH#"
    b";u1K8doV|rqFZrmX8T=>&9jLmnhw@rqY&&92u~|c^U9xmY{|IS-Ydkx8&wA}oCWKTX|qPY%$qE}huOr^e@)pyYs5g0&Gfd}bpoHG`vMJFy=fF4"
    b"(m2buaTIHk1~R^u9tej>MN4y8{<e9A$?H37abqk3W-ZttV-1s9K1<Kd?PE0;UM6C?l#aFS*7uuIsDmsmvIV;q8wWht@K)58t0`X9r02L?zgyfY"
    b"@@G4Q1?~Ml!%39WC`Qlf09=?gYXVzs)jb_FZd=g|M3!YI{_`7<T(}h`u`k`g_}H8HGuf>LmZjZat|Wg_<s7<n_RID+BVsHgPn@dBn7^nmV<>to"
    b"Q|lMfF5eslc9s>sRUac(|DTQwSz=&1YnI1mHAzq03OXywvbB$6=h5fjeZ8#+j<fV)Zu45PK%7Rgu*Ri7T-sVxaoHMD%Ww&|zchJ;AFwdeAbc-P"
    b"zyz@S@@@s<l{WKk-*P)IU-%HXR0f+4*BVT7@U<G&{2$s%i&;O1bfVn}uQ5cy;}1onrSbMSbPY3YsIP>D%|Tqd$s93rJ<~;?Z2O!OSVEFhshZYk"
    b"!g8r;9wf!U3Sdh?*MDcfm_&Gx(0cVGxp?g4dkG7)cS6q>kr9xyari{8Ry|l?p=5bitRJ+I5|Os@$=7$Z%(A@XYO~9f^_``JwJE8cwx5FLiI|hC"
    b"YeC|;01I4C4U)*RH^22LMWtToXr8QBcN05I!F_C&{I!OayX~j?;T~J1j|IYjCwqLOhFV6t>ob8EN!Amp((5Hjja6iupN?T4G5*~GZjP;D>g~6d"
    b"se*K;fH+I?wX&rRN&ZaH%5H|$?=;f~8JcZzT^n8Ph{i2HtpYWp-#_P&D$;ptx~>7a$@l`?Lod=E?=A9jpU~&SsQKE^MHkDU8J8a;97e@BBQkv-"
    b"O+TixuK4W(eH94>9FPiu{PQ^qcco&iDO>fC5hmUskMKNFP|2O$JZuVFRK%e1ZCd<4$aAdMU{FWuJZmvaS<uQO4J|s#_x4^+gEhq;yPGhqfi@aZ"
    b"GXe`wxzxnPiK?icaZagUZ(Au?9$Lv6q-7(9>Q#f-5EZJ7oS#N|P|rfQxE`h-2F|fKVpJ^P@F-7E=+ZNY*#~^sJXYue5BRb5<c5zly;?`gY*4$W"
    b")1hr;&bOdjYOB7sJo4IL!he}zqGu;G8#_D?yfz??x3-V-{yTf5VDWVCd6`)FqA&hQ1dO$8Mw;bz{?S{g1~W<^R4DRon}4<pnhEZ_j2dvB%M<3?"
    b"SN+Hw4ZaLng>NC>;i2$NC0<Tlzu`!@&jvPpH{WIaCvl;?VYGJbQ#<+`>v-O<_RchmJJV7}hk?^;%P!fDOCyq_38LqTI8%c~kWaNN-rB4#nknd="
    b"8rk-<?_z(42!EY}qB#Rp0+t?$A*y=IWT&RQLxLA8G>-w@7fSav@gY>;DPh`x`%EQ2%FL|~-2*4ctc5@}X>k1D5*Xl+P_HR7DffK~KKQo>N^|p^"
    b"L#B-?M-5{)`^)sSMtD1Vo7KEz9)(D}A(ol4b5f;fIooi84ugWfojJ-<#xN+UcsjO7$XzCT%dn_MA8C>a2-D?DceX@>o^TNbKaCkSdIkcop*6hy"
    b"4I{m)1#9A+p*#K16C7+SHHvbWi5qP&P}yaX>qoX4-q+^aC+qs0GLl4jAyNeQdD8yAb$PF#2yr66q5V59o@YAkGp^$Ex3%RKP+oUTqqVx_z7y|v"
    b"TP&|3w3kjJkGTH!Fk)3v?<Fz}x6!lpbuCgtg$OP|3XhtLrQiUKUO8jNTx3$2!Z^Qr5{vKbH*WM`HpGmaM!J54ic`ZO{oHZuG&Y>tf-*UA@-Gou"
    b"@=RW#^emN}Xe1YYW9O(m?=7Fyo97(D?G71E-pVKV-Kcwd?|1qh)6TO+{V4kgR#mxN)aTRBbNzu@sFAqsJo9f*uA^bF8xt&SGPS`@j77fhISRTG"
    b"-5crWBmw?@w@z9gtFfdhcyx0u&eP0eFZAqt3B{+WrChXbeJ*!txp`;GsAFH6fKl)6T~c?DyMhD#aV3HiM6Nwr>Shih5#n5(2C(mzRMYUv?R2_%"
    b"udV*dW2gJ)j?3jmJ!4}dhF;HRCggT|%ey$|aA%EhbhxD^GHDx$p><aUWtr%Z58vAc?q{9+K7*q=3f#+ByG=TJDM;HWPRs?bxctKMzK)bMa0o1G"
    b"=mN6PbJ8naR9Xu!JbcTNUeaW^3=>9o(M%~F-5`&JXFC5S>sA<P+aEU(KHQz(&DO?b$$jtT=~1@Nu^uI9J<4P}nlS4t3d~t2*qUg?o@&dKGp#gq"
    b"HP_W2W7Ra=JTs8H0qL32M}_y#Mtj@B^_$ihn??Y1FE>K3EV8^J6Hz?cntuH+X^g+pP$gB$WqxrtJ9XPXqY3)j6MNS&UX7CGa&2dX)9*>DD_t5h"
    b"-d1PA_mJT!%vP1+-wo;he^vK0>;;CaoJ4QuxW2ROkq_Lku}`3A7cZjEbNxBoTu$3Pi<v^o?%d`l7^%kFFB7db)^9N77FWi6RgBBTeK4Xav3o_{"
    b"iI^3ek&Rd7&q1+{5INMmjLtGg1bVMQ>b<wZF_olgB6T0KTaAKZ7QBr;mH_5v?Y6iikiU2p{JD7wrQ71qAng1Se3eU^Tz12D@kq4k`svsBp7wmj"
    b"|L~Df5xKVaCIa%-^M-FoE>;?Q>*x_l^Pm?(tVIZQuMhr}<$*}>WT$XLgC;-hRbH>fheP%fG!u4xF90ZMb@_1js6@7mpqg<@lcxa~%b%T_$JX~q"
    b"2r@2f03~xEm4f3%<=76RQ1@`H<BgykX6PsnJbp?{q{9Mc7I5`+bZ_7uf*Rs7&VmejY)ie7Z>j*YFy1TxXlrqbWPfWG$ddPH@7CYnFY!My`Rmm"
)


def validate():
    identities()
    check_bounds()
    check_identity()
    check_strip()
    check_wedge()
    check_slope(F(7))
    check_pulse()
    check_boxes()
    # #487's default theorem begins at p=1/5, i.e. epsilon=0.1.
    edge = 1000
    bands = []
    for right, low, high, b, data in [
        (1250, "1.017", 119, ".277", RIM),
        (1400, "1.016", 120, ".25", EDGE),
        (1500, "1.016", 118, ".236", MID),
        (1600, "1.016", 115, ".227", INNER),
    ]:
        p = F(5000 - right, 20000)
        q = F(5000 - edge, 20000)
        require(F(low) - 1 <= p / (5 + 32 * p))
        require(
            sos_box(low, F(high, 100), p, b, data, q) == (F(low), F(high, 100), p, q)
        )
        bands.append((edge, right, high))
        edge = right
    require(F(5000 - 1000, 20000) == F(1, 5))
    require(p == F(17, 100))
    # Verify the ratio polynomial and a strict log-width comparison.
    (r,) = variables("r")
    same((34 * r - 66) ** 2 - 3200, 68 * (17 * (1 + r) ** 2 - 100 * r))
    require(F(2619, 1000) ** 5 < F(3599, 1000) ** 4)
    require((2 * F(2619, 1000) - 3) ** 2 > 5)
    require((34 * F(3599, 1000) - 66) ** 2 < 3200)
    bridge(bands)


if __name__ == "__main__":
    validate()
    print(json.dumps({"interval": ["1", "1"]}))
