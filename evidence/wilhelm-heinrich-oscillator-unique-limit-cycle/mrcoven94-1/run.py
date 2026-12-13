"""Wilhelm-Heinrich: partial result, including every gain for 12/25 <= b <= 13/25.
See README.md for the proof and scope. Arithmetic is entirely integral/rational.
Endpoint code through check_boxes is from bigdog69-lab-1, PR #432.
"""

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
    # Strip endpoints, location of the initial rectangle, and exact overlaps.
    p = F(2496, 10000)
    require(F(12, 25) * F(13, 25) == p)
    require(F(1, 2) - 2 * p == F(1, 1250))
    require(p / (5 + 32 * p) >= F(192, 10000))
    require(7 * F(13, 25) == F(364, 100))
    # (m+c)/(2p) < 1+2m+9/100 for 1 <= m <= 4
    for m in (1, 4):
        require((m + F(13, 25)) / (2 * p) < 1 + 2 * m + F(9, 100))
    require(2 * p > 10 * F(1, 1250))
    # Example box in the two rates divided by k. Their ratio is b/c.
    left, right = F(249, 1000), F(251, 1000)
    require(left / right >= F(12, 13))
    require(F(10192, 10000) <= 1 / (2 * right) <= 1 / (2 * left) <= F(364, 100))
    # On an event step with |u| <= 1 and n >= 2, eliminate both diagonal losses.
    t = F(1, 2)
    require(1 / (1 - t / 2) <= 2)
    require(F(2, 1250) < F(1, 100))
    require(2 / (1 - t * t / 100) < 3)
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
    # The path knots and all scales in the near-origin test are exact.
    require(S % 1000000 == 0)
    require(F(24, 100) == 12 * F(1, 50))
    # Rounding budgets when computing exponential and scaled input.
    require((4 * (1 + 5 + 5) + 4) * 100404 + 10**6 < 10**9)
    require((4 * (100 + 100 + 200) + 4 * 100) * 100404 + 10**8 < 10**11)


# Fixed point scale and radix for the independent linear coefficients.
S = 10**17
B = 1 << 160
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
        r >>= 160
    assert not r
    return u


# The two hot functions unroll exactly the same seven lanes as unpack.
def dec(r, g):
    r += C
    return (
        ((((r >> 0) & mask) - half) // g << 0)
        + ((((r >> 160) & mask) - half) // g << 160)
        + ((((r >> 320) & mask) - half) // g << 320)
        + ((((r >> 480) & mask) - half) // g << 480)
        + ((((r >> 640) & mask) - half) // g << 640)
        + ((((r >> 800) & mask) - half) // g << 800)
        + ((((r >> 960) & mask) - half) // g << 960)
    )


def norm(r):
    r += C
    return (
        abs(((r >> 0) & mask) - half)
        + abs(((r >> 160) & mask) - half)
        + abs(((r >> 320) & mask) - half)
        + abs(((r >> 480) & mask) - half)
        + abs(((r >> 640) & mask) - half)
        + abs(((r >> 800) & mask) - half)
        + abs(((r >> 960) & mask) - half)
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
        0 <= t <= a and du < 5 * S and S // 100 <= a <= 3 * S and abs(q) + r <= 100 * S
    )
    high = exp(l + du) + 10**9
    rw = (
        m * (e * dr // S + high * du**2 // (2 * S * S)) + u * high * du // S
    ) // S + 10**9
    if not A:
        return (w - m) * S // a, dec(S * (W - M), a), rw * S // a + 100, w, W, rw
    # generic F: |Fqq|<=a e^l, |Faq|<=|q| e^l, |Faa|<=|q|^3 max(1,e^l)/3
    f = (e - S) * S // a
    fa = (q * e // S - f) * S // a
    x = m * f // S
    X = dec(m * dec(e * Q + fa * A, S) + f * M, S)
    g = abs(q) + r
    rx = (
        m
        * (
            (a + t) * r * r * high // S
            + 2 * r * t * g * high // S
            + t * t * g**3 * max(S, high) // (3 * S**3)
        )
        // (2 * S**3)
        + u * (r * high + t * g * g * max(S, high) // (2 * S * S)) // (S * S)
    ) + 10**11
    return x, X, rx, w, W, rw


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
        pol.append((q, Q, y, Y, z, Z, w, W, ry, rz, rw))
        dy = norm(Y) + ry
        dw = norm(W) + rw
        ws.append((w, W, dw, rw))
        ys.append((y, Y, dy, ry))
        aa.append(abs(w) + dw)
        bb.append(abs(y) + dy)
        assert (
            max(aa[-1], bb[-1], abs(x) + rx + norm(X), abs(z) + rz + norm(Z)) < 1000 * S
        )
        d = n * (i + 1)
        g = S * d
        if i == K:
            break
        q = y // d
        Q = dec(Y, d)
        q1 += q
        Q1 += Q
        rq += ry // d + 12
        h = j = r = 0
        for (p, P, dp, rp), (l, L, dl, rl) in zip(ws, reversed(ys)):
            h += p * l
            j += p * L + l * P
            r += abs(p) * rl + abs(l) * rp + dp * dl
        xnew = h // g
        Xnew = dec(j, g)
        rxnew = r // g + 12
        w = a * xnew // S
        W = dec(a * Xnew + xnew * A, S)
        rw = (a * rxnew + (u * (norm(Xnew) + rxnew) if u else 0)) // S + 12
        yn = -(y + z) // (2 * d)
        Yn = dec(-(Y + Z), 2 * d)
        ryn = (ry + rz) // (2 * d) + 12
        zn = (c * x - S // 2 * z - b * y) // g
        Zn = dec(c * X - S // 2 * Z - b * Y - (x + y) * H, g)
        rzn = (c * rx + S // 2 * rz + b * ry + v * (norm(X) + dy + rx)) // g + 12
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
    # dz<=2ez+dx/n+dy/(100*n); dy<=2ey+dz/n
    # thus dy <=3ey+3ez/n+2dx/n**2
    den = S * n - (a + u) * R // S - 2 * L // (n * n) - 5
    assert den > 0
    dx = (n * S * ex + L * (3 * ey + 3 * ez // n + 1)) // den + 5
    assert dx <= S // 1000
    dy = 3 * ey + 3 * ez // n + 2 * dx // (n * n) + 2
    dz = 2 * ez + dx // n + dy // (100 * n) + 2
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
        assert max(abs(l), abs(r), abs(t)) < 1000 * S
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


def run(m, dm, a, y, da=0, dy=0, db=S // 2500, rad=0, K=10, rq=0, slope=0):
    """Enclose a section hit, or test stability when slope is positive."""
    s = S, column(1, rq), y, column(1, dy) + column(2, rad), 0, 0
    params = a, column(1, da), m, column(0, dm), db, column(3, db)
    # Turns is a search hint. A positive-time hit suffices even for a later lap.
    turns = 0
    tt = 0
    if slope:
        x, X, rx, *_ = start(*s[:2], a, 0, m, params[3])
        B = S // 2 + db
        D = y + rad
        assert y > rad and 0 < slope < 20 * S
        U = (
            B * D // S + D * slope // S + 10,
            B * (x + norm(X) + rx) // S + 10,
            B * (x + norm(X) + rx) * slope // (S * S) + 10,
        )
        low = ((S // 2 - 2 * db) * (x - norm(X) - rx) - 2 * db * D) // S - 10
        assert low > 0
        ratio = 0
        startU = U
    assert 0 < m - dm <= m + dm <= 4 * S and 0 < y <= 10 * S and rq <= S and rad <= S
    for stepno in range(900):
        q, Q, v, V, z, Z = s
        assert max(abs(q) + norm(Q), abs(v) + norm(V), abs(z) + norm(Z)) < 100 * S
        n = max(
            2,
            (4 * (a + da) * (abs(v) + norm(V)) // S + 3 * S - 1) // (3 * S),
            isqrt(max(1, m * exp(a * q // S) // S**2)) + (1 if m < 12 * S // 10 else 2),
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
                if m < 14 * S // 10:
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
            ) // 100
            return h, stepno
        if q < -S // 3 and v > S // 3 and norm(Q) > S // 200:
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
    assert 0 < d < 10 * a
    ((v, V, e), (y, Y, f)), _ = run(m, dm, a, d * S // a, rad=2)
    return (
        (v + sign * (norm(V) + e)) * a // S + sign,
        (y + sign * (norm(Y) + f)) * a // S + sign,
    )


def initial(m, dm):
    # A continuous path of strict subsolutions, including the limit at zero.
    if m <= 11 * S // 10:
        da = S // 50
        end = 24 * S // 100
        for a in range(da, end, 2 * da):
            y = 503 * S // 1000 + 14 * a // 100
            dy = 14 * da // 100
            ((v, V, e), (w, W, f)), _ = run(m, dm, a, y, da=da, dy=dy)
            assert v - norm(V) - e > S and w - norm(W - column(1, dy)) - f > y
        return end, end * (503 * S // 1000 + 14 * end // 100) // S
    a = S // 80
    ((v, V, e), (y, Y, f)), _ = run(m, dm, a, S // 2, da=a)
    assert v - norm(V) - e > S and y - norm(Y) - f > S // 2
    return (a * 2, a)


def upper(m):
    a = 0
    while exp(a) < S + 2 * m + S // 10:
        a += S // 100
    return a, m


def br(l, h, L=None, H=None, depth=0):
    """Cover a closed m interval. Only tune can accept a leaf."""
    m = (l + h) // 2
    dm = h - m
    w = min((m - S) * 2 // 5, S // 32)

    def split(L, H):
        assert l < m < h and depth < 20
        return br(l, m, L, H, depth + 1) + br(m, h, L, H, depth + 1)

    if dm > min((m - S) * 3 // 10, S // 30):
        return split(L, H)
    if L is None:
        try:
            L = initial(m, dm)
        except AssertionError:
            return split(L, H)
    if H is None:
        H = upper(h)
    if depth > 18:
        raise ArithmeticError("unresolved box")
    # Every update preserves inclusion of every cycle. Split on a loose bound.
    useL = useH = True
    next_test = 10 * S
    for i in range(700):
        if H[0] - L[0] < min(next_test, w * 2) and H[1] - L[1] < w * 7 // 2:
            try:
                r = tune(m, dm, L, H)
                if r < S:
                    leaves.append((l, h, r))
                    return 1
            except AssertionError:
                pass
            next_test = 8 * (H[0] - L[0]) // 10
            if H[0] - L[0] < w // 2:
                return split(L, H)
        oldL = L
        oldH = H
        try:
            if useL:
                L = tuple(map(max, L, go(m, dm, L, -1)))
            if useH:
                H = tuple(map(min, H, go(m, dm, H, 1)))
        except AssertionError:
            return split(L, H)
        assert L[0] < H[0] and L[1] < H[1]
        useL = L[0] > oldL[0] and L[1] > oldL[1]
        useH = H[0] < oldH[0] and H[1] < oldH[1]
        if not (useL or useH):
            return split(L, H)
        gain = L[0] - oldL[0] + oldH[0] - H[0]
        if (
            L[0] * 3 > H[0]
            and gain * 100 < min(12 * S, (m - S) * 16) * (H[0] - L[0]) // S
        ):
            return split(L, H)
    raise ArithmeticError


leaves = []


def bridge():
    lo = 10192
    for hi in (10300, 10500, 11000, 12000, 14000, 17000, 20000, 25000, 30000, 36400):
        br(lo * S // 10000, hi * S // 10000)
        lo = hi
    edge = 10192 * S // 10000
    for left, right, test in leaves:
        require(left == edge and left < right and 0 < test < S)
        edge = right
    require(edge == 36400 * S // 10000)
    require(len(leaves) == 107)
    require(max(r for _, _, r in leaves) == 99956407905583561)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Validation requires assertions enabled")
    identities()
    check_bounds()
    check_identity()
    check_strip()
    check_wedge()
    check_slope(F(7))
    check_pulse()
    check_boxes()
    bridge()
    print(json.dumps({"interval": ["1", "1"]}))
