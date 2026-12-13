"""Wilhelm-Heinrich periodic orbits. Exact certificate, see README.md.
Endpoint checks from #432 and ordered returns adapted from #458.
"""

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
    e = F(1, 8)
    require(F(1, 2) - e > F(5, 2) * e and 2 * e <= F(1, 4))
    require(2 / (1 - F(1, 16)) < 3)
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
        require(2 / (1 - t * t / 4) < 3)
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


# Two small-divisor calls in step have lane inputs below 2000*S.
# Precompute upward reciprocals and bias to reproduce floor division.
SMALL = [0] + [((1 << 84) + d - 1) // d for d in range(1, 4097)]
round_bias = C + pack([1 << 69] * N)
small_mask = pack([(1 << 76) - 1] * N)
small_zero = pack([1 << 75] * N)
require(2000 * S < 1 << 69 and (1 << 70) * 4096 < 1 << 84)


def divide_small(r, d):
    return (((r * SMALL[d] + round_bias) >> 84) & small_mask) - small_zero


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
        0 <= t <= a and du < 5 * S and S // 100 <= a <= 3 * S and abs(q) + r <= 250 * S
    )
    high = exp(l + du) + 10**9
    rw = (
        m * (e * dr // S + high * du**2 // (2 * S * S)) + u * high * du // S
    ) // S + 10**9
    assert not A
    return (w - m) * S // a, dec(S * (W - M), a), rw * S // a + 100, w, W, rw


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
        Xnew = dec(j, g)
        rxnew = r // g + 12
        w = a * xnew // S
        W = dec(a * Xnew, S)
        rw = a * rxnew // S + 12
        yn = -(y + z) // (2 * d)
        Yn = divide_small(-(Y + Z), 2 * d)
        ryn = (ry + rz) // (2 * d) + 12
        zn = (c * x - S // 2 * z - b * y) // g
        Zn = dec(c * X - S // 2 * Z - b * Y - (x + y) * H, g)
        rzn = (c * rx + S // 2 * rz + b * ry + v * (nx + dy + rx)) // g + 12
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
    # dz<=2ez+dx/n+dy/(4*n); dy<=2ey+dz/n
    # thus dy <=3ey+3ez/n+2dx/n**2
    den = S * n - (a + u) * R // S - 2 * L // (n * n) - 5
    assert den > 0
    dx = (n * S * ex + L * (3 * ey + 3 * ez // n + 1)) // den + 5
    assert dx <= S // 1000
    dy = 3 * ey + 3 * ez // n + 2 * dx // (n * n) + 2
    dz = 2 * ez + dx // n + dy // (4 * n) + 2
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
                if m < 18 * S // 10:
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
            ) * 2 // 5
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
    assert 0 < d < min(5 * a // 2, m - dm)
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


def br(l, h, L=None, H=None, depth=0):
    """Cover a closed m interval. Only tune can accept a leaf."""
    m = (l + h) // 2
    dm = h - m
    w = S // 32 if m < 22 * S // 10 else S // 18

    def split(L, H):
        assert l < m < h and depth < 20
        return br(l, m, L, H, depth + 1) + br(m, h, L, H, depth + 1)

    if dm > min((m - S) * 3 // 10, S // 30):
        return split(L, H)
    if L is None:
        try:
            L = lower(l, h)
        except AssertionError:
            return split(L, H)
    if H is None:
        H = upper1(h)
    if depth > 11:
        raise ArithmeticError((l, h, L, H))
    # Every update preserves inclusion of every cycle. Split on a loose bound.
    useL = useH = True
    next_test = 10 * S
    for i in range(700):
        if H[0] - L[0] < min(next_test, w * 2) and H[1] - L[1] < w * 5:
            try:
                r = tune(m, dm, L, H)
                if r < S:
                    leaves.append((l, h, r))
                    return 1
            except AssertionError:
                pass
            next_test = 8 * (H[0] - L[0]) // 10
            if H[0] - L[0] < S // 80:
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


JUMP = 23 * S // 10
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
    require(1 < lo < hi and F(1, 4) <= b <= F(1, 2))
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


def bridge(outer=False):
    require(type(outer) is bool)
    cur_band = 1000 if outer else 0
    global EB, DB
    # epsilon measured in 1/10000, gain measured in 1/100
    for left, right, stop in [
        (0, 200, 420),
        (200, 400, 450),
        (400, 600, 472),
        (600, 800, 490),
        (800, 1000, 507),
        (1000, 1250, 525),
    ]:
        if (left >= 1000) != outer:
            continue
        require(left == cur_band and stop <= 525 and (right - left) in (200, 250))
        cur_band = right
        require(
            F(stop, 100) >= F(7, 2)
            and (F(2 * stop, 700) - 1) ** 2 >= F(2 * right, 10000)
        )
        edge = 119 if left >= 1000 else 125
        for high, width in [
            (125, 50),
            (135, 100),
            (155, 100),
            (180, 100),
            (230, 100),
            (270, 100),
            (330, 200),
            (stop, 200 if left < 400 else 100),
        ]:
            if high == edge:
                continue
            if high == 270 and left >= 1000:
                width = 50
            if high == 330 and left >= 800:
                width = 100
            cuts = list(range(left, right, width)) + [right]
            if left == 1000 and high in (135, 155, 180, 230, 330, stop):
                cuts = [1000, 1100, 1150, 1250]
            for ee, f in zip(cuts, cuts[1:]):
                width = f - ee
                require(width > 0)
                EB = (2 * ee + width) * S // 20000
                DB = width * S // 20000
                require(0 <= EB - DB <= EB + DB <= S // 8)
                leaves.clear()
                br(edge * S // 100, high * S // 100)
                cur = edge * S // 100
                for l, h, ratio in leaves:
                    require(cur == l < h and 0 < ratio < S)
                    cur = h
                require(cur == high * S // 100)
            edge = high
        require(edge == stop)
    require(cur_band == (1250 if outer else 1000))


# Quantized polynomials and triangular Gram entries.
SMP0 = (
    b"c-l1G3zFryt}D=~cmf$=Tb4ibpIBi*yW+jmx4SBHe`JXwK>+-Fp6@xo`8?Nr=Dz)1?>x?Df4=kn@}JLj-TU{9Z~w0C?>*nSKl?"
    b"b|^E%)B@Ufrgcih+e+++JY_c`DFdH3tukFg!cdyI3wGcR$>Ik&&#*zftA<Gk<jZqIof_x#TB<nP{d?D+_Nt>gCE`#$FNozH!Z-"
    b"LK~5@~Zc<Uwi)gm`6UwexG^k<GtQ<%Uc|K{_?oK{XWk8$UDc}^P%?Z9LMH+eEYk9$2l+G^vSE`U+;XHGe3UKapv#8C%-VBe4B5"
    b"-o;RQ6op*ld*^aEj%vZj@dq1CVJFYt)?|IHEA1Xh8?%!!4^Onc6o%?m)S;LVZJGQLq9LIRZKHp>e%jbHYaouAcPygWF?|oRT`}"
    b"wkx`N=O|YJA6+?~~Vl-Y3hD5BOeruVX%A&ij5xetq0?v!>^q=R4l7Kc6r1<XgR8-upPu>&Sw?)^b1ZZH_#nFYkNi-}ddf-tRoJ"
    b"5AvE{9?L%OC(H7l^SJZ+9<xU@^LWN{e0RS1Jm-C0BftIR<&OESCzaRuw)>vvcjsAHb>HRA-pY!3l{c%F4|3%pjJ(LvE%%Kxi*p"
    b"~}m(O>5F!^Lz)9lKbUF31T`OPcOcibLpp4gt9mk0Uext*`SKKAU7x$oP!#`(-UOSgah_V&+{pR`hAyWTwyG%GS6`{+6Hso#5cp"
    b"X8yBF~1`V_GYVkiR`r5)yd1`A9;^FtNZDb@}=yPtjd!won3y}T{$K`%JsdT#%pKY*{XSZU)D7{?Rc|i&K$In-LQY&<H=Ue;^pY"
    b"QS%@u5?b%MJEqiC|@A2gycEkQ{`CL!-+4E#GkNoGIZ<JrSvYYq3Tb4e*dt~*p=J~8!-o`%9?znTh9Hslo8(G5Ra!}6f`Tcy~FI"
    b")6khb>EWjw^fgyB*BUc6-h{=QV%+jK+y4F(9v<EuMAz@)J&I&eHc<l_NVOi?j}{r*>qooH^#=MPfs?@19MWHyH1kHTd%Evpm^?"
    b"_c6Ep*f?{R^TTiU#g;Ri&zQf;#v9p^S*z@-Z2c!IouigF%mK=K%zVN;j=bS1Qsk&+6Yql0DTdklIdS=^Y?L$0du4y+_vXE2|L)"
    b"n3?{S^qb!21ajL+=xeDBNO-`APPbou&UPIop;zF__?k1D6;$fi8<ephy9PH@6fzgQl?ck~G5%bcFr_hi3~Ge41Sc;wI}{3JSLp"
    b"Cx#`x8HX(w!F%`o|)}o7v=lp?H;Rl<+WaakpG_V`F&3FWt)8oNbks@&%?UrwIvLH-zOyIYh{hZ-X6ARBp!~e;dh=1L5^X<+a<!"
    b"}NA~Q@-4jpLd1v-U0-oSLKEIlXm4lZrklSEnM?LrFn|i_{tCF9{qsrIGw@d`go|(I^`<LyUH-8iK^B}W0mxpLmWV_^3`b2pJXX"
    b"3O<c|iFUE0vdgv+g2IK5XtAhda+ayDn#Pdik8>E1M(-ab_<heq{d-F?<DqFMA~W$vb+cIU8=ZGwU<nJs&3f^t>)Fx6dzs|2h_Z"
    b"`99_>XVyB$BH!rCvEBuPM2S4IJcvCXDPb{7pO>FU0`zg`WfF$6W?ADmZ=IL4P)=e#TpqC~?Fi(gCn9?)uZ3*z%l^wQonpq8JvH"
    b"AqizeVZhh8{4Di2V^+`6S~X$R$VZ)6>_risQmNjXZ{#Fua=;OAv>b)3DR^FvwDv->JrbHBc9#@r280`!|*c#7XSpt%OJwQ~;6#"
    b"EhJENB6TecL)FMMLF{!vxW0P{moc6>3iF09-rWln=$`5^Km^OpTf1bPnT(yJU?>F1<rip{F1yQvF=TfOcIcPX8U9#oj!0rP`--"
    b"$|4Ocr3puw>!o+r-NlLymk0+mc?lUWuSI>b@Tu(r_+#~ms9e?E_O;9|f7uh*io?br0v1JD&qU0OidB%GlOwQfmY-P7gN3Lvq`!"
    b"#zd>BGI{G3G=_c>4B<GX26i)E>ml^UtSwKTDhE)RZYJbSL(lE}m?KylrlZJm=e$o#1ol3A?z({G6LCdLI0lQz*dRj>V8AbZ=e>"
    b"E!p!&_Ce1|UO&H*@NwmHOt(;O<*Zls%_m6aIc2G{c@n^~^e)c)XCAl|Ez9n7BpfAt@4{uSh}>U!^tsoZoo6JXxF3a<Job5H6+P"
    b"O-DnU5=H!ml3Nr28{$%S}jlRmG=oz0R{nEWV@=i9QCJfl4AOR!jLlS?-5nmxVcFNd5o_o*$ATqh}6_P+0sg~@iv?;f_}@ia}$?"
    b"`CBVE18$x@<T3nf$ed>AC6;UY{JrZc|`fOJe9{KmJ}=(e|C5B$9Z?r5(4wx6TD6_C1*Y>nzSpMqA6w4mSk#Kwmh!vAGiN4cXsR"
    b"DuYK{Cr=DNP{hHe~C)=XA#PX_n6y8H5%?jlO@~FS$Th6nqArav0Rgw2}mXapCIl=k9$vSiQU&)I$XDun3iz~Nj;&x77Uf}eHiK"
    b"JOxS^44UWS8gc-nlUHzucY4zOJlo{yG~W+u9wF<B?a-ho9a%=P~<Sg7M@HvsL?Pb30`BCUW+uHoST`hg&rH={rUKEb1j&yW|mf"
    b"LQMW=S7&wenl92D%Dl}G9P<R_Kn_N3g~yfWWF^m#b?4d}5|-S7c`0|pkSFEMM!rtAN!~GWC3oXU0+Ac!>d)p|N$QerCcBil-Rr"
    b"AJjgvv-aOTBxsPps5nxr~zq{}TJ0_89!UC;5zy5?a^gU0pt(dI+vgDQaTUPO6?uFWMG$<fHeO*XSPbIRWEJBf_8>z}J7S7>tYq"
    b"z;MS$({3Ha=;SCvO8?B+y$q?Di0;8Lf*M$R6gq2K$oA+!$`K9A9Lnpcln%R^qT{hV<uneeeg99WaY%H?4X>zyTwGlS^k&1GOxS"
    b"|nECu!8F_u~nA?-h&6FHDKcCh2>ZzgfnG#eII`d8P_t_+u`2E@SyQ?g#lGBx^mJOFTNl48h{oMA6Dt9x!1cv5^xwVE<lW%KZye"
    b"g@Dn?uS!hO!{vdFDi1w}_sznQbqXN>(!-J8RDiB!ZkW${v(F!cR?-1<Ru5dE^VJK(Yf5w|yQ-KF*uFKIi6Cb-lt_PF{|7e(ZEP"
    b"CNSj>Z~1V;{ND4E?VH7LF?!~wL^i9N%u4>8Es)qHUp;&^Q8PcC*T^DYD<<SN&+_LPJko?i_MYoCf6~N90h(V*2+gv)*c1SX{Hb"
    b"$%!W39JRet7i6x`9Dyf&+wo8wb+NCQ*!<kC!}$P>&ibaYh=W6SBx-pj*NGG&QH{(O*piENB)|E#qXQr4RbB{4EL+bN~XpULD>w"
    b"Py>yvZhbUnM5fs(2ONf{8l^n^2%q)`{i2Csr8qqqvI52n?KDK_B{3!C)po%aW++=Kps=RXF{4(JHg{xnOClxsXUo|{lwYa;tAU"
    b"lUO_D}ED1znL8^glGS4#GJc}j><pzHxtRmARmVaZ_*r^Y)o`PLIQ}%hbYj#+Yv|N#@uKZn=KU*<R=dqCaWH}oigT0?8A(p%C@^"
    b"#$fQ#O$Om5eVt(6P-G*R$RX{OEHSUP5%0`z1zae<n8Pp-RrP<x&@BwI1Ng>DJ5J$sFW3kEoRIo-{k@Y<8|#pW~giYz~w&phR+Q"
    b"?^Yq<HW!)NBbTNd%|(!-D3Q%)N_4n{yrl7Y&_n*0FJ>F;xn=W5IsR@m2P~CRHj8pKd-Vmz2<57Xd|c7y=u_JyCT_dLheU@rFF3"
    b"lLvYqpWJyVGjm;IM8-#Sdzk{Bbwy&bYC)}AhfWaln%Q9CQ=H{6#J(d>+5tb(WC7?L4-F^5Ptln?l|7)pe1?a}lovGr9-sHn4$I"
    b"Ye2d9M9M8_;Tq=Fr=Q+sl0C1ESJxz#y)^rIbElqk~$-coXz!#|Jh0@tg?6VI-ko+@s-n;sFhbyNW6X`w{Sjep35UWQ>Eol<XPk"
    b"+i)RT8M~jC~?34i}gUwdSk=uojyM?(6D*G;hV|UXhW6F!<sV4!;lgJ^>+a|*0B(yw&BJJv~gp;iyUoDr6T2>-%%k!PcPmXwkAb"
    b">JStKb;<xqSG%wlsJ4R40u2#6Y}kBzH}&(r@K=jk$SD3DAv2`9Qf%a**;~Ik>yB{ck*3;4JDP&CUAcGb^7#MF|gCm6X+qCi#Xb"
    b"CbP$&iU}(DiK*~WmP%`{BxXt-V3Q*Cka2uX_;Ld$4#{Afvt9yIKCZ$wY0hbpb|(PDGQNcr<m5e|5?Iuu9LQ(L=eG!_Bq|m1`xf"
    b"Whn~$b!$+1p$V6Pnsv@#MOBdK~*@1(a$c$2`*h8l@OF53y&NsKxb^R09e-gC%pYW0C)v2hn#`1;pGk;K&9o|iUESj1}+C#2>pr"
    b"UFj^n({51K|sux%E`KI(Ob;5DkoGkKal0f8zh@h#5<QBTMnxm#mi@dC#rtUMtUbb3F0uSJV4iNGL&q%9LxOwEs10v87x&<kt9C"
    b"%@@w%DEzU+6psID6O%H~&%5|B0-+klwHrheXa$)6e%M%8)<VeBf?yq}n2>jW)l8aW}myhZA=34-{a-~4A@)#2-^63)pbM+*6zL"
    b"M~qDJ%YhTM`NiT;!Tga@T5Us)VvZvZp)^h}jer)D-zRIW)44yj?1OAsbqe)0RD$Oh#RNtF6u?ZF%y!1U~;K-!A_LG_&u8*K&@M"
    b"^Vsz;u9>tWPc?a|0@VKX#wlUMiu}gro$?gDH6*Jru_|8elGC+MWnpU(Q8<sp_Q*HSG03uheqS_}2yfYdc}|C#D3u3b1tuwn7tl"
    b"UeV>Y&0_LD^_T=F+f#clC?(<>>{rF_cM&EFi}TP(=?^^9cGXZbD_;UUs1_w&yLjXW3ENg`NYG@nUwzOH*fPGPs9z}WzW(9gVeQ"
    b"r5>E0OC;NgSaLrAcfdkba*-Rqd89wnko)_W>Ep;*)<8sc2!PC_D62&O#p?!!1Kpu$K;Q*{weu9Y_*fPpD#9=PA5piC81BQp7%<"
    b"u1f&#FJM7WjrIEi&u+7Wm#n0K=aEM)CguN*5g7`(LWL^2Jvem5jBM_*+eS~~YP*YYTcXsnq>2vn#DQA3S?9vNC*EO)ov2r<QLk"
    b"Km=87_H$zJch~LzNvnRG(s3o^rO*kbM<`$a&EgxW$9y3ZLzMtGA`GkKnQc?KZVz9z_0^n=#L`xx2WiCf;E?sV9zNd`kJ;5>F3y"
    b"uH4-2a@IVy{6Ruij^qS|p3S+kZypP%P|K3!zvW9J(o?h`3!Jp^Ynq%xln<ZJ`GBpne!HH6#3*a<xseq-p2}=~D&fm6Nx3Ewew6"
    b"dMsd5!T1C*W~;_gno^2w5Or4sQ-wlA4UbJHxpL?9t4zqqgNgfat;To}bY0~6YdljmoY-q~2q?NYI4&*yXI5#~H45a)o~LP_PFx"
    b"qSY_`Fy7A%;Zivep?f-L~zhDggYAoy8JXl$)n8o(@aU8lo!smEQf7AoxtiGHWP2KR+8mazLg-QD!#LcCdgjVk`0+}|DLTRZuKA"
    b"de6E}#2lr7!zu-f;q<SYG9M~%1mcyp<+J-J(esH>*t|sAbh11;(KhO4p_T+hguJNoPkN}R;N<Ax+h?hr^|GI#(nj)_{3W$(&D~"
    b"s_cRX1I{oD6tYLi;Jzc$$m;se~n7MVvM_mD^6y?(cHycbzA9ut1#^$$s|wLf|;sayVM>G$(kRl%k@A+GHq4q3lP0Ojqmy7=eHi"
    b"X90z(xuksgIK^ehRvc3QQuYiY%kfUd{b^hDTFnA=C)mPA8(^<5skpG^a$?8cZMJ)6ho;$<iZX{i`IJtH)3F*6*&}a{SYl{aNc+"
    b"z&QH&()?Y>FYF$L2p1~nancewa%Iu8t}{J`fu`fObp%=#eKWKP}Ntm>!6vvlsX(Qb*Kdt?+hFeKX}*;W#cq+$zOJS3|94~S!4M"
    b"D4aJ5Exnxr8FZOB+p%|@!ND(HE%yz%l4{$6Y3v8(pD4%?vh}<Sy`o_sFyq9hQn%P<Vs70JZ10+VL8V6R;^WqUm@W5l7$=^R*Fv"
    b"P(gpGc2qf^inw;?bZeC&6s+ub|&$1-MCjrRP9BsZOyUwLH+cZvC7hzt_E9dD;O6xI04YF=|)KaS4daY9*X-~qmj)XgS-(~mv)!"
    b"J35pIxZ3&VpL!Z1@xYlIva)3(U!1gL#uKZ221UFL(Ri-3EkDUZevwiaCFRiFRN@que2{nj$K@DVuCcIlvH?roI+iVu3XB0kw$j"
    b"NeF!Kd_{|v-H^({^^(=!6q4`RCY}^QCOO?;XYu=d?fn0&Vd89VyViH_YV_s%WFIA{?+p`Q+wWRuz2uYX4PCB;uD3S;99LSXmAA"
    b"p`56zjcs8WK)(2Z^mnk-YAvRmWPqVMs{lK^~gVuT#^UB%|>HgQsuTTX3&W4k4ThrY-O71McW+O$h#ZwCihlni2ejFNDfqW+~ee"
    b"?E_@`tBounz^={J?Lq{B=Z@qQp&(jM4vAB{EW^(5)9k(!~#g-^tL`dweGW_vPTN)!Jib11r-jZW<tC3G}VoIiTMyxYujeGqS=e"
    b"5_Qw!xuD0v$Vbx_4$$FaWC3yrv9~yoa?7)S*xrB3#ONsz#kB%c`0;1L%5S*w;9Lj&k>uB7E{J5@B4;JU*Y#St@;X3#A=mDWxZ2"
    b"9Degv?`@eR`Kjqe^yyulA+=>yE1MY%5o~z#FqL@N7k=*?PAPuNtyFG-7kv$>SBnvyi{+|16~W>POumKRdf8`0`A0XM=sF_f4dc"
    b"v?4ETND+|DY`_<~F5XFuz#s`sf7zRP*<CrN2b*A)Fp<xCT7i6WZSzE35q>BkFd0%MZK8K#bm9rt0tCFb@#)cKg%bRF87E=PMgt"
    b"?k5%paX-B0bROU<l{H`UQo)voLwZB=DAxbyek!wIa}ItUuA?2<U<S8`dktW&G#!U5DIV0SZS)sL$sn>45AbZ%SG-#*Z{?x#E)M"
    b"Iw|V^`1UfV|7+oZH}Li`{~xtfs23xQpdu+K?v>pE<ijNLUJU0Af07LDT#A(FyDKWOrV0!{iDm|$J+ADjyx6L7F5Eb?oj+dIj1^"
    b"u<|SSML4@++mn#SgJ#%id=<aQ&Gn+3vap*N&?YBUZa=Eo-bt?AqEweLEogVEJ$1k5)e|Abnz#_WMV;v)n*Io>{F0!E>-*~ipro"
    b"X0Zi86D@Rq{QK@@a1A<pU7YW`9c)%H~m=obZ1MwljQtP%m7v)EO0cwzamoG*~3t+rBy7EGl$K&93LQiB?ltI@><9Z4xPFF@;U~"
    b"c*@Cazpe=QeAg~dy!`e}+WlsGpgJkNhQ4Ap-B)}!w-y{NhX&@2a02aJ_hi;OiGnLBzn-vBELOAUYB_ec(}IBY+Ot#32{L>mw%p"
    b"H(O$A01JP-9veqXYin3|oPIE<%owk&OLs!f+eeewxXiNd*FVI#6f*fN^Jz;(%eWy?Tr^aDkD-~27&E30Z~)UQntb%?Ww6L6{3G"
    b"PhAA^8u;vtATMtsES$T=G?njFi)pty3}NTN!LDoMd=38$K&*ZY?6wBlk(#_#y&avQm#`?U}Z3V%~f(xA|m832P@$zTOtSa?9El"
    b"KP6AXurRHfdI@uJuLXxoyMFqA#1i)R*KjjvZ&GYQ%08Z!e9VIyEZsRh|5;TyYw11P#zs>ow6D&WVMrW=u*JZGZHQ49X_E|f5ZR"
    b"UJ#)dc2NPIkp1bAtG1<s=$9gNb0b@0eUdc6NBI$0155r`ZyQlVv2A*EUGnk&uD9@Dx*hofj~Om;B39&B1uzf_?5(Is7gE%wv|s"
    b"Xe#g0`q@YHbziy*y6f`8Q+22|PkboVB^PUgj$V$`X78y}Y>7g}QcD!fZq<#-UXYNx!xI}zMrs9_Gm}G^-@glIW_1;Dr|2mk>i$"
    b"f4#eYj;0^&XO+gq8u?E@vUJV*&%a;Pu>?@Gj^&#4ioPD=?pqr|ZDKjq0eEMV|8tI)v7yN|?|)~|?Pc%5gL>r;xS#+O8|M7IPb5"
    b"4?Y!03e4z9BPAOB^x#{I>`YK(>%X5mGj6kHnhV|sjQEUYP1c|{w_C6R<}tMolW5QzTGZmVE{W+sMiQWV@%}Il>FqBD3do53S|9"
    b"~&7q4Wrn#U#<@2sK#j;Sk=gj3CZdy-h3A=mIEvV0y8^MKFil9as%HIKDmZ`ba6M4V(vXa}ksLDzw7+M%T(CqHEkx#6Z2OyhIES"
    b"_ArEC93#4@;SGUu_&@2P(?2W2T?Z>x)16T8H0$SMMKRV!9#puw_M<Fqbwb41eg$U_vJ5Zf9vVH`-_!YM)pS7D*-7oqEdteR*}%"
    b"pEONUd#Pq1ksnH;-PVjNyA|2>)3BJ(T)#W5oY<!ze9G{7vO=@uIpt)YTUPbd;7_^rwh;@vdOeLPjoh$YyV`)nl($c|v*Z_-cPl"
    b"RP!ag;BR?Q4B!NRy^b7~|rrSV%*7~ao-@L4k(tW67zGV!V<x(zfzlu0k%?QIJUIdQiuwxT79T}08ZEnAO1@2Zx&Q4Mdn*$IdhM"
    b"_&2dSD;0=F;_z}p*$^j0g8cJf3v-jn$Yn!sp<2eCp3xtyH97d#UC8Zfk-fT^^|N@kSCrpRAVuZ)vm9*|6Cld3+y|)-9YYI5Tn?"
    b"ShIG==?(LKr!z!ngm{2T~KU6F9f~-}FQ;Z-;o#JcLMLE=ABFv$%P6{)yjFQFm0I8A_vvT0G-CwBb-V0V+)8l=PmSMv#(WkaJ7A"
    b"br1z_P#*mI@^%wd<ZBE<YCl6EKI?dIR;<cC;%zFQ|sXzXg08M=u^<Dgh<C<SOi%wSoiB#Re`uF6S)^d`E4~t*l@BCmMo~rOx>r"
    b"D3(5}{s#;yU;FiEzWo4lw@WVC=*&xnVU^9~rR(5csn*%cPM(E5E1h#nbBGE6ecDgAtI`W;GRgixW(V>Oa0$&6bg7HB<J;WGhL{"
    b">yKGFu%J#3Y?9XN1W;d+R9YwVmiA?#29pZ>cXrnA`|7$7UP%iygqU?wYcHc9WbujPx_wd3rx$CXd1RX_d6W|5L7I3jude8W$%o"
    b"R7Wx6kCs9=?nR&vsBlsSt)2kY3o{sL+gWV7@JxC8ycz%&)a++*T4$-eDD@|kCHflo-lzI2j>>PVX9z|Q__-awA=D1vXY=sicIe"
    b"K;!YoA&iN|-H+2!j`xNR|>!lNx@%cztkf$m)SJv3d(8{ee09x<W-Y=lMT&{KqrBb5$)rR3HPcfHmuFkeJr+yBIZj|qr7es;^(*"
    b"Nvy<cLJ)#FE|y*&C%q<(f~7Q|D^I=qG1GHd!5CsSI;;w;Zi+0Pyy+l<LBV%VC#?%jJ|LpJrtfy5UknH94EC$RrM#tJWg=86<9Z"
    b"e~Dv_Xs)$SI9~0jgz;AqoBfgB6B~0YWVgt@-yZK=M!1&GA{zQC(?)|8U{*Yfi(e=WHlfL|OD~~HAJ_tOAH?!KXri(}WrEtiat6"
    b")+LP0x;L7v(3t#!ln$!*)_#Q;CtMOb=8ANFIfd;tajUkakveQzj_ZG7hq_A)=(0nZ(qh1%M#%F)RN&SrtJsV5ON73F{nBpDPZ4"
    b"T4`H?6!NeP}44!kY@+)y)Kg0Wxr%SvfS5dRPM^P=WRQ=apBsPiMv06Orqy#bo%vN%t-t#zMgh%MY|V`P3O{`q%DgoF_(%Z8|Q5"
    b"kh3sK-E^T^Dmvi-mM*F(@1-6(9C70O&B6#=fN0!J3&;m<RUnab(2J7`*HO7vDrCqu5!co5Pd+WX~RZm%3I*;;vTTEe*Yj(q1({"
    b"3N-SvDQ|09ojxiOWt`+1jt4KMFcxTuG^9qPm9izPx{Kt6ZEr=1KWf@*he4(^Sm@x0KA&z-|+d;piWk$(I=W0*jNafWM*lN6OG0"
    b"+2@qX%t`_PaIPq=Q0>yM6*PUwSze{4378mrDi0bn5yq39b~Xa*2&`S#_M|7>ed5~8t7Fc45IBQ&VFKmAqSs!`M!H8O7&5ZzTyC"
    b"GTtW}w{mhI791t!zj-yEH6Xi5?&sW>hr7JCPg$A(2oVwDY)B}N$X++PV^9=Mb*7wulnPD#}WDB6X2l#gdYw(_~xdjL;Qyt<vD{"
    b"7LpyORY{C6zF1J45e?O{twzWGNg~Hj)rmU)v1Wj+0QbWJX)9$GESM&i8~v_SUVSy)Iw*2$S_f_brh`<@>}nd_L}oKWkb(u(0zc"
    b"I1J@{VYZ7GKRaHr(G`?O<viE5#Rf9`!-EPv#%Xdg>^pv!r|8UrL(mOC(7V5LD@3yFtP00WT^3bE>;V9$$X7?bs5R$EKrJbzgAm"
    b"~Wec<OxbuhVmtb#u9G&w{M-nFm!pEBQ(24)3BwzrIT9s88JalRPZv5lsS&Fwqr?2W0QVMm}k;+#Im1x9v#VwVxzT&*;I-fd34v"
    b"qEb$V0G`7rbi?yB#x3Nb$+lM((Jm7b@KaWq6RYgYM}%Jcw%RFWnJ7tMGPZdxeMgJ{0?z~pkh(u_?$ZI04mTM!f=J@QLge5QRZ^"
    b"%t+iC`Klp=7@WuXo}1VDN93eU3JkgG9kex)0v1BJjwlER`V-I%quAXc}YxU3Ty4DSz)pNOuzapLE|fXPH80oUqx(A7*0@Mn<^E"
    b"~L5KMABRAzDpBmRIDZ)T*vN$il~O^*OKJO-6`WH<qs})ZtQ&girXr>x~=nSoLZenJN!h%1v!*gah1&lcFt*j6Ud&oG1q<pWIts"
    b"@9b)ZO)&iPiQd$a-qww<(J6zw_Vx_I>|0(+TSISy(Wk6@iuh}|x^_v=+fJ-eVvd?cRB6s=sjdGwAIa^|hvE5&^C}%P2UNQhN*l"
    b"sz0`dHbP-tKk!K6E&Jqgl{I8}lj$Rk67VTPxq3&}r<kfyn#0nxuOu9iOd!&GAcvZs3vppuMP%TtlUgz<82zWV;p#mGudL&q=8v"
    b"KT=%@np*GEvDynyqRyfp0`cq(VNDW~_(GENwN}HMR|wxvB^G*a+MKrfTPcl-OFrE8wyPM!5b(bc9Qr4DdETK-tR(RRsW}fKZ?7"
    b"EvbTjFH3PqhrAa_wf%7NFu!^#4;{OJ?wKCDJT{!mN5JlZyE$Yd8~SzEv&yd@&gR-nLHJU5nVEd}tF@3xa{iSlySyBPGuv}_;vD"
    b"jcz^xQ}MNCtj6X+mo>}<yJlYwnysS-0zk|CEd?^BCDM8;jZ38NR=N4VQlam1edRk3``Yl3mq#I7tPvy8~AT~4oDhO!=%Rm{9Jd"
    b"vhETdjVUyL&^4Q8I(Z<B>)J?1^a?-j<)9<3P<Qn926_IEtzjnPdDc{%5k-9!jkFN4C)uc+ZTxQxD8aIDVLSh-x<c1u3Xk^@th5"
    b"4~hzgsNM4eFYNkCR(LDgpg~{6l9VYjt3gOg%}N)Ld=(hai_+dV#&VL^~Z<)q2v1gn?Z`?5P*Mkz~pPsIDh*Rmrw)5XsYU9p!S="
    b"%#g!TRb4hg`@3(EA3F|^vRBl&1ND#5mV$p~F(}9V2dISBM8jsgr2e^4^QDS-<eL<eN3k9VaJxiCd+w<U!u^3#g<Eixq+PD(aaK"
    b"3|YlP8_(i#srAQT887c$#El3VUu0_dE(uRPjRP6;U3>FCmD`Fc8pI~rYL9+H1ywYN#IqSy=TkdCFI7HW{(b?PCuCm_2x<B8bf^"
    b"Vqgx&9${bv^$)i;_X$Z(cT~@`r1$$u>m-mElJ0oIB}PVmkQ*TTDxSWKxzzJluh{r8A4mJ7Yoy?wMwv>GWkd5NGV+X1j5@>7QPs"
    b"%Tq&LpOGCyg%V~oVVTVkZ`KHvd!zUcWh6LvCWZg$oTOlX~=d`|g=GZ@!4*Mz~9ZVbHtr(>0<`T7G)s(TgfEVO!XnP)RI^5e|zL"
    b"yjsKiT@EjFNX$rjACimm=`C-gIL%UApwQicP_s^OXswMen2Ev#MNQqtH|(hq(ez5KOzLIpw+E5Z2^s=(X+m9ZKm`rfdmLcgzLq"
    b"FU1IH`$cNrtg$%pwOjc|0#|kijCw9TuGTjSLAEfqw5l9n)EFa~z6jS|O6qM9!Cv{a3bEBSav>Shi^mTm$6CVW!m_E>OriOy0nc"
    b")&v^@#$PK>}m`9l>l`WdYN-nOYxP7-jDP;-b5Z6bGWg*NW^DZePzMSGx&+(5oN_YaxMhXs=N(f{gxkSIg!l8(c~vUy*zXh50?d"
    b"~W1v_gy|xqNhOAK0hF1$62}0@*)*-ko%&l)nDnT;ZE)iwF%iu5d;VuKVKGIY&MsH!tanlBB@EKMX0)nTV!uOgoHt%Ad=9A$bIw"
    b"s$rkM0hxq1CVU{CzmhMtP;Z=U=Ug?a}=9c)-UtjPZCF+uUkT)d(z_j~A_tJ8-y}R{PvgD@cs%8J=MK+8$(EgdSUu>QDw|n8#U5"
    b"7@#bfB^9&H!r0hW0~)jHcbZ0Y$4Bl$=T8Hi}>kSk8vAw4Y@cRK2AF#SNPH>GIvPEga8v6cA6g_)3;`9|h-aS7%W4V7<V6SQYeZ"
    b"<wen|5(zY2@d5J87$FSNRx8&du&-T#yK2b!yi4zSaWW1`K29Q#LbDF1q#Rnk)D~zTpd7($XtotF*za|^VJEH3*L^?8bsj~2jSW"
    b"g%{&cd+93gRrI)h#+Als{6e5*0~lj-RgRBf|Zmfe3;F*f|8vF#gpPSPesQrR|<^q*tsM_uGX3H_Y?RDD_QBV{H%3%1UmJ{NFW9"
    b"^=Y?)kNUfEHG?jpqD>(Sk7`5e0Cd`Rh;?}IQtSZw8?kDH0=5;ga%w2OJvRBqke$nlP|(X1<32kKDwB#fpu*unlRVV^{ODyF@#`"
    b"TP2QJUy#lMRXP(A<bsyCehcI<7yOpGWZa|l+s-TS>)kz~aM3tOc%k{4!$-M20O4+!MxCWQJkM-Y>u(=38*OL7um)1>1!9S`u7O"
    b"Km&+=<E5DMdMwFUcy^M&s$nyXXK%x$E|>{BbMU9V0i3zv1vhAgU><!-*|?0aZ0T@iFTaGZ(Q5YqG?RV?%zw_2$tBUtR`7Z={wG"
    b"(EQJ}gb4E2P61{#9<wkm%4F-xy5SlAvxu}dfV6C<BfU!1QAT>d%i$*3K8oA8BU~w119v?jMC<&&EL)rKlVu1o&Df~Jq4P=&*&B"
    b"T-WcsPY%+a%PHyG;yjMAKBKnd=ff)atDK0){TE+{n&N^-2}ag{vtDFZSK+Wcf*3xuJj1dj?_q!KQjXK{M|DiR>iCQ{wNiX`~Qs"
    b"*Wi8zY?@G0x7jzrywk4MXBZp3`rw)9Sa2kEsv&qK7gX+XqW7ib|!@32j*(1u5y&!Dzbj$1J&8&+#+v3l}Ic-_+6&JY#V3OZbwL"
    b"_tvvui&1$M`Xc)akv>V=(;<*WrbU|aHY|Xb^B?v!Wfv5&hq>dNSiA$<fsO%|M=<`)L%rIkX27v>bdiZRD2&4eUBaR-W8|!sH+U"
    b"7YD&yPV@j+X)rU(St~)9}lPuY0j-j>3Z=7_>%G#Y)U{q!gxkxXO4-QHsOVnMoG=wXZ}w{Cs!Q-LuN~oJfry|4CNrhJHAeh{x!i"
    b"1>Fhnnr<af(-GYmYTH#tpOl(2!TGD76vFsKtva<Pv}&thf2$n*DklR<X*$t8BAu}<INM)7&vMTz>-?w*$4c|0VM=>UyuwJg>wq"
    b"wm%ZZSpyY#ys^*ngJAV~^GyNnAIoDBu^NV0oiT~CcZ?B4T7w?;pp<1B$XyZ=^x%&MpGlCG>XjyB+<ylUNy_IOqyjyk+3%=cSTc"
    b"H5JAS)6(Ql8pjM`{ZW5(R7n!_OL~*--mwxt{I9;pHe-ivG-Nh4!y2j51a_J14Nf4Ua55oZkiSsI~CRleuu(IQvQ*yYr^W0BO0B"
    b"`<FhK?1E+U&QwU2CN1Gfgt@rf+k3t~$;_Sin=2bzLWp-y)2>thBSnde-q(w#X5>f9Gh|5}62_5att7YYEZ53bApi4nV7Bq`#bL"
    b"-K2Dm|XWZnyuF8I3aEab0g*jHjBT(fYOE891T=YnRbKT2Bp_`mSgaWpZOWYitmhb6WV*2i7(ci?HH!Z<8CSf~UI{RD_VdoF!-;"
    b"c7PQ*CcLbjGKp@x_050KfJO3)0A9oKDc?jxm88Z`e+AyEb<-i51#I=hHG5>E74f``l~D0tEhohlgR3#xV&5U#k~mq{v(>bsT3+"
    b"v-g(&_*f!1Eqp_MM%ScE0Pu2n_y{=LH0#vu&>I46!tn?|gDK8H_^qRk>cLG4@-uS))Hzp$+cE+n)|z$Nf8fx)<o&C+_hEnxP#5"
    b"m;FTNu_5Ovk6iFJTn}KLy%wo1UnIJQY{4BJRK;7hDZ6Yo3e+Q8qmGaO8JEVg4tG2DNV|-y)ahAzE3Hhpwx;v2akaA@CisUxcAz"
    b"_G>{6KPbrQ!nB%ph#X3Qeqsmo&hp)3fsvtM&qCzlG;8*VW&L1h8TBS#FU8n-}r)ON#y$^<P7EJ}UgINR|^oOIIm$vokm97FQx*"
    b"8<FY+>A`g5=<CHZAgBf_KmElmJ~QYq$Vd7rljwXmIKKVN3QTLbbM+G@{-j($3=1qA2Gu@}C~)ogdRzC#pooyW|0~Pn2bZe^n27"
    b"Rxc3sx|V6nR>f8Ilsm%%$jwkcytBNWl5Q%_rHHMph6Zo=ooktz*mdfl%1^OCVcEO%^Wm$I4G6T$V!)*Y^oMG-ARXy#d3%`2?V{"
    b"8G<!a+lbRf8v<j@J!(}DDdhyhKk4EYQ8QV@aN3i!r?$?GN-A4+6)xH!*7O){E`1mFDSdx*|luNHUVw-nTv$OoJkgnE`!VFl@2j"
    b"#ARxd$pZ|%V(!Jw^woX3K}H)@IAIl{p2Kx^23+4MAIs1GGe5yw$yn3S`Q=F+^2lz6R9V7S2e76g$3Dmwil2r-Mr_nw<QC$$6Qu"
    b"2ZwVusvALCIWn))OZ*11D!lcs)^Ubx`@X-8nI|K}$w2<{?l7%cpkWO8fj$TC=drH!#T)db=&PQTbg-M<;gOj&+)GaXqxKQAtBu"
    b"%hp)d?g=8z2GoYjWX(x>;jXJcn?vH55J_6Op4mxw}ja2wQcpT0{jec!g0pNhe0JPL~!N4In2059s-#bGi9JCZorjmnBRP0n-<M"
    b"Gu|pH9?Obj?JnMzrzF*JiD%TA7W=(Q?Km|O=i48K@NwVKzaLFl{<NG=_AC`(l;(Vn#WDZ&EFYm>4C~d1TbDCTW&+o5<EHw}y{<"
    b"W}=G}jjS(+p+(WGu5C)mzD-d8*3dzavzI~c{rQ<C@J&-+N`_jz^<i6lAb=0znnu?K3x(*TMy1{~o$nke+OZ4EO$`}rz<Lq<Xzn"
    b"5`Of0_xQ8_GLDGW=##G<;q+=Ll6FKEqo%o75wg#Bv(%$OaP(g-rKvs&w4TzQu~&8=37>8$_6l$R!DQqy=hY}2OKv&IUKe7E@pP"
    b"t>fukrp!^iv6nWn6(Xp1pF0RmacP+jcG(dp~P@Zfwb2knST9iUVu8C4|%k8G#aX%Z8;B!_kH(MN^?d0h_OE~3(R4tPe1a*!a%)"
    b"@HG(1J6P;UI9o)s@SS)oyx&t8t<5)wS0$E_<5xhzMx=y3ue-s&YCtmH-7Pv9d7O5N!TgO^^XIyvh!E79hpKMU%UJOzI8hTC^?M"
    b"+u0o>d#)~&TK5CAIbmoVWDCHM_KoAmGH#Bh?W;F|;{tx5HBuy8g=)Dk5*8q!?s&!o;7=VcSJnXe*%(S(b})m3AMzyH<fZ5GODc"
    b"K(^X=rhT-2On)O?xhTMp*OKDK_b)X@&1v{{N$Z4Q~b6xA(5<Hr#9(d*dQth@|@M5dug_lrn3xzH-@dJ)mOMvLx(QIf;RXJtWFL"
    b"pS19H`YOI!{c_@)@SNb4o+r?Z_P&e>~LY=NcojeFS<XV+^Y<J%($bH*ta0~y1S}-aF#Zxgv<dT@m7EU*t5%F<;4|ltvqaV!pf8"
    b"{+yQdR+PT?ESVs;$wY1TDxH;e+I<T^PoD-;jO1Mg_uq>+f$_;~b%<Do1wX!E7J^fA2V!2)JQWj`AZ=&hCJZNB%;qk~3f6i9(f<"
    b"<Z{i3z^}EG{voT7R@LHN{gF)>jo9o@ranP#nRScBof75O$w+7*xy1U9}T<l-Ni5aA)_1nyoabwuG<&n9X9e=PlI*S?89R?RCwX"
    b"aNOFq4~{2KkKA$6BsUR>o^nLn%ZloA=8!5SrLarQxMR<*gK{rXG$SgdoRSUuow|P3nfP5!cMJ$tlN!qLFa&(6)@8ceL|aOL0ZU"
    b"V|Kq)F(ykafsN*EaUXf##*w#^ehUVhY~iIX8iw?H2);A#x<3F=IXt-?{Su6l`;8LZh_V3}DnR(j4u?Odw+!(?sSrHLSWk`>5tL"
    b")sLQj<frKXtZUd^U8bxH|ZEl&_g4?i(+Lqd=(U&tAwOJd;kbTdOZ2w<bMUkjxrb9lIAtDEg`_YNc|R;Q3P}eOt#T+d+(D)>DD|"
    b"M^0;#v9L*!)Qmh}gr;eeFDdk}Gh&bBIw!^ZqhAyIe6{dmeT$8%5#*4_~-K+G=0_|5jCS3@MN=Kx`JGiExy%b=`@9;uW?j<1~ZT"
    b"G#4=$kmnSxVcrFuS&do~MQ-T6cEvUG509PTi1GIp0>z7)9FeoYpofoYoB5YJ(dWm+cZGk2+u|P~RFVOzkr)#G0EnJmRKhb(fbN"
    b"l>V;3!<RWnEA^cyWqB4bta{2&upjuQ;a&h1lOERYky*iR7bXQ#XO>&zjdTp#F?p7~z`N@4ql}0$wJ`wNr`)8^^r;$1Z*BN$l&w"
    b"zf*I?T6z1m*781*H>?5Kpbq8T(<SRm`U-ot#{00gaxC<3$wL{godq?bsPq7GlBovf_TEfnD4=1eE?*1zbY7O>H42!}72yRL{Mm"
    b"*XE@<Z-8grz(3Zuv(+ru_4@8o3`zcj-S;YU%W>O{QK5;p_KIyYhA?+=jDpmij>zQdno)~*CQ%0nJ-I9>N&6;&xO4yCl)6F2U+O"
    b"cMiB`B2a`(V!yy?!DwH<PT4;Q2%ASRS6_z?~ZNRk2KFVdJy|BK3kEOtKz>$kN+#q__oia%-p!+H9ezv{T@CiD{njLL8Q+U%ZXq"
    b"5p&N;!GAD(4Eh983?rIU@`-pLZ*xii(um$E82Q*6I}mXx$M(YWw@ON~gt0DeZ>E?;~(6wTD*zV9dEUUt|2yDqigb!9&uYjFnw!"
    b"oJU9!r<}789q^$H#azV5(ArC{)EglbicB{MbH;NcJyEwZK{?R2^?pk7tk(HjO+pd4K2ajCSkNtZqNJ&g8ng2d^pQ#4Hjv(}>x}"
    b"`XX~uT^!XvHoU)~=Z5BSWHp2?I}9<hA6^TOWS!~!d{jgDj4!6(dVdvOC_o^3oWH2&HU)~f*o?+x+T8rF~%->8%3SE2gk=-J5V2"
    b"_aO%e@bxq>H_?j0zjQu%)d@~>e-ja9aH9BoVXAS9PR~om97pQ(k<A{Z&2MeSAbapDi_otIRkxvXi#--pd7yHIaJ4A308#`j1)*"
    b"C_I?Z2XgodYhl&NhJ*zhYVS+3bAgJvZzCXON-os7f+E2}9rUpY6$j*4`(cgj|*7LH<byF;#CW#;5sWzsC%`Wy`G_?$l^vqZ?e)"
    b"y)#t;bzSct?KOcJ5K9Q+%wG9}u3|sKmV}BBerk|L#`BMAMtMCBEzDuEyvQIgc8wG9!2Bo}Pf(RqyY;xE_aQ!&lA9QL3fXLrg!a"
    b"kJxN56#u8TpU2Yffd%IhbI4~6-4Ja$0s>u5R)GtQh<IX(eZ^@-iwg`lM%jW1<qy9N7xdok-dISHs@sitic$VzgIx{|=^f~$5bD"
    b"FJg!S#&ydR8t!FtUn*pxWBLn`&RLP1#|=i;x?QTJ_B$slQ_VR2_xrB3|7i<xaaNPl!v#5GDE){2wSNGEadjj@nr>1F45y;UL%3"
    b"w|s`cQ%`5@>>M|p1pXN@A_9}2cvW4<;B<$7NXVwfVhj!8sw@7A0D6Du?nsF#-Zfg6)SE`Gp|BrYZQvZ$dI$>#bU@~z59Ws5}}<"
    b"}Q`P#Q3bD8D-1QJ-Zb0577kiLIN`Lj}P@69eF3}sziuzC!s6UAYa=SWB+NPC%)?TaLGUupmFJ?tiXfAgBsz(PZJhS;PIwKJgcm"
    b"{=J8P`7wp&y!Kqdd5PP5C%bB&~8(tH#FyuF+(Dcu7I&{z_*tH390a8O@5QXTCw5#_ih5T<?)ZdDL6c-e$5}*jzZD5-;6<^io!N"
    b">;R7Cuhwf8Zbo7Lry5+dMfw!WWHL_Sp5-=m6ah+p+YnxoB$<r-E(;sO3qcvRv$iuIdvVN$lKI%9IVl)kb^X>h#`BdEdVX+_VF9"
    b"y~zWSZqb!;5nK~K|jHMIS`{+c-~x+<2(<`510w_H6YM?1+J%IaTD+xL3kz1=Hc0o_tG*ujDDctER|N@aeVT`wmss?n>=?Xt+A3"
    b"~y)8RLllhV?EufP1jCGOK!F7cWP-@U>7`$N$eX{n2Wo7`$kp$i^vJb6eQG{EOf34?q9f%XGvHwWT4Fbw^F2-Vb8`VVQG9TB{2P"
    b"_W|SV1BB|n#Dop9a;JlnaCB5LqLB$UuCf)_=B4UuvRvCSFAPfs^)aP}3Q#+C~hywB;k(9`#iaPzbtKM;Qxt@Td=?Fm<{DXI~Yn"
    b"DhfJ46V_$P|smlveN8ecK=f)QrUjef0jvh6lEE)ads#IlNpk?A|)0@^K(ytlL8wc+@@%yD;~o8b7pb9I{!%`)1NZL_hBeFyCrp"
    b"c$wruZG__~h>MPt;#a07+Zf{R&2@bi#ZUT!#&MfTgRfE>$z^ietk=|_;xq94>p%U@zcvBhnYG`uZf1LpAI*dD;Tn@b*<VA>Q+F"
    b"~mTR6t+uYuS$UERjyntry~!;8K%J@o0C%`Lla>^}7N6F=Z>pY1CPl_A6VwkcdrTP2k;?cNSY+r)MM&sF4>s3%xm8kvNMBbT6$#"
    b"#I8m%&qxNQ4$0rVECtg(WKEYJ=)sUZI*+TwLmsVpl`@gs!Cm7ez5Ob-2&iu&L*j)Piw}XB~_0~X^uM6xC}~2<1$55BqqEih&3H"
    b"D25H~dR3=@&=4)(DkelnW^%d2`_BmwiJE#jovGq4`QYD+S2`oGuihx9bj>*baK%tS<pg$>lI><o<EicoM$bRn-CRVs&>o&^51H"
    b"Ts4f1C;<wGdn|E%K!SfHp~MO>Lo*(I`Mt2=c_fj?T)SZ)&HlRWe;&b(|CQa1Fk8_1fC1sV~!F&BT_)s?1*fIN4Gm`Zy)Idzz7S"
    b"N-=|ajtckAf~suCkSB1Q1w?{Ml<cB_viWCS8%PW&5xrA*(6}bAH2~l`Dj}W!h16pi{iL|NYYg#J+Ih5fiSIc0M5(~bR>#q7!Ex"
    b"E`f8;x}2nx30U>94e)4Z0$<J%7STig2z@W^C4CTX!Si8M4!R!LJG88CS?RVeP%^>g~`?fhJIjb;*M2Ozojpx_B8f;Emh)eOC{K"
    b"fm{49mT9T1)odlCsg|iRYu9hObmE_z!&3>;xtNbQ2cW5FVzCqv%|`iobS@VVHJ(KLS2TWX}W&s4f|r=SEXQTg@J9Tm27vFCB{Z"
    b"zUtl1KEl5;j`G}Goj5>vI9n=S4bJqr;D*b9HSe-n1J0%-DxN>pGOLk7p?=<Xl@^$1o>ImCRiuiQ0mZ(v<K{}+uS7z}Kyc9g8nr"
    b"mZ^PCF~?iyG}x0R%Sk9@vNbN=Zd;&LxPuT9cw17nrL&YY!D)vLQof@P4aS1<$#7YELlMfGTtiYoQ^ohh)%NzU@=M+Yp0iae8N2"
    b"<)>(=ykYhEkh*gfIsK5vd!OT5unCv5$ul>#12oZo%4h4yUSQ&T2PJeCn@q6ggp!(NFx??ZPlE$e{-f*#ifvp&a2iejYy0r9DHw"
    b"mg3rqY;zWi$5W{QK_v>aQk>(bDxpc|E}w(;&UVa#~h9zLzDm#aSq17ErmTa<QCdFTl|36`>VCcr=hn@3@wM_;j;HPqiS+ldm}?"
    b"k<?+&+oc_?GD1#xrQ#Ts{(OQs>_4j^Ph<cvml^qp)S3=hX<gVX)OSEj(Sbn<d}(K;;F>|ahO`#Uq1lEmxf@J0V~nki}zwlBPYW"
    b"%W?Q{RI~Y{P8m<Htpt&n?2~j#U3k4yoaFy)E%Sc1K&CBE0dVJUT9mZEA&Umz%IxIJsRwOxnI^(A!elB`3bSE{KXI*DO(rV+FzL"
    b"JAXz=KU59sk90hPRADqLD@dI_k>vm3Bwe*trEPA1XkXiVzgM<)P^JP8FuZXIe`8pmq869nfqR<!-Qrc5&jxT}z+zlyD<%RK8M)"
    b"JVhuR=B`iqUD5moRBslHi&_<ruV>iMa`@w~r+2gWs#=^0LdCa=2QCB-hJJL-2~VGb!;A>DmB?-R7zO)Mv!U|U*;6^5HSm!E`pP"
    b"%CF2c`T&Za7F-dZ54QLLN^b#~_68Ce6PPo8pCAJ14tXMT2i(N_H)I7)BQ90#aBqtT=2MHP(awI-TC^h_!|YVG)ySFksKfFOcU#"
    b"+ui_N*$5a5V^S=anGkCA3L*(3)ofh1IU0d`dqTet5T%7%I>|W4Qd>VQ&h?JZsd5xEMKXMwq_l-c8|B@hr85xmJe>LS^x4`ub$d"
    b"D_J&s;JVyE~bhu(7aw{K6-s=wT=Cl>v0QXpCVt1tjPaP+HH1sHiV!fyMZ<&p=wGMVU@DQvUtUJGGqb{!c>AGtDSBnyMSogU+fs"
    b"9E)AFE&4+4)*7;-eEXO+Z2c8e`!S91IPUpfc;;JYDO;FqwvFT6bCIx_-yc!ecotQnoxx=r)cTM7|w_xV6!y(l>NzD;sWlT=@W~"
    b"QZ&O#Tg^WOFtJc7D%8|zgwZ0SnN;&Ey<`ue9fig?e?&G#4T9Q|+2Bd>D#9r3fXuqhxv8}+{I3@)-HfbAY308jckWm%kjr!@EQ%"
    b"WM-Dd5%htCR@;X~I`&QcBAbv@w)vSJjvWjA6YQDGC+e06#_JB8qDQ(O1Plqt$wZQ<XvmG>wLC%!xt6)7r3Y8b?;BYOzr%ghFRK"
    b"z3zNM$!DwK+<1(tK!c!#sr3}C$=wNj)f|7y>!;8x)2wt4<uaCA+HEuW-n#O#@>8MO_uiRCE7eQZ_TN##(HCkc}#{WOR#3s`h{%"
    b"+1J^p&1A#|p3L<>XPCKomsm2wjkiA4m2-Ds{k?rd(s#(QfY-Uk9nzj+{+#qA6{p@gpF>BL7?xUSPdMB~(hcC4wIIB`Pw0k<k@c"
    b"QvKb;HhOlZ-uF=KtNHoC^1YLZwqG$YJI({yesh0jjhA+aa(|9eYgHXotSDKhblYnGV@Bzv?-DJqVHwoJK+=s#W|INga)AXR!Ff"
    b"+A)Lx$Sd1d&!hT8y=wMZjl=t!HG|G{b7lCAoZ~&jS_^>PxoY*XHgyt-?Wu=!$6-3n*P5*MviukYXq!5q{>*~<38@qLs9JL7IyM"
    b"&q)2J;rjV(5c?EhQyA5Yx~(-OG53Sp4f4j^){oo1a6K86I`h^!k)`%Ry+JY4;ZIWnlOTgODfl=Mk9pJT5j2}DAYa(4#f?bzRKV"
    b"*eZ|X^+lEKta+~Yd+Og2I8Z4q}yp~G5We3lFJf(z*mno<2;_4QCG!|W7Lshx-1^(tc%dk;z5|WI-~|n1Led|0CV?*O1cLjux^r"
    b"Y46>a{+J)0<LGhzRTj;@UoYP>$EGe4LwW21a&q_zy<EJL+0IkNsX$H{QErHNXFhEBqTQUZ<m8Qv_P0GN1bWj~EvXwluobYgpus"
    b"8R%TaEW@HuWwT2^iJpOD;h`rrC#xO6?w3^w00V$3WeLuyph}ND$08HhH@|0h2n(8w*IQ!%a_`HOq31Y<jl0TkA%;s_Wjn3>>k@"
    b"j1!l26GiZbRipKA9ka|fK(Q)9Cu&WSfww6DDo5dTXQa61rfJF&ozf%m8l;Ti#6^5NkSe~0wLh5vpwu91d7N0UuQFEOMbiN#n8b"
    b"Ep^MVMY4>*hzM=5<a|JU&u9fEqBy>r%FbDSN-R15Z5*s$&DTD^6&+qpz~G=X^1N??V0O;u)ZWh6_Lj)98zT^g2Y2OWYZ0V(ICR"
    b"hiKlwdfs7n>z|rAU=+Yc^$8}!jaP;MLvbPK*fRTgG+jFRjIuf+_=B`T;5nN8;&R^YMZ=jAS@@-#`Yxzrl2#?&jK^S#4myWxm}N"
    b"nYG&PAHB>qRb}!e_F!`+`G}j;l6Ky%Qo}Dq<mVo(DJEcYY<LwEsBy>aw#tF@ltjhwJ?e;zOJMcuw`zTjysbHi+xwX3MrjULMv$"
    b"M@Oh0qRlUeglRm3r|lkNQ#Qtu7NgwA!qe$^%-3kggc+*X@EcV3uZMD`m#)^z+5%DVyNzps{7UfaOtc-dkftmJjX#(~h|)0wiX+"
    b"&!78|Ehuxtvwkq{n7u;HLQ$H5bz`XKEUzadV~n+Jl!4Xe@3dtZl(*g?dpmwCub-7JCpP_d*>RB_JKWIos$#0Sf4@pvI(uztH}D"
    b"Xs3fsp$&98H3+5{YzVV$Eo^sVKy+;DG7pxQwbunM2@dLZRoRbRLYzSb_In$KAoJ33EYcXg59j@nq$blgFAM_=Me@FX`?Wyyi0S"
    b"Py9JD<D@{GDnxuKAcj4?8npXP_M1>$p<e>`c-O}>iFn@DV1hp(2XX<o5O&TuT#u>-!iTKI^+YuO<v5tw{+1_RW5LMcFw!(r&dq"
    b"*8Urgcap~OEUy)SRdBa|zNNX3Ob9EuVS8s;}T`NUviL-1b(CKLI4GZW5=Fb$bS~WKff-OK;hoLU|n@2~C%jjsO3Q<V$o6X_hl@"
    b"_3O09@#Vc9fnmuvIn!2HqNv@2hKKZMC?at)q<{5%VX)(wU&kM^meliv7o?mSc{#sq(+KR?YBg?4WFiry>Z5m^Jl&>&ej;57Q!;"
    b"?c7&XU$ZQMRMj9kk{vh7gVWR|#DLqfA5VFJW=B>mwc|{!y06|{oM>tPWVl7>$yw{EVRmo!)EWr+RJ7#5KriYLS9}=<pRQS&<zg"
    b"<FKU&tJ>@W%#Ws2!r)&D9bc11$Gr`Ql_h`enJ!=3r8FV5U*`CZR4RekH@oF_(Gsyby9a{Vl)`N^;g!IP@>(ou(s2ME4(>H_ht*"
    b"<NFFcng)jcvpH%^SBq?eyo8eUPb-Jz(z7gLqq=XV=vO0&lVsX5fE}o4;|W^Z9=oVh5>>_kb9K~`Dv5|!5z&=uY@fpoLQB*Q6F?"
    b"_S7&2!AiigZ500O22h75brvDzLTh$o?M73Aw_jbbLScwgzNz|wDvy0?5_*@-}!u**Aw>RU4_c*(FO@Z!?LL~Lhri9(P!LBwj{}"
    b"d0ibRG<4)_oc-B(rpCOOch8VL~dT;31;Te%q)B4MX40afP18`ViYFmM-UR-h6aSK*unxde!hdgrRB#KiYrvH8ksG)X+UpB@2S}"
    b"T@3$hi;)<s^VTH+-B8!s>(6hR86=k^2T)mNE_vSD40tj4Fcmwz?R}S>;oV?5RXtn#n6$lo4$2&HEdwgf-;k=ShRiGhC+Z?EA0y"
    b";EWj<T1d`E|ie^ngVXLeRKYwZhYFAVN2EmNQr>NefL+Qf8pVMqSe9TtKv=IiLBSoliGZBwYz+N+5@DxvrAOdl#;8iam!><Tv!j"
    b"+ka2Zg}6F5Y)+#qNAt{3CMGF33Bu+JXx2I&Z7m);~q7PcuYpln`zuJbFc<vmVMQH+Rz{0@zs`w-K$Rz3CdyuKlRhr>uM@tEew3"
    b"V%i*dU9n)*V6@C&=iJZ{(HQYxuX=|$Xm`#j{RltKiBcyn4Gaks#v5x*##IxqT=eJ4@nCo6u`5MI_Z~h2F7rE`L_RF<&RJVz9Hu"
    b"X>zP-?P3g}iK{ja$5FD<p|1j$~?#!W0bX=ae(#7Q}I$@W<K<17u&UnGWzZ7QPdaf&2JZaHfV*w46?P7nKfOJG?z(#cIQV!AOX7"
    b"lPtc=#7pT4+L9*J7U!x$Ps4-ImIotuE+Up;2t#3N?H0O_XQiD`AIJ0=op9JEr~_C^qCohz<%c-QSA#CE9ka^#wa8N3%DvYZ7R}"
    b"5Ti+iur*wI0K4kl3H>@1MCy2qVLRSIWT3G$$Z4Q-)j_4}I^sQINd0o|5*KSvW5b=+3)LIK0ssg?lqtM0OM!5TTQyQ6PP4rQ}1R"
    b"7jjksbAxc+4VMB?xpy-gkT*^URfN#8R{`#R+Rf)9<49@G<o#(S;n}!S@p5N1_pJ^`s~0fI-wn)TjUu%s>3W91ovRx9RmP>EU~T"
    b"!x(e6Yjd{sVhvT#T6z=JOB9Zbj3g}!zK{~L47I>DNi=14E@iLBi*>e%(UCk(JA6Ao&ua?VNeH`c85hx|im4JG}Z<wzT|Dg(cIt"
    b";2IT0i%!rx392(r)XRz@zhjYiYp2z51$;h=3{A)rO6Nok$yso&8_S>CT=45v*z4cWoP*ByHv8x4?W@XQfh?1|P70X8Yy27?v_S"
    b"lCsKNKAiO|HKyrWBzLHR6EWX<0gg_+HTd}FqTiV%R0zi+n-k0<^_bgSg^$h#TA_Z(K{)wVJI-~l(}HYf5rFN;R`K=c?&|OYo!L"
    b"%d(p_qNtwd+dkglOPfM7Hr{iMXC`0YP_9r?8~PkvSool=y}qTH^p7I+2PkM07K0l!Uq%>1qn(dl;A2K~Ct7I}$vwr$9Ds#4RVg"
    b"O;DAd&L&qo;q$IXyg=~HNNar+pqHjaO6x9f*w1B@+Dn7aAf_x$EXLk(d^|eY7iB`D2Kk&i)8&BV1wU+)Q&i|X8xY5zf>Z#3jwY"
    b"N_hdH*#wEz#t71_G$SmfvLHPsy!caiWIYi|KR57wL4-HjQZn2I!Q|oMJ@>uh?6cXsS;Bl<F()Vv9sd{)wKuqZQ);x$~HrVoX+U"
    b"r??@Os~?egUG93!i(b>WW2eK#6C`a-(TShxanPL#i-k6}(()gSJ2Tkrh)oD|cRGtXah$9*s({_Ul*u&rbWYw>U>LV|hwj#C?64"
    b"@**8-gc`>8Lc;24j0VJ|@w!(Es-rO~N!2Jf{EP$X{j4EfwQIMPUA>j}mo7~G*OnRz<6cJFAMS>(1<i|)S+{m1`{Q|+y=JHKV7x"
    b"SiB~R{f-b+&lDUm>LuO@M??p*k*7|Bzig6UY$Y0k0v7%xvEAA_`B8?N45B`p9oJ3hM`%)rVvIp&(d$z$L!OEtGmhp4r9dE1mKP"
    b"OHU~3$`sccDJ?IRU&Fxfe{fz8T4Qw=~h!*So62WcB|j|zU8vcMr5aW^$O?|dt_`}CEm4)fv4_1Xu%z4+dc=k#*Qc8si?9+oFoQ"
    b">TMl^*4Oa=|Eg-R{YBf@aWk%6T(XZviQ&(}VfF?*+U7=OVoojb>yj!wJWM5AGrcHUeE9vvBW<m3dtUT|C<ISf2s8gQJOGUknx)"
    b"1Y?6*>6<5=4<apV(qcLk6ENX$L2?I*{?p;&^fy1Gz5`MLlEl%w|D>w_4FsdzK=Q%bcOkojIu#cX_$nR-^r^jnC21Ayt(e^_XVi"
    b")M~ra3O+L^#CS?}*FAvm?KB!fck<}P%qA2Ra!Y`a(ka^zu-|(1%8lw8h}`%`%0l6_cPhDsCEI{`udx@U=i@SPK56qU$5ps6%dZ"
    b"we=ye)N(#m#wK_W<Vu)wz|L)j~3$TRAExcR;Qg{Lw%>L$-F+pmM*i(YhQ?B2O9?xJ(=e8c(m7X2|Q*cjclp8wOLH^uR&yQA-EG"
    b"7G_&U%zTR1KwyuT#H~fug)q_N`c|n+8#CH8f7|gQEj0BGZkC*I-p<377$dyYco<7snV83-rz(*Ptkf$=ZrE*(y@HhO0eB4iZh|"
    b"{V4tPnGCyV36;%yWkt^&7OXyh+gM5luPmtSwbwt4aH2GpK;tugD-$T|x8x81L9s!ChZN@S&tI5-v$AB%3z}M>MY?GpPRb70o>W"
    b"Yv@85DIcBgd;cZ`R7j_o`zTjwy}+ZPK%bL6&@7drUydUaS+2_IFj=#l`lj1o!M+p~1&@%t#qu#Ldq$hG>v)PW^6<3T!6DBv+B`"
    b"ES<X}fZa4_J?L&OyhbztC~AVFl7<&>rmMj~4Yo_2x$8ojC;hcAch@7DnR#8x{f$?arx0dwnV|j`^EJysDYL`^r(Rk;%HpW85!e"
    b"zDVGT|jwewoZO-Gi<Of`z@E}c5fwSZEqDLWUMj(yW<C|Uzxg7PHob|iYm+fj2lxdi!wKDqH0fP9F7sc%;G>A0>cEA%Ba`qfxpL"
    b"6Fs$XmElAfOOGw_)co?ux3Jjy=#ZdAD|v)QtxVva=wHk8-vA3rBMg$v-5oRmU>D#21XndpECLZxN;e-ysaJ)&66nP@MBH+&^Ui"
    b"OUx1cz8DmuCkG?VMDM+)v!-$se3m5uXCsJe1czl`8Qh#s75Xw`1^=OdELBFPZJ|{}uELM+7*-P}~Yl;V}G%lJ5+mMFtT3Edk^l"
    b"v-gc4A*Sp*LY83&awQS97_O1MAK&yu&uv9QUIRR$P|AHOFeZHTyfez#BmC?UXJE9DfN4H#*x6C^~T=^w%VSNGfmxnX`6eu589m"
    b"HA<gUiSh%<z}pIkKmccMw6R`Kx~&3hCZc;qf+*<MvL6E!)b$(@nIdi@4%8mRhG+t?yo9A*b=fc|boABLW_%1kbqf=S+*fB^_3O"
    b"ZLlwc`4gy5DlL74IG^?s_qO5e1RC<(<YTkM1OC9B22`s<|MZ;d1yvQbVREJSi^er2S*9dh<u9nb|kaXRm17$SJhg)O3UsTrszI"
    b">bt%vBvd2yuj)|{Pm7EfMGjo>uUsXZdTGP4wjJ5r|5AFJ4YwGAkZdRxypa%(e<=dXR4SH)3@z?*Pd8|!tT{o?5%mWy#u*l;%yE"
    b"xYc>JzOHD|f!>`UGM@JRE7z;$3x!YFL7`v!$8E^5hrpugvYCga7QLHc-jnc>DFG`3l$zncl&$6BF2=udZdCKpOIcre*^u~~8ZA"
    b"|4|?Z@V#myw^H9e;e4Klc<>s;l|d8SYv`PU%w>t-)t&5YecKBhVnvrZ~47cG0=%rJRp#)J;<7tj!d%K!gM>8I01JSfSp0wN(Y0"
    b"@=;LL8#&a=tUQ0yFW7&(a>?<IhMooceYJNo;GnJNtHwCyck}uzqt_^FWb>LgEguf$K*M>lg^G_(0#MPp<Ga7Jvl1DD>1j}4Hn)"
    b"C3rWM1^a;)+1#EG+9pe9C~;hy@$FDWzOE%l!!WJQBtFT%Q?o}IBqQNV2s^Jk6F6o1}Y*VanbxOKQMJdt6K8m8vtbB;B7SfW|8Z"
    b"E|Cia?}*&i+BnowTnwq0#@zYkE#uqe<VBm8>ixu0Nu6w>ToAQ@4e8ll>c1HXkJi~%$<4LS1%|@XTK~#<Ps$Pw(@yb_n<DXyOSH"
    b"AS+VF<R6#=El#$w8+t-OGS|UeDKcg1=2&I$>TTLp90vZqA?&!}^lb08azUDfNt7^h`)P>9kF!rYg39^B`#@Azs;tiTWu&zBA{("
    b"_BAER*Su%S6K+QSJ}XUSo{tOTekTUZ!4;VGcQNLo*1>xY-I;^|q}O+a-T*zvTw~D-1j630LAiI$@i#_$*Z(p{bf;?Q)Ds+^S=7"
    b"T$xVTFw60Hsd({juHV!o>PiqaL!&nE+mOZ9E~AVxM0__*xaBrl9UdfSky2k(H0#)VhmN#6h%Z1IeJF27Ru=S?@YIK#3g=sAl16"
    b"Nj?|kjIUd#xAKOH1<w#nGL6TNRuZYB2@x)3myU4bJ0Ko4MdS3QWU0PVCr1d69w;kptxYqFK?&$R_W+J27mMzT6NAphjpms}Tbd"
    b"d+u#jN{dh`+=Yw?ipFB>Kd&&)taKY(G`|Y6G)b_j6L0)bxrwANk$%*W*7D-x~E%obmYwr+#emj`7BcgQ!K%2Ykmsh@`CaO6~<|"
    b"ri7eXa`&JLb@D7ieY00<P^>^pi%EBscab%3AMO*Jg8$B5wdSzU)d2uFjNVza>3?Z32w$F5kHu@&$9ftgEEQcxwdcWnD{S;9;EA"
    b"J_zi`B~3anF^;%}(>Vu4S@e|6xAWv2_8fvmUF;^}?puZATFnGRvZ$rUJb@uNH3s_28%gwQlxc#-?-tm#4<z_w(Z|5e+g=sg(%M"
    b"xL(3nNkqjc&XE~Q*u*wpm6ip2J?Rce+!;LRp7EM_mr?XjYQ|W__t`tX`}GVfF2kNXy9@-hv^{1LGm*m3AZ&L$aQbVPi5>XaKpJ"
    b"<?>UO;NY?k`1vErHoDpEi^?&Yz$lTl!ja6e}h#z%rrZbh}+JNuzvR$B)YYoOP(t&Gous2cb1S;8Ygj_aoqOTDv3!Zl2un*-PSY"
    b"Z(-kCj^w_>-GM3i#|bwqt_oZr0={}3U*g}>Y6e`QEUREvRl%LE784Fad(?<uG7}SRTBnd-kf+QFgw#!2{p$!ZoyKUBt&+=u_h#"
    b"Wnz=+dQ!*zk{-Y&(aCKgHQitL))hdJD<y3dK)+;p@WlSOc!L*@a(6wnGtmQ>LgnoA)iJo2ESq<l^shF^r4=PkQ@kr)e${8Mf$1"
    b"TDj1ey=ItrK55TFwCYr(`4rt)V%`QUhq9F`UxJMQP;4X%Nk8TG7=RtJj*2v_!&&(DiodB2{VJwu}S83r^m;5f0pypUZN<PlhGd"
    b"F`>NzuH@!AUmfLVnyA{Xw)kJw`GDSKHm}l@G&M&zmCEufqL@jTY4w&kh9?Pa20Hv)0CWeHzsp;o7WSAO{aVFp7LB5l2DqCozHa"
    b"q&cvZzWIwgiAf{bJ%8l$4`?%3K$ApLR&P^25U={QyTuJpxVWB|03$pBO~ve#Gy6#4EfW$dr@^H**^BNNQ`w*<Alli5j8r8-Mbb"
    b"l%H&T8p_R-NhTB3Y}0{_dVYSKW*<k)n#B?0~xJ61KrSIj><+Lepko0jxv8sBX<GUi=zfVWwW~&HjUYmsxWvbflVWawh9M#t<z?"
    b"&cN2JbIdcjSeDkpnxrfxCvwxYT626bBKVQvB1cCM~1m7Jm^<9<|qULqhvtx2D+u_q%R`o7L<HJ~>P$Qgvsc7$V0NZDkh8^v?*1"
    b"T}iwVfC{+c%2IFT>|j3pD6&;w_>dV0DEJC4+9dBh|>&*Y7r;j2j5kn!2T%)qPg%`)nQQ*O3jT@OGY4ZOr5i23|`OpSi3RmiSJ;"
    b"?mL^<+v%={tK%@~EiPDfNAh-1Gk8WeSmmYNTvg*J)ofJ6ZKO%nM!4Bu{XNdg-Q{QnG0Sx@zFf|%I38Q4<me)H1TkRT?Nk%UZ}Y"
    b"7+TVK}u+p^w<%F%a~W5!&bi10FUxtXEb>ggy~G3%>;{V1ef?@0>!=7}t5@0!(qW#iWsi0Pe~N65S&i&^n4;)DB>^ZlhgOTV?(D"
    b"puXl32{GF<gIYw@K9IkMUa^N#I@X)wh(*mHT@H!Zq_SeWhY9opt$OSu}tiiMd?}iM}3Y>Y5y`BXwA@RY(}LJMC_dRpL3b}Kcxj"
    b"qQ<$U>>EOk=P_g`U50B-iix^rpzeb7&d~xEfi!J(6dA%+wlO}4e$dwJGfW3FDu`7iV1g#yidemU}Th5wf0Pw8V2Gv=Yklmptsu"
    b"GzR9x|T|sNeQh?%fes*H@;9^0!_Acc**Z#&Nkh>%-<y?|NXI%s%*OoiaOHSlCs^@Z=<_;xkigq5Aru>V9*%(`s=j+wL{3v7<Cy"
    b"Ghd~dwFX4LD>X?Vz3+;H*f`Y-VAj304PIAComXp-;#E22)!~J0+jrOet?tvf0nBq<WM{>}M`QB5i<St)ZGp@pcg-SXV^u?e=0{"
    b"O%<3(m|+@IRN!-Oh7X9B|i;;u@fE|4FE1_}c|mp{EfmxEwW^3nk&qee}4tvL7qVI6j`?Q7~14wH0$`2r$MlRq^ImNTV)gP3-$^"
    b"dCt<7p#607}lL0le9`|C97c&H<!{4(xLg`^^=Jips<%l0VjUzXnQmfFQZ|(3zQd9voCh>Y;XjQw`3;Qzb=fMZS$!s7opWz(*ru"
    b"^>DfEanMW(b30MnCeS0xy=Yw>7WbbXDW~VHRIi)FrePI_8x^2z&J(~AG&*mCx*10dn7uTM+Q;auNvVxR8Z12SP3M9U<C`pzbQ_"
    b"E1RwpXBrXJ^(fZS;o#EbJ1o{rT<T5*(d)xyHrb^-5g!jQE9SHZ0EPRcp=;)IK_yp!9K#&F?Lt@j(lz9I{jrI)V-_Sz{OKMPaW!"
    b"j0B-CXGglDlj9{F>#&(C$z-T(X1CCOH~G?QtUQ3KV%PjY1TZYPx?k<^k8|y4Lii{9LZ+OZk;dc%1M!0+yJR{kewOJcVW^2HI0D"
    b"zp1VrewIZao+pWAxHz_LvY$m)!^o%yx#?xZ+v6(W^4E!!zA?pkwbyB)X&t*aS4T_Q-^5XCr5isW5c(8BqV1Mx=TaB+Zj3}~1g!"
    b"j9^-mv&T~=4_;e8+M=xP>sV9C07-jn|3bhab4|e4%$ZqQkdrg7_MqhuB!GIZm9VLJm6tVfb@1ART-_EzPQi<cCF`{Lsh*-O*-z"
    b"<%c#CwxyzHSA}i`|-0)uFFlZ!I2U#l<%?xRg<zJPZ``&4ET;IAAJN8Lj2kgxnNpq~kJjL58{{Wz|Mn*4QJUmCc+YLB70sx?o&s"
    b"h62FuSeY>y(}5tRZplbJ|OgNM4h58F5Q>BU+#gWjYtvjbCpls_%LX!dbzsR{;(4ib~jKr3v~U^JncZ(0(0z(OE|dvWk$PoC8y1"
    b"cDO2`UU?2>V-iLJq&eD%oe*~&?G{;Df>kn@Y|(9@7-o_9l~;!5GOiA@Fi_8+fp^LB<X7i9Jso{4O?b?tlu5Yr$JV(!bV}tS<2O"
    b"D(4aJ5Lpt)-#RR_YM^r9{=i^iiVcTIkmSMHCp^ekh%y64<TIWic$G}TNy`ZN+`;M5$W^PTs%)4HC0NlR|~7zK4}!?`U==Jf|Ng"
    b"KsTt6$yHZ%b8~VjPhQx#~qJHg=9e28Kn4>*4l|#qn4PRVRf%m#RBLzjwN7T?321{N$@WIcO<H#c<HR=#4mTt-!xdD#4~<2wi&4"
    b"uR%b*G(z*!*Hnv=`BR*NrRI7C?1Hn#~bgOEYKKB~IVpy71CJ&1|Rz|Frh1UM7E$s4<dFp77NM4b@<fi5Z7i4@k&R?Cde$>ri(O"
    b"|?Zazq08qwvUODvnN;JJPrWQR6L{2=Z}Nd$8TL>|s$<u&*8b*H!FnORCth$q(OS&4SQLpyE9Wp+cRt0+w3wtE-<f&Uib|sJ(tY"
    b"lSGUSHM(>O?8iE8`3b0qs=u}RRe^ZNoI|d_1l4Sq!d=fE{eo@T_Fk-@uzsr|19uu{j>D)zt74(}W!aM@g0uu$Y;=&x@_~@&wO3"
    b"N;^s3aa8N{P1<9RbWo)}fYifbMl6!t(Zx%KU96gHdy@mjC?B_(d&&cNhnm9(#kAIDLtEi@b*lJ#6=JWq#cqEcm3!VuubXT6+Af"
    b"$Nk}-4oZ*v-BW+d?2c8{(=cN-U$DDbti|hR610$&5P)fhnFJ9qz+<^uP$Ww`QLN=={$47f=+L&wuMRTW-lG()wPJif-t&!uDLp"
    b"lSG3lQ2VlJ+*L)4dbR4<fDJ8P#yi|8nVvXrs<3gMWkDxGN1@k^ZIiFugL6W8J9Y+R%r#oXRd)JoZMv;D)?aO&OLH+1`dUOB<ND"
    b"iOpg<_4WQVaBIG*+O6^y;o%b4(Apn1<JdSI{^D+W+oFoYR!LRqUwrIaHM9Ovy@t>A110wCUO>fwm3LQ=zavdY5ytX;P|k6xgE*"
    b"JJiLmzg?8nt}j5eF9UwXRMn18CEbS7%OJ}VunL4{b+BbFCsnAV)~zAZ+~xIMZE@|LMTQOY)#mGxdA!RVMYUZjR6Fy7WetVR`K{"
    b"T$nh+qSHOQM&f)Y`Lul<36ajT{EbzndRrf$|;9JZ7O7Xk(m7`Pi#<L%%Gf}v92l;r&VHM7kFGzQvE5(8-6kOh|sx$|kFr8vPWc"
    b"_%Tb|NcYFa&#PwzQ<h)IQ=36Uan3jD92QN(MiF)Lr|UX_6k=M8%pq~Fp6HoQE~NVhcciZbI!E|s}83ef+|b+dVa3T^9}UCEYb#"
    b"Gs)v|6(VFG=WB`?l%xac&*2nViWSzgdin<RH0QL^xF;mG|fRwweUTx<eV(PMd{$sbJOFh{DS3Tc}7A1E%-bY8AAxD!t@dRbfbJ"
    b"XojyL794FwksYJ&bBR%qkxOrCxDW#=IF?&D1orW#N*(wX%PpzB)Twr!mX3G@sfdk+b1PU7elLF}A2JB`z=j8QFQc)^G&I0UpYZ"
    b"^WXWYrE4AK$@1ar;0T`YM@^=Y0Xx2!t_hSck$CF~3mJG@^Iqo~+RKqt$FPOdMB^Uk8ZEN3bd*MRK;`6O{MP*j41LwHJ|F)<w2_"
    b"+b@0$7udDd>!|K|#ZYsOiQYnPEUrJroG(sG!*gn@G?gWvAP4roQK;>-DmB~!mwQoY(RvShAF;Sy3YAA`5Z$6VTsZj5H(j(cFv+"
    b"4-NlMvj5@$z>UAyIfc(>E1QC%BI!anMGkxc5A*ej0GNL84SZ{jVCedRmH?RS0?$^t+6@)7zU`5fPKR$chwCuH;T(@=(p`UyJ56"
    b"MpU&SUuADW*Z%Ool5Vbn0O#C`0<-%xheBRyT7!kUL<|!IV<C~*(4Z7T{%U1bYZC>B1h{*``L!0TUkr_LYRi3L8t*M3%(dgBuMF"
    b"YyO5d=t-xO6l6LaX<=OmnD)TrRxIj?pPY9o4w8q+D$x9|!XjDHH>7S?DwH$>H<Rucy!=i@yUGu$Fso#~s}|T7vxBekPz(F-#}X"
    b";v7BhsP6c|w?+1-iw#7Ez=P;Q^JvuJ`z*yLpY;M%;ej!nldj$MnY?P%bc?iH;$^IB9_(HFi@F}qMUikf-G<jN{RT8@ZV@(<Td$"
    b"OxIDM}>;lh=HyRbm169OvA<;9Xvwpt?3BbwE7V-)46Gi!(V5v-{W3*zP335YFb0R&|O-)l-bl=ncND$8M^H1|5zDBQAq(`YuG3"
    b"x#|c2^$nc>$7ec2LK-qUE$&e^Ej%Dzc>sWbtk^BT8|<)$_zSc*L-WXBU;R5gyi2oEDlg5cLey!tabbJNqEJGRr1lU<8Efq8V12"
    b"I2A6c-IyHw@8RKhPgWgISpKDNxd$ABWiy~va3_xAZTz6dooKrl|g1A!3t@DCqzYKPEmZV8!0P~Wf^{Sn#CH<>9r;2@G*jFz`^s"
    b"=w{lYF@Y6%_o23NqeSu9)YW^I8)XERhRorVUsFrgQ^3rWjvv^zn>ECA@U^4RK!C;`o;M{q01wstSyM9<_43T0{MHvfroIpYykM"
    b"%vy_rjy}>9=ta)fVfLDPOk1k$VCk-PseNlg>rtZUwSMHXFly>i3Dj~qhQilb;i##Lm|9h+0o!E>-pla?6VRlsr^Y!~O@XVHE8A"
    b"jJp$OcjEO>CrIu1P-nlfEl@18F_jqv^Sl(K;E-M-!iXD7NEXMX`iacYD*0%nFNd+BDgx!c}j$%(zy4!F?pVqDeIzwtRccjW7Ef"
    b"~p*qJKaYNCh2DNYS}Sjd>>^&;pleQlb&klrq*>Gv*s<D);aO>DeY2$^BC^}17Vtb;78td4>Nu{$&n0?+`j`2@jMu;eDz-_artV"
    b"n5C?T^0DVpjY2noy=xcM9ts->hY{u)H6;{*`-jv+{4@`df7~4BQ>|SGux*Hyy$cCzT@M5c5&{sbY>fw$fI~Jd1zyz7f7^};>=<"
    b"KtQT;wQp10QuE{LY1RFA>(Z)Y-GL%;naGywka6dH!a%UX{%JMv$@uyWa{WB}p~YFgb%o#qzN-!y2^<-|p&IMtjfpXnPt^W#XQ`"
    b"L^d|nNps)j%Ee=?#Kx<DhmMat9Dol&r8fB4x;*BPEAnu>o_D#336o{qg1im&G1lQ*8VIMK4|?uZZo8Fy@sQeEf$ht$8AtCv8v5"
    b"%3WZn|jfqG8$suo-A{f=B&13<`)A&?y@h@Y@3E|l}1wpDR^mteEKwKcj|kS<&L997il=+^k)1Hx%!kL6?iRN(%4R<%e%h{SUga"
    b"Yu&%qid1s8NB&*ND4Y?*Qe&4<c}R(_Ub4x|0n;fheh|^?1bOdXeduc8Gm&60LJZ$W$oWL;!dCVtc#MG&vWIy@w5}U=Fd?Ao6cT"
    b"yAZ<KFarO3^L?yv1(-bT$OLZ~9V`CYk)E`TW<T!t_3khm%fUf^iXkJZcM`xHUfm21PP#y*17dWN<Urd|ts!#Gqox$^#{9F=*hi"
    b"Bd@=5z9x=U&$2wNeBZepN=|ft^D78nfb`y~e(}f3x1k3u0ic*;OM!D|VNdSe39gPVoR!pW6O@zwWu(OD7l77Unfoe%iIhnd%X="
    b">4^)z86QPYTt6s&`s~Jd!IaIfgGdc^)nIC@pou`BS^d=o@;K{R1Pn#2!$2RkQoHu&*O_Fo(dMS)q<k<)5_RVWJ08oRgM<IRHP8"
    b"xA!q5h4L!|+?(pa!5|3KI9#32Nlv|?6RU0#8iTSr`*hkz$Wz9*hiGcWo#s-~ggEHOP57!YmryDBq;__r2yPn`)%3pv-_XKrE#E"
    b"ZzubVzTbZULJO5?iJGX0S(asADQ-1ZzmvK9Yi}v&<sT$6CIs*{7AUtzsOPT0s7#W+)|s8mZX9nv@O?JS)m)bvS-+^N4D&KNXgr"
    b"NRlc)>oE;T*cZ~7oua54Et7>>oZ8b4zug#5Pstof;#*n>Knbu)yKCKzR6`e_kT|A+NI^nXO<wD^QqJPV~o>p1qKT>`FMwApRv="
    b"8-3#mb~pMb$c?qL&|7*=uNJd6p(U7qT5|j=h;-2eB)<xD816(;(~nJabL0?K}(I`Px_>m8z5I+!W}r&^GmldUh_qJLA`oXv;fW"
    b"WCVs4ENNs7&r|;kU)vB((q=DDe0<B=?ln~LTGl005lVq}6fna+$&-FR%)Jws9;7$hjLzx#n$+%_6pNXe27nbW@ev_LL*&<qyPu"
    b"W`&l0wclIiTeB6}Ao=<YRa$U&!W%Z08sbgEeFjd^vBk|(NtTI=vy{z1RGVx!u3eDUH#mAEkgT8i20s6*P-PQ+3a<D(u8$VaC&D"
    b"q(R)imaV$o^?Ly*E&&nX#rdf@yal1x?vo*lB=_|*}`6(U)$^TzSdkg(f}Uo)f#o<BFR$zH&Lfd0uUKSTG!Vd!Md!(nvUYSd5Ep"
    b"WkG9Tts*bA@uv<Xadkt0XtAg28aFokAx8i8x+fzbiA>yZe0h~asYBY~$P4v2#2={9$)yr3Jka3tRWVwhvEgzi7cXZ^1D+da3Ra"
    b"Sfxa&N^<g;PHHn-r6A1aU?OqQ9N>PReNE&(bZP&Ib_zut^rS3TZi73z%QcVUMfd^&3~Dj6wzPz@VBf*W(7iMPJ;o@q*fI;ZV6c"
    b"M{|W%T0nD<&14@{O5Do0ZKY(FRC{zt5UEAwa$bm^PJfqW`_}QKC1BHq73t$grt@B=3WHxD`Mb;&6-P<{He3rjx|<r~l>)A@c%j"
    b"%BA8QaIlR`||r<Ss~&5byWoXd4XO7Tv!L;Q9FbI?fi$D!2q_hpp=dF%57YJL4JPFo#eepNowp2T0p847hdxU7Ns!PzeH)}chRB"
    b"KyIbPB#oda`jR%wSH8-maC;#&Ra$$N`Ct_H+m9Km|M8=!@PF1o8{oah@@+So%@+PiAA$)nD|7wq|pWF%iN@9RrmsrL=$CU+5XA"
    b"yj+&aE%}e33yhj{mu$fVu?^olhI?td<8WP!j1O1=E_wHl@h6cr5*We%4JH{Zj#wtam(x$J)Ir6sL=eTMXicaX-CZQaJg|2z6b1"
    b"dPxG~ZCZS*x;&ut~lt=w%uD;{Zpux+d)Gq%v7;GcWVsUV^K;kNV|)AqL&;HkDh{Nj5%(AWz{@>wl~(X0dOl%xd}F9a2Op4*E5Z"
    b"oz;1XPI;Pya^?pgokcA5y(*7?TX=n@yI@zaL#LFXu<js;v+&|4z1T<=iq4cNqvTh6T;*k!VSd!#L({t225cI42MdC-`#VeJr@i"
    b"8?b@dL=#-(nkTl-jKDQf(-4b0G{>AnznR=eR|bG;VBS1}9P)TuIr<!rN^OCtUugyX7@Bi6-rmbI}n^t2cDj>Uu$TwR)@+K&o4Y"
    b"Q!V0z>GtO+pEQvd%;m#TB&A<knT>L?X1DCGu~^~bhm^rqNKUbh-I0tj1Ip>a!#Vj4!nkZQcQ$R#U)lHd!D~Fp8i6bM}tRR-ixZ"
    b"XkCKyM76Ot-P5f`@s9DOjtQw|Haru)Li#SU28f`QZex25Yn8y(LY!H9y9&C#0(+Qp(ovXcf*16*-D@_7wFFnRFm2=lm`7KNl07"
    b"s~>*hi1Txwd~E6@xQN(AnLbEbh*s#u?cRD!4n|y%)Nc_SbTuZr^73Xz3DB7oNE2>CL|!HGEZGb<mP-mWV^H)|nvcp0CrN7c+D3"
    b"kdpdn_UJ1PCV-#~<9!hx4jKKo!4GW$wxe2X91YGzHnpV4Ci}|%0H&tCE%J}JE!$ZGtbn3dcVFGxxr<aI-!(x_kh8oMshIVG9Hz"
    b"+F*DPR;i;VHh4St(0VUktaj%-%AZ?6e0FF_rgbv-Fh`KDe<M_7F|T)5w^%sMZ2{Lok7>8Gu8)Ix<fpk!)Ic;P)WYJem?=r|1Hc"
    b"x_tbRHmgzg{)7V-OjfP@x3n0lpazr#AOu2<{q%)WpB}W;k;goLLkLHMK$lvk2h|vzB(Mq&Cyj%up~pL(bPW7M%xi)?)r<fIONK"
    b"LLvJD!UBcFCh30+Dc%U!eagmO47Ua@)GrivIL^?y9Djwy<&b($#cG#9v^H-I5M_|<AL4Qm;ttL(##Mh3~1pe_TE9;iZ;BA||qt"
    b"~A1@}kUDXPTvRLKff-Q89Gw7`{%vqq;Y<cT|FpWl)veUdm|A&M_9M?%GT0?GQ`zR9U~8t+K>Fr6$+u@T^kzt&qFccU%>^BxXaH"
    b"w`HD2sRRu%oGAo@x5E)X*ZRFUpPjyfbn45|f&T`%R$KwfRSlGMIXY@+VEc4mcMK3o^;`WBc*Sfwbw!6n%OtRP3|c!2>C$;M!|`"
    b"AIbCdrl{;%52lo1Plxa&1meJ0N;Aby9%7!JJL#Z3s%)8#7v)m;22vSyOaG9x)l$D1`RkQw44xHG4D2{JR}R$t7(kGVW=&{nH$a"
    b"7ITP$^{v>>sr#e_Lw%jDr^)K_>Sd}cq=m2*a8peZ9BP?J0df&YH1wn?Vl6T6ia8ZSSmwW)9jp`XZ1nwqNWCou8_r*`;sn7NRrK"
    b"H2kdf}Hs;=6OlkWEw@3wq;&Lu~f7Oe?!h}N&PpjTCPzols=R3%va31xu)@->tHT$lS>0cW}r>P+12BmFt6gDBGld+OYkreZqK<"
    b">nG15qF)bzn0e1twW@SqeJ=9bz{+>rCB<*STyRzivKxLkBXQo$yZZxBp}b7xx8H*6SCOC<J(oFR%Z4#?~1Pm7YMi2B?cHHLD;y"
    b"_DVSGj^JCNS<a4zcLBM99V-q^-O+k6iM|50q`F1P?5y6=oC<}784~ZcXK6<WjC1<|x~Z(Mv(s_4;IVNm<V)r8I)m6R%L!%FV-="
    b"VFs&rBWAUkKndP8WH8eKm|A9UC9_ICvz+|bdQcOz$+y!O6^s5;=%-mUgxyW8Yn9izLK5&O*ks6H(N{aS^+oh`)nf7WEB5)~6x*"
    b"Tn4X(7WDQby_c%YH{<<>JrM0GY!6;Yjs{BF1EuPFZoJhFUZL{aG>766Q!)e=)JB#9h+I~QazEU(ff<_nW%<ozHd)8h7{uMKp~O"
    b"Q@Dj6hY{KJidO9f@h(a*Q5pt`CSWUjaG6PU42+O&w43%L%j_iq0WD??fCak-jHB70>eWWMc1y^kQ?tB(?zH4KH_xi7<J3EpjNt"
    b"PvwN+3`~zAyMA)_z#C-^ZgnGu>605$<NXh_Eym@{6T2QLXap(idPb=*HIIPIfowg1j01-1<Sb)pxJCzGJIj+uw-jbRJw2mmNF4"
    b"w!PrC*4ln+1!DJdV|?GbEQCD@;1QD2mX(l~llfGvUT>0uN<-zQL9ChQ1paMU8T-tW%MhUZg_Z5i!YegPJSrUD4i!fNp@+}7ANE"
    b"LXYe{Q&LGtyEq!DDzbjjCk%8pilcXT6lP^}6vG?Ov|@*GE>+ymR9Y$hJ!m4D3xAw=$9XAN<VYq=mC#9lp?mo3)ok%=@?t$dawl"
    b"<If~@zoFk^ulUK*e`X_UTvwL+}+Y*(Pf7GiJG-rUYoUrGR>o9|B`&!e^2;$H<7lW)IYsr!CV@@8#$A~9sNq?^UF9Sp>Zg4zTY|"
    b"GteJ<ojxB>>B)H8xOlrgAqkPo+XBLFEN!F7=PIc6tJ1Jh!akJNf?lRkuwX6ukAOr8#IzGletu5(0$-7#0i{iRZ-bhB0OUZ37_>"
    b"iJ4`Jiqdw$xR|@Ad#kR{;k?X+(P<BwRCV-}UW@YTQ@OZmtNm^Eyrd?pZRCZR|f4_lFF@(Pf_5%VlHog%pUuv3pDgr5?$CWOzYJ"
    b"pTFqbNmLU_iQ*J3mLa^5z_E;+sUIH(3EOMc^1J>OV`g*r7H^#jxhOn}sf?YRBX&60F;a?5w=d&oDXEeUzh_J?vFXG6$IU|m1LJ"
    b"}EI5QS{h`;0c*JSqU|Hok~{Jq%eXOgYKpN@ODfLvTOQnw)*RzWen#gCS(5Wb8!2!q%ur31x~<_Ws95L`Xi>u_b6{UNRW_xrrD{"
    b"ADL<ftl?!DfXpSmny7BaV#<K6w~w2X>om??fsU(xKv#*<%s+TdZ{4_R<SH_$AR2c!pUjiU(F|g2*k`U{hNEDbKByE^QRa<Ws?&"
    b"T`L8NT{-}%NZ+tz#qGmjdi4<>7#wm%kw(1SDfAPIZR&iN9bz<(fJt`c6B4PqRNAOLf9)P*ATX1QR429uOA$^w0k$RKZdZm*MgG"
    b">Zuq@ErCrcUdm8WZ(n8k42fO+dz|BH<?(&Awl=bXKO;XL8I0nBDE9pdXxa7L&=w{KoRG@{D`K7g$ImLn9N0sw+6f8`pK1jbg<Y"
    b"%T}qWxD!G3uGVo|I*<FF^~$wPWP*Ek$!a&0BsMsf1vD%)MrENwz2q!naz0<Yfh9bmu~x1Y<=dOe-*d0{PLLaaJ&3>F*vRLRVSO"
    b"pH)(MPEtOb|4pR<~h>m;kM{G#0pR}2<)w;U_HQe>BU`eKE)El^F<AD+`tG4q$1^t*R**A1?lYwE7(&}>t@?z3)avU<!iNJ<FYg"
    b"dr1s)`VHw60gPTE`JG&PyVIv68go5$EdT7!g>D=OU>r^s@9-qh0mrnd4QyW3qY(VC!`qqJA~Hc+1$lgK)e~Bk%|52L#YMZD$B4"
    b"z3CSq#Iy6xayK#5J`Vk!cWS>ULeBx^(i4e+rtDko^IwY0}k$!wu1_0kl)&$cT{I=jB=%*GLp@~NGvIE6wN5MXmkeVx8lU&#j{r"
    b"wnx=N>qkDvO3dtj5n&wTz}e`DZ~}sQG`TklH79Pm<sipz~c}22Q0a$wBE9BfBHI-Sd!2+f7Hq>on!BnT?ukjY8?vPj>elfo`p>"
    b"(OL?zp)7BZMaoC}%gYy>kHPK@ESbA0h8wKl{X;S*{-9PZmW{^!75Hd)ziAdJM!T4o%>Cis7ch8$HZ|!fzYzKf@pipCYyMr?ub9"
    b"4{o@2RO)LfleImY7XZ7uZo<gq@fQl13X_~e%+G-pv&tVe%+9Z=iCqi_kwvnfIg>$JV2t$hDL9Hg@~MKL)$d9qy>z~^C2OHgZ}Z"
    b"^-j~_r<wj{9@ItEkGC^3`3m+4n;xg1Sv|9?>|65E!iHh3w&W3qa=7J#I3n}rS^|3o<>6k14(-{4?lA_)I(VIrwo|d;k5(OPMw0"
    b"kUa^FylB`xcURSFU!@cwN0Q%WIb}dkCs~6)8GwLVdbxr^x!v|Ao)rY`COG4Z0t*&Nf<_2(Cw!7&e7%L2;&hnklW8yNv=Dk-5IV"
    b"}MkP_||8J>=?$GKTf8(KgDsQZaKE^rmHxQhXPveI|Ic`dHJ=lD(!v3XZ~U@%o(Bq`FVsWi!_jS|As&pP#j!^t+eLM-@eIL{|XS"
    b"<;sHZ>112FWBvK6t-8DxOQSVhy<qBVfZw|%_u2lvr$@pPGl-f%T-6rWLFT})lI<>t$6*}j)41Nh(5MXwV)#n)9xXv=3<bZ>lm7"
    b"4QMPJsx%F}TCT8eRd&J0-rw>*Rz#FHW1eq!|1DgRNc3_ogXvj1$|L;T$CP*}Eyz>&Ug|8x1OkDdNTAEGujySs5_1@fMd$Owgrk"
    b"vG@Qz?#@!=h&jn{xdGx7EqAvwI?ub7S|XDnkNhUS7Lp|!C`r7l}GvFgxZA{T_fa@^;2pe#1EA$$>E)KwZtzY-!*!p^Js4>ZFFz"
    b"#ZroB;J==tx_;sBiIkp!`hM7nreNuU@x{s66{|u%pV&P4^0$=e4pe~S)aJvDLTiy=9y!R|xWfuDvS$vC<ueLe@NL+rO8H5vzm9"
    b"A>j*2Q-h;B0VQFmTyY>DNv4jyAx3FNB)S)EUEVpzgM$dlIGaV+<xhSV-0hkksHykM6k6qfYy4^3$pgPeB|?RO>h^dWF=uNNPr}"
    b"bmqV<3(u4dxHm0KT)9nho8`(HPz8*A;_Elz+>J$n-r^cIU0f!$cnPX9?W0BJS5V}sUBvX+u-`>b>hgf*8DFZ@4A*nSAjv3?7@e"
    b"<J!lkl4M*sWVwtJ5KE2fW~1{EN01KY(i$}D4>$e_sIn3?`gvm`6zh<3(agD5oIa$H2LG$Vb={$!5&e(IO6m_O}({$MRzl+tqoQ"
    b"Ou&BtPdG@B{{6n2dyFetU2ziORZBGrVB4*xU%{y*r#A4$F(k2aNW`#Net^zZK-oADYU$M%9LS@Vr5cn9SzO(QBS<1;m28bzNvA"
    b"Y9&Srpg?&UQj4le&C(}LuZ3;|F*CGLraxc)~3p_L1BAi^Z<noM{*y^8#K)Fi@*ZRkP3;$@$;otcl!jUPR)iUF=OKK9-iO}yC54"
    b"KpMBLil9mZcOBW6RCR(slPl%3oX0Fx4Hs|7$RGRUE5^Ve=31`)>F|RsuKdSAHjkIn$HmL4<SMV-cvD?$Tt6eg<hOx>;@^m9@M`"
    b"eNLp~D-g7KOe0e<8u$)^i(Zm=jJ!MU^u%R{T=CRqch?VJ9jo5aYlh-WJ}k?$Cx?ph@JKB09y=X2S9?>SU%-2iT8((h0WXlvq~X"
    b"+am;UVq(?R+{`p&uDBJelY`|dvn<Af|_^-$@_3FK>hl`X-R@2JKvUIMS<(`nmimSEFRH_<GDLNF>%qbdqn>h-|A@dNg-)uxW+y"
    b"9u+?$YsVqYsuf7UjBV>I~oD*qCMK$6M5na!T7keA)@pW%YDzVVq;P?h2?UFaY_VmWPeh{&QRh(faF?g;YD+>MaJCrQb}{jgcsr"
    b"e;gG1HLH%Z)j9uI6nxBa8yH<{_;|;TIWYa>4RFeYQ5bKAh#p!Xu*^~>dG@&nb7&WH31%v8*;?B}LQ+=U-1e{otwW5RXabW)^3L"
    b"w`UeY-9@PlsNU1HzO&!rGe6|6o^kk?~jsmpCfqufCHyNAgp1v^z=B?~1vnjQiu?At#;<OI7QQh^nB}#HzZ5uKy^2FIXu{NKAgG"
    b"F)5mBhNkq2UvQqI2{YuN&FL7i723<Ky>X(>ax;m`>#JR;+_fux2yL%vV-+RVi`NqW*I8ILo{qrcpp@i9U|VYulP0UPC*p!*i6U"
    b")naAd!!9G%Xclgq61EGuy_<m14N7ppyiWrLKAwh>Co6S(M`0(CGF{N7MK2{<-{VRf;tnOvThkCWh?WLyy_>i|62()g~O1nF{hy"
    b"p}zIA=>);t`-_J&f-11hOlx>9PKcpK$c7xx`o_nWFWTrHv?aW`6D8`?aA0#X_ami&@5Wk$Ak)d5LI?dqjR#cA4T%L4Kw5a)T2F"
    b"8(mM%8P|n|D#x_=*NDZedWSsb9y~ooqJHdg_aGaEhWuX9L)9q_W4tsNLPb3t>9heeJ7b$VkK2$NZc9njm*@2HLj#s=6Q6rSR92"
    b"|}n8TLN>H%77tS}S;z7-`Z30YsTiMnqCkH_=R@VW7GBu4*sNWuxaLbhH-z{si~r5n&@zv8N5)_sNbU<>;6ipDCdIt;N|{Gipx?"
    b"HoVi6VnWy()!5T{lEIUG5;fWZ-rM^Z=J8njdtr`W=n+UYHB3Rf###CF6`L}~)l%{qO_INRwX{c#1gVL6;r@p1XzeULnnbCbo0k"
    b"!OExUE*4009Zjny_Ztpk8&j8icbo@Dn^5@M~SPp_~^P#Q9#y}giZjM<NPklM)hPdw$HB%zs=oSxRNy@K6$M+bF$!yCF`)ncx~r"
    b"YUekmekO5X{+z}3g_Pf(oM(6tmFLNSS9RLC^$#eU1Bdx$Hp?fWij;cmnBBa|J4RZz#@~-l&OYGj8P^gK2BxSL7wyrXYmZ+o3hJ"
    b"*&W_)VEApBan&m(t&D6y-M>Y|L0NNQS-1k+xkbU}&AY$fkGIYBH-B-<_0{e+|u&_HjV~%!o-;1k?P{dH^|J)#@F?hK93ZGK`uA"
    b"(V*whTFRD(T5NTb6<2c8YN(>Uwn7qxuG`;?J*Aj@wP9obTx!edQUApk30hym1?XrFLR%iX?0AkGp~NPuW7l@G1?~@@WOe>?5|q"
    b"Q7kC*nezN<=5co|80<$a?kBe<n?x%a;4-EXzMKgr^IThFJKB&ARhK=2eQSHM!X;C)_S%6kI4(XuxYM=^B590g{2yKO2JVZ@EEk"
    b"`b!@2E(`rX(b-<xB9_wNmK4jm>SVsEAL{jklu!nbsH)1Mw}ylXk$F<o`<qJsQG`Y57lb?d0o5LX2h@BQuBqMj1a|7{827qC1d`"
    b"DegApbFd15Zq4bimp^7S^S$d(UNeQ7F1)}ihCiT=8otP|Fo8-!UPs9@|>~zb;mMRx&CE-KqeZo65}0ZE=A358Tr^fmfUP*(}Ka"
    b"1d$!Stbh=Wv<D60>Bdr|k7$&sprcQzN>_8L4P~jMYMdjjWJ?81A8b8JpOvuAt(KX{`Vx3_l%7mm@(V;q$E!5GXkC3J1u|-*3dg"
    b"R@EK2x7&E*1hO?D(Ix0bwuxI|kLSMpycmxob*g=>kg4Qh0hmiQle!qC(eVYnd(C7lfJ>Gq_~2qSy(S@|K{SF&6zoY8JEE8aHa0"
    b"BnOnKS3i^#g$*F>W``u1G2%00#yJKTm15q>oTj0MMOW-?@X2n4b5u9+Yv0+1vXbseevZP0CV({=1x>73DmxDL`dT6$kS`66UEA"
    b"g@RVKv2HxT@l#Zazn+s8L{qr3O44Z~(BZjCH%$(ZDfE}>qB3<^u=NJiNh&)saW@nkh%+9xZ3T!{;=!jwA2Ymnac1cX*fsnUsZ&"
    b"Px5=tQq>Az2kZ&>Kn}M3COK)0-h&^Oqq21{+Qm`@E>Yt2`w${{{nUO+E0_=QOG3kVjN6Sb6SM1A%vG^sO(0w)Of=ywnw}{*p{R"
    b"X1(=*E+Wjy70gDg^8{;^ZrFV&fzjq6)J&5O-z|k;~DD2U(4g~y>M79<*^+?O|n9>sNq1mY!O`*R#LJ)5nOnC&@)nX>}h~M9_+Q"
    b"5gw_;sa9n>re4JrR!k5n+^mXHzA8CqhR_M@j%!;>h^%75a=huv!pWCk9#G6L<uGa}Qe4EP?km)Qzpg|0=OY1jrYR9Q?Q2cI!Xo"
    b"#eEMa|As2zMyouv&>2#celZ}=f|rO$$pJ81_gY5JOkfd%1Uo7pHI=O0rN`IK$ifsNGYRurY^NwbRVwj2wF2~%1xSc+$mhws@Ok"
    b"&|MW@$SoY5=^7L;JmtZeyaOl<wNcr*XnIx*NU_${g%7&XwFCcv(p$OO%}je9vl9Mjtmb%~`E0_m%@3?skdS6=TrdR|IK{>N<$`"
    b"Oy_TtM7<N_jSaJ)|rlxqt>TME+r()=9zraP51v`B5e-oGW>uPnq8^w$!6!k;k%ps+=HsOFnJqSrXVmR5T3-X`D<NgYe;z?4J_9"
    b"6_eo?|b8hWUj(D~_Po`7CayF3w*8S{(OBx2}0j<kZ!eCQ-gRrI%?J(mJ1ZuWQQbF&HM^dDjFOl=$mpo{!Ct)FtM{0w!3-g{QcE"
    b"UvVHAIsVbW1FMvd%7++}9x3w??QDVSEneJf#O~KUuh$7EHsH&a@!!;AQ<wcjNo#PEQI0?4DF48rKho{ii~=pEXXXIXp9YdqD2#"
    b"xMc&%x;RN^L_jD+dFqy5O8-vq@2|-?am10C(VuQC2_gycnqZGLoG%!r<!a<SgGG5dZCLM2HkZTYDP28C5uQz6Ur5gj1HeasOK`"
    b"?3aAkj=(-Q`WNW@g-YB{h-KLTlq`$eMjTur3+vKgk>u5P^&VOVZxTdEDH<)|j%`0#S%0Org|P3OU<6_bMVd%E6Q5A!+F5<E|@!"
    b"crwZ`y(=7@yG|juLxy?po(R4K6k<Lj^VP<J81yl=R#)jG#1-OIby<@_=#^J%**$OEs3~^V2fVAN@Ks29(?hk;g{<8qdX(*lVkF"
    b"@@hoCIZncIfzE~!@+zma=YgPh(mN$B8)WWs0M0*<xg=kv)L;NUfhr@B5R`9j!dj9a`Kh~WP;@X2z3a6cyvD7?j&9=OiESA-PD3"
    b"x0QDC!*ITG@Vyv+w4HcT`D_Vu7AVQKXQ^Gn=gc9a)=++??d2YbW{lC;hm3oeZZm$O@ya%G1trfU>KcLs<1QY7<dyguz3xP)Z=7"
    b"O<77*AjkAjPbL-6BeNjOoCfP<w`_%kv<vb4`t16qJztLBS{*G1fx8svyONnl`K+>t+n~a#fq3#rrw$QKQFLTOOv9qPI94kHm!c"
    b"-+j>=z9K%G~<nzy=8Ef0U?8sdiL8G)e*<pCbwCeJwuC}0BVLuQF5Slb%9!>QPI(H{Ja7DPd!TrXe@Y-;Il3B5`bfd%e+*%RH}$"
    b"Y8XkM^0^v4PsS1Sw{L}El<F9C@-W>HiZeFP!`u9b3U-RC04~%(NDsd{82>!a9V0#&vYqVvsrSGu8q)WL4R)I+}R03y?BgeIf2Z"
    b"i2#D^)g*L^{Hq0NI3_aKGJO0}9iEl^<n21i-NG+At?BNT^_v;L6+>c5%7bW{(G}4ui?`aK8rw?6pabOrix8BKWy*IXcf;4K<^#"
    b"8pMj~)h3iN#^eTNZm1Cp^8nX*wGHrCohu{55X&7Ps>caPUr12kG*CM<rXCc=;GSjHjh#30omuM3riYSz*-++bmwzQTLM|A$Gtt"
    b"3MyGARM1YA?#zPpG4~H&OkALV_yzWMtgr>>d~TdvsShqQ5zr<}8sBqrTbfOYqUIPOF7Bmv#99uJNSRXK)eYVP8aCGaqfD5m7Ke"
    b"*fYvEbaB<Z%eqfLLUobP4`9zeL5;+?5FjgLv`e2xyYf6nAP53XY+vj%Nde7u2@TEI|BKz-FIa(bM#eff2Yh&o!45+~AQS?NLoJ"
    b"#W$qx4utT?UL^<aMBx+6jGltK~^mo2$snkxlT9owg@RXOR24>eWU64y1zdowM-*LwOjJ^Eg3wMITV?er^TgB+7c}AD69yp<(dW"
    b"2dQLbybu}&D0P0!+%Kc!iNCzP1_~J*~V+YfV+jbUXkFr<3Q>>G6E6ym!PDEM&_f(%lWsObSQcg3cWwUA2Vw*;m7#;(Gdp6kL`>"
    b"wXO^0NpVcK9Bo<kZJ#3+XMaG?h9kjle^o$c&CjJr8~B8A9|c6|KA<xvXs=evK#uTN&SwdKg=><D1`j;8QI>&c8q04|%h`%3Y~6"
    b"eJ0Fwi4bS3r3})?mU&F@XHA?_N^ed~g`gK&yWi)HD^PODK7sCOg6=py9*mN6B{`P*y$qg<s{J-?Xe7Yw!6_<glnVZ=`@i|O!Ji"
    b"8_=i5EX3~xgE<Zy9#y1ls9Q;|6-Rd*)?pphd0=8^|q1EXyo|LU1k;I$_S2cvnGJw${wJW9}DPN9OJw!|7s(aU`=B_bSQ?C;FxU"
    b"^rw>w#_CVN0;@U9T4`-GrNdRI=#<I)NuVik&<qo4m3*riN;{lzRR4ewfGf>z|04-%b<n^$-71%<o-iS^fMy@FevHDZnLv|$xxF"
    b"^??<zjC*trv?idl;OVbY{Cy}9C5&meE3w#`noogw-CSU)ZQ|k=f^@oF4jMdr(i^Y@W^tN1$<EvwNQoTf3luz)MJ5HvhpNlcZ)H"
    b"jPv@}KIrg`U`Z3O<*l?$<0zbBxjD7Jc3Rt{|<3TTX+tMpa~vjwv%xJ(_+;VDi<ofJg_{7*O`21+`X!MtF2dvKwC{T;7|Ln}?)("
    b")JHb~HTkyMuj7nJX>Qn71iR1H)@*wDwWG1niDV6E*M*^Y{BvOM7&bQ<_Uuz3n6#ZHQC6*gd2ZX}P3=nJUx7DOsc&WvZDT2!$6("
    b";gRT^nr0%ao0yC3{Is(dd1A~w{pa#zKk`I=Ftymul$edaoge%ha+g|9;69hFy-5)2JR>-LudcI`!%VR&<15sDE4rClT9f2#QPJ"
    b"ZFbN2BNzap={r5jtXE<3UW+FbVI>&%Cn<5Ot__A!<08qZnRq4h%IP=Gy*0xT+r)HdEiOcrZArs9P~uszl5A|(fg7Ncb38(-XL<"
    b"Pqll`_$}ZD6wE1WinU##+yA6tn+Goe^ci5Gdqo8!=*%24PWb6nDaHQiG8WeQD#6GZ8vy?XymQf;fYe}dyUj6cEzwF*Af8w-T5P"
    b"!c@{1bCd?ZTDn=;$)fdvV0!1lfBSJBFt4k6e?eb@sM#0<JP>UnkAh*xD$6o*G>XzL$v<tfejP9#u5hjWvzytHatFzi_L2;?`4%"
    b"GOU}-*(<19L12Z*WW_gl%0c+A-u$conVY}I+}7V=0A1@Y-iDt=E>QNbF%IiAr^Y3t!2Y0AptT^KdxS^Opt|-^c?CBD$?K8wpl$"
    b"!heRZDcox!1N+6-atSh#a=M>%@RcXN-uC5-;o3ZOSRO@_iZFu#~}q#V3(+xJ*@TjcC5Y)9_+QH8IQ<Yyde$mT}8rZT&;?7q$Xh"
    b">m|}`K|eihOGzd)(TAwNk@k13Yi|A+-eh4JFqi6s(s1DFUjxBFBky*t~8eCyq<VzgW}lR_?`(Z;MjkXD)8{XRt&U8wF9T4zWIf"
    b"{H9*bQbRJnK+VK6euy^g)W+r(*my8NMRSH`TVas#fE}}Y1s*Qmc$toKqQu>Ps9^Z6fyk93HeJvirI-EE*W(9BS>CAyg)77mw#!"
    b"7(0#Dvo0o=oC!u`!kNG2oraT%qbYoZL_^KFKufoXJ~stTw~2AjK6uWgEIDIY89&1Ub%fh^8$^t63kZq=U(dI2YMhCfUUkBTXQ$"
    b"h^eQRs6LwVfR^B%GU|kor2`g9Wu<(2rxdq`7aLL$JTlkPY|CA>x^hAZGl@2oMJj>nSYb5zo*<Ai(k|FXc~u>xA`B9YfkMJ3VYC"
    b"KimwY2+R47phPr(}_Zf;Wto2>)5nPqM!+aa){#FV9c+BAMw)V`E<XFOKk0&>t~0Z_fV)W0`i@lcU+BrA&xDT?B1HKR1ec6J94e"
    b"fP#bgbU_^d&7?)Nd>M<Go?|}I84&|g5#p$&!ZPZQeN(Lq*fCt_aq_NjaB{$r+4GJpFCx>=v#9D!_4Ua-z`j<1_H~rPaaw#D#l}"
    b"|9UZK7?ah{H^4bXqUx8ud>4hn>{HEzsz$Rrq%L`cQ-RfNBvGk6m)q10id==@UrU)!XQv3a{1`h687qL5|gI3<^-GtUh<(;h0zS"
    b"UZL7v!6)BFhS6^51l{g~*W>&uY1~+tw^%#?4|>u~lMV2$}ePfzr1|CYf`Ol@p6%YmWO<#pYseSYYx;`f;|Mp_N~+2BvFV+^kAW"
    b"dTNkz%*dcDEWA8Vo-<(<OZ(lWBYO!rao6SBQ$-N5#$M{6RHC*5u`Z8&`<p2(ExfKm5A|-5!%O+}lC$GNq4Tuac)~8OC8vnUD-d"
    b")<2_|cvIgyNazNHjXZMS;3om+~fH)z)FQNOECf6rWPQp*{vC{8$fx5;*2V`E&6<cIu9<4tyh5zY3Lz}If?NO5)CqXvXNJIBCwb"
    b"U;5@M}APvWa+U7w;|`U6+vRIVcIp|IrXoe2qQ=TsQv=veu`w)+ag9hAf)sr9jf^pTw{=qd9@E)g;+8#2j$aQ`W}UsC5IRtHC`x"
    b"w%(U{FN@XCE&Gtw5O;49Ek&%Vds8FyU#3#+U#M`Im(bHw@($*&(mp|c2AzrS7Ge5Zz2?_)p<OLS2(a|u>?<nGh+Y5RTen7}amb"
    b"?W=v<}Mw?UhKHU0e*qID=FCb@z}&NZSg6dxFj2GMj4PNQbbARYJl#wHpOTaPS}_tiLC2d~ARPVsj&h@R0mGmGo}C@<SmicX>;W"
    b"@PqWAwG6E9T>;WIXX7-#i-l9OCy{b&-fc|zcRLPLxv8Q+rr~{9&56*`z^LZ!vg|ar?7hUM%iykwDb=$?8fSdIhvL*OWk~G&5^)"
    b"2I?Y`C#8M@SxV|k=W3y!qdCH*}Kzsr}SNQqpg#>`dA6v&WSpuJduTcF2UJZwsnHDSqiMMQ_kpw@MPl_;KW-3HHeK@&|bb0;B)d"
    b"Y&*O_kul#+XCi>8+FOqux}+W)3$UHm~2Zoc%Nf5NenN&vt3K&Qf&MmwVjWX1g!JD5|feqz733E&~EN$xUn3qx?M|XEr$ngz$)L"
    b"vOyFT;$%&jgxx68r#^JlizKo8LR6J7<vKIMcr<9{uy}?D?NeWbU2vYKaQZz{-0ijgVZ+~DcatWC!o(8wX_gwk;UgrR1&w!z^0F"
    b"Sjk_6TC^S}q68_-7sW`H}PQ&DUNotj#-;$ttInEZNjQWGiP7F^u5`+7OnGYh+18w+;nsoftrGRXQ{eMyWwo-Q}k8mlW?|m<wz6"
    b"&L!oV|0QL7H(f*vc9PjV)rn%rsHndvxmrgQO-|h4a5J6;AW&YazA|DZw*8l@3Hl)W(p4BKd22C}SHZ2WPSNOFwpp;$bNj;&H9K"
    b";YnsHm*iZzulqegO&oC&NwEu#Q$*gm4oY(GyG5e6)Ou54>5qLg1&?D256B76|b!lW8`2hyNNPC`r2E~Z7xOFH6PBQD{vh$Q3|`"
    b"S+xrQSJ+V_`Y$1o<Jo?3_Oj*zW}5Zu??TjW`>ei%Py|(2?ZU|n{@W9rI=MOMQ8y;%Wt^;$!)e?X9B>M=1@As<F6ozoXON!{`}N"
    b"V0XXl`hCBh&?=_{qt%YE=(NowI0w`JG-Nis6lNk90UU_1#m(bxx2v6YLtcN60#d#G=|8E3eUHMNc+dE<GQjU(7q?P*BKgr=yC>"
    b"5rWU&bWoDuyR8cJ-&-!VfM-cGra29^+b7R7%y5mWdT~#8$v?Sj$dHksy!EKXb~7?zs#j8YP4M(>YaE%wD{%BGvg8$^oWjq-u*r"
    b"_Onf%bY1Zl{-yNaVV0{mp))VY{j>19r&eNL!~Rh8_}(pD?d?kpV9flkjyJn7Q?FTnNnoTOK;irdgc~Mvdx4Rn6Lw4Uvo3L~UZ4"
    b"$ois4wJr+b6%Xnu-}V=YyEP37UCOLWOQQL?Ptl12$c;F>nt{kr?dGdZ15k{A)B!`jNbD4U|2B(RvLnIRknIk>k>i+_wx%lh}Eb"
    b"7(}F)=wtD_O%ES9a?bg;;mYg2U9y~t<qoM!*ZR_VD+!kJopKGcK)|A*9TYo77JS9(?zyWR*ls4>xhoMhJ^PQy_Jxs2|>bwdqR4"
    b"8$+rkD2wCm~bI*hc9(A7<vC%eR#c)pwv57}#0QQF~UDrxq{-D4PVJ>m~#B@DPc@bIZok*4rA1=^0w}dYVocU~bCQsX0h}%s<K!"
    b"v@f8qmm}9mq=&;4xK92^VE-;sqgrGEI0)e}TT&VCgj8RhQw(dt4iyXaIS%&%bed+CrL2re&qzyku|B%Q>DNkcI-Sb8}NkGoQGs"
    b"2vdsSXo|MhJK!rXvy9HLoFkxemX@TS+LD^@WhTRpDc$twsL)A7b~d2^Jvghwv-jD>D6IBMv^CXR0K#MF1|qOpMfhNt$g0N>GGQ"
    b"$k(%GLYBN5;PWF5Woctl7)-xqPYdz3D4Nk^FtxITQ4hUsUt#=-OuLl#4JkmWzfPp&DC6`e%A@|)GnSZoZ{<QOEke!Z(fW4!J+9"
    b"5_49x&K*<JR`D)xVh)j*7Zwp8T<Ls0k(xTHBvd#Jpl_IqpxFt@iaCzwDx|=qaC<7jpiMfi^fro)EjG29Cfeco4H2huIHV)OjiV"
    b"in&bJjzv1G_TD^3SU<6hxn9%>o46i2Y=eVN9;+QwqdpCBmJ-H+JPo(e~-|TGUXxOc&MEKY|ap1tq#K*uezxLKLAx6t@R{S92Td"
    b"4@A<0xAq>?=pNA_XVc{YCx+DKI$4n_;ws_V^yLYAMoj`qK2@VymxTvIJ;zgVhqxpOOQ+@fEv!xTLQ$yMY`nj+@Lemqos9Y*t1#"
    b"u_RYQ(~Ui)ifKqSs;ziSXi_cR^D(hRg(;v*{q-mFJ3r#SqyuHOI-hofiu~^&uw>u5m=+Xk+V!^;oppoxDv!~@YHaBC%$E&}_PA"
    b"$~xW)xt34Xb2nl|y#;f>RQ!o|Z3d0*E^;?#3z(C<lBh0P@T7)G`u9;zjT5ziLEfnhFU2UYIt$+BvfHBPM|edTGIC|2t=zW;t9&"
    b"9)2lN^t(`z&(m#vu?@Mx23T2h9k}q)39oksqO7bNIm>rb4Qfb)FWg{Gz_k77$PI{?*ZM?&{Z6OIgMLbTGP`f6AO&J0YIMV-@Ma"
    b"(x#m1;@!v3*b=m1E_IioI^Y0E^3Y>Z;zLs<z=%AS?5x0jfqaH5F^UOH*FIfPSPuEn600pkLL+qe~Ll;8gNz2G(NP;hvf?R6(qf"
    b"UEYIBEjG&D<enyfusVUFf>^_)axMT|rwS1bA_uhZ8smW<dM<{Je8(<k8g+?_ep7k56TNCxtKqyovm_jXFg2^9-Fei9fLAcb{11"
    b"L!e|;+xowj0eo6g3tIjYp6*R!m;}Bvrk1kk2kJ|LqJr~+Tn_w6Xw?}n$$1isaNM$XG28{k7aPVK7_JE{oO@f_3s>+HNtc|#)Rk"
    b"rE8RJGSfl09Y4#Qu92EpmGlLLc7o@o@+FrV(Ga#WK>P+@ZPV|6Z0#CyOzc7;he!=^a_4a^ul(KwE@aNZNkkncMr_1Kfv6Sc>|z"
    b"<$|{*7qPK+ck+?E9|(H<KCdvXL`l=wr!+hRW)wqT%2n$O0mDU5Lw27Z?-*nJyT_Oil%D)gE%t1n`#}ScDPJc2u~f&Yww#+VU0t"
    b"qWv~BL*m0bl-;*pOmjA9?`Ccxwq7pTG30eP{AFNW84;6)t`F9I!yq|EDe9d%vHkkSe%$6(N%PfTwM#)%Hz!TmbiA;RH?BqvWaz"
    b"%ePwTpGj9DfJJi8>kX%<X00{nWU&<O+-D)ew8@NjV!S08y2IkkjC&3oZuq9vA&qn!AZ@BuQe*LfTBrTU8WW46NtxA>3wTzqdpk"
    b"W#?|ibh)=!Jxp)bCWX-`_*g(PE#cTO2<QA(aSsa%L44(DLfr!HBi{Kw#4tye0oe%Nqi71^X}?M?w`L&Tk2?Z~HtKsZJ%cp?P;i"
    b"CvO0ht&?XH{3-oinL6N%FUxgiBCwpFiD2e|V!ZWt$+bByq1`;F|Cs82!o8;MN&{pwknw&bcgm8yhFtzSDPr#+%+ojXozvu}+b4"
    b"@6+ATyvwyvi?kssVR;jY~_FI`__{YCp}K>akxFU04V7)PU3g(23;5ff%10-6pi)V*1lR>gD3oEE=JgO@`Njy*i!zE@sfFnVgxb"
    b"p+FLtkTyfeY8wq;joy7z?%#+Mo49w}X?a&Vf*)7WMS(4cj-p|06hpzMi<7*Q9w@UHXiC{{pyCZOqc1iopFWhMUAj4>u-08WE6*"
    b"!qCdpQvyiIX;doNwRzOmw$~%z5yS*L>}Z0V*4_K$9h`tHl9-zkoy$qLPBhWC4w4m6Bp*=X3XxGNKC`g&DBXeGC_WUB=Wd`-C8F"
    b"f2qBG&=P4-jJY~z8bOE^p-q|d9a6>@zR8OEgNNGKW1m%F7(G8&A{R`IEhSZvSCq66$+y&KMOqcX_lh_Ze}U<aWTVB7vd8#5Y4+"
    b"``@m~XkbB%J=@Q&h)W{EdR8-fEm<Oq}dAVZ+rVIY2a<Y{<0@%J-5=lKrwXx6pH2v$hXI}?&!%~^aajgv8hY8>k_u;n=xt0TS(N"
    b"PmC@Id-=Jbnz7zRJYmbK9GKvBVw%@a;KOWD5IbHhu9V0OQWndxn{Ta*DCX<Ewh(}|D~4$Yje$~p%(>~WcQ!0-Z=1BXKAQBe|^w"
    b"v*_ozX?61U6MP!+GN{yJ<_##6$#XUO#Av$=NU?={PHQIZ*)&q!<_XV7^u77iVTm8H4xE6QuWYAoirl&wfh;MsI`m%)x4!0)x@p"
    b"?yp`Hul$H6b*v_$BbN8ViA{vs^Otx>NBNY=cZ1vn`j}dMCGz01jzFku+f!@G5T{S2KG^kgY6Yiqm_bHwPsPI{aILS>8t42L{fq"
    b"J;Fi<Prh+Zbi^K==xCd6NGb33D&@s1`<?+z`Bu81o1fbilhLph=1bp8JZGVB;3Gwy8PJ~LW4g|3?#{52Hnn@vHwMdg(`8SqkLm"
    b"SEdrOn0(QB=rbZNV%&Q?j7VdcTxqB-K8fLx3z;4SZmo-fToEaU^oLTmJ$SW6n88u!6Q9PM=T<?JIv)c)*twc#ubM*&I66B<YkK"
    b"KTVmII=QfGpLFExx@VxghKf!J^U}n&ToBX;cU^af8h{~+wd#L(9gGle4fSl9BiubV2@waBg{FH_h(8cwgpD)I6)=&9kckYB)Ut"
    b"ge+q0yi0bxydgDn(S~?}A>3pL}+znN1Ti+jI>k}AX(1FPdXeKua5I7X6Dcxin(ZVRH3+MXR<Dl|XPPjfv()*6<yKuDjAo@K{Zc"
    b"k(Y`@n2vs)Fy&%NF`Q^QK#-4LMm1`T1N*L8b&-)Lu)x7a~e3fQgFi2;M4*RKSotnjnKh6L;(Zvp;}zrwJnAUEjVn(eysw1NYze"
    b"BC6iM8oeU?Okt#Qug5X>yO|B1TtH9OawOZOwLfm5hQ-%vk|R2$JWQ?ZS;TrtC~!g~hlkZ4;y_{|)3irh{(=U`^)(B8bCYsnL-c"
    b"vomkgb+R`XT{Fx7w0**hbhPUv@NSJc>RSh0ZdXDW{0-Oky`X<D`p3F$3BJ|zrpEWEM#Q1&7dP#!Tycvu3u5SySYdw%JFm}=C3M"
    b"HK@!V#yThp)Mf4Hj#G^J_Yy`1fGl{n4AGWpDD=D(vJFR&=%W2+UPoRk8`58&2XSEpKyNQx99j!(D!J5HNl)%Lmlj&w~<uP+c7N"
    b"g0rZvDn5^<XVIp4os<tR9KnbKK95&8vldpi%?ay1)F2{g1<XOSzQV!VHU=nA<V$X|tcn?MG^iYw9w3kGv^~)z|Zzp3#f)+`OKw"
    b"e24`z&MHekqLj#fou@LbPXQI}45V*7>)t!JXY&MU<v><~XnS%HZe1lgY?Id1r=gg@;{5iqZ^_Fb^|d1-$>x(3tqW)TtvtQEYu>"
    b"w3FRnTBWQQQE7S2t)KBj9U)c@R4z#de<mG8J)7X<IV9uL3VwG{Lf04lw^p;cwu~!sE`z}Db76=!n~h^X9s*AqYD@sf5|PR1kj*"
    b"mPLz{fRaA$nsRB9wLd3lPdQhY_b^S)?~HQ>M-5c^J<2bOj=j~qUfU+@}2rDMt`WNiO-uulr}>kK!xNWGq+)gy^N_7>|S2h$*Qn"
    b"@F94M;r#C5F1u#EsB1e&i=Ll?Y7+}dFoAy4oQ{g)h5+r*=w`&)tX|g^gdi-ES<x>+>&XM0VGK&fR#w^Dkl|1s^LSVGykM@G=U%"
    b"0$y>2z6C2N&>cI=TFrs9Y!e{~r_;=OHdtVZ&l@kNUNH6lo3mLCz&GA19aZ*4-(6A$in!E7MR8rYq?uIESY2t^PFz`Pn*wRQDqi"
    b"r?VrD&8|*BERsD7`h$@|PVMzl6f?JKNw!o>GnfN<J;v{bw{qBF<^z?kLY<tUBl5cLTnWCM_scU`O^p2%l>H!q7_$Dz4so0k@;b"
    b"or9i&gutR?2NUKDTc(RC(||L~ci7g%&Oiru41kGhe<dDbXSl)wk?H>u{u=y3akp|eDk98d1&_PfY-MjneFu~APJ5Gg9zL8OvN%"
    b"c;imwR7q>=_<sX*OF1pMNwL%{&Nu^{K@_$5)IIbnkSxs~ZNa5kt+>~-18uCnSZ;3?b~&zHdxGASRN8+rHLVXCPTxq$Y}vA?3I="
    b"XsAzN~K64BYEW)JAI?#NvEeq`jhaqG0T;)nxzLsmMT-k18Hz;M+dpfv7H(NzEXJaY~KD7wpuhMvOXs|3J39fBL!Hd%`YC@#?x#"
    b"&_7kLrUyz^3qKQzmfkaFVL;1@zQd`XSyJhZldGVLfxQngOqL+4UkF<q%>JffNPN5-vDvVgLN1DX^VAillZgFj^ON%Us+amh|ok"
    b"l5q@Q?yV7YS>{Gy3MOw0DE><l6=pd8D^|6i2xJqj<4Q9FAF!f|ln9&P;s8o1)HkSF{=7Tfw?$4Q_el`}z*X=PF|y>S0U&7a!V?"
    b"K2!Bx2QC^*rm9W-X#kmaJ`oi?{%`!hS5MW2t-ct>yy+_WHdKz5a~0OUYhN-CbGpkd>LCAtc|`dDJ0OPao%GJ@8VC3OV-#{shcX"
    b"<?f!aaAH>O!X$)9-8tt@Iu8yW|2|MhPw9?jl{+-6WD&bfq>aNk0R4#(_wc(;~>B?`E22o!(dJ|~Oi3O7Rz_dG*wk1$M&R34QI{"
    b"C=OAjb1ZF)8HF&zNKg!SCDu0zz?+to?VXg_e7~=IN_Q}P5^d~ff74lP5!4enr3493633+Y=ZgDH77-yW|!o%%swvJ2S`hf^n|>"
    b"WmWV@ZntUsr3yQCFiywJ;7HC_6w82?lNU0Mho+W{8rL|XL8CXdqI_NoxlQf@PN5|~r-n2MQSpvjgTedxExTUJ$+zTAKwQYc>y+"
    b"khn6yFV|3jmwB+)NWy<xiU5z5*XP7Ysr5$j0dnB^4$yvj=2#{7(K~s$_;3fIMk5uOF!yvFJ7D6b<v)q4=A;#iN8d|M9k&00Acf"
    b"z1}fp9+X+_pjO-^?QlW}?Rftt8-W2|0kd0A(UJ1k`m2F2r53fr@@Fb0iaA*Y^9Wjv(fz7I<VX}Ln$)DigQJ{2=ove9c1`CwxDv"
    b"Ob9PiWa2EMm6ZjFe+$T1SG{<e1%`30!C9O8+Sad-n4$*~A3R|bTX+6QM!Ho6$jPvMgiFYGFq*CW#G<vkp!`qB?FI?*ER)mNEmY"
    b"?@3$6NPO7M2nMTRctDdhSf-pGas?2nGu>%%N6o=7xz0EzP)sDclVqUcWasrlfc#gtKay3oW{500?q&KU}XGbPUE8`{G<wT76Jf"
    b"p*`s{8g`?P`^u3^T>i@F{Klzd=Al3DorSz3}-=^itVpDiljB~Bhgk|m2q(-S1eWcMB)zaHSFZ+(Zj<wkAeN)qGsrL+VHlne0Z)"
    b"HW8D1-?+c%Ly$^_5QO`>uX>L6CaoWqjRkhS$7Ix&TNCrBXu~^?O-H?>&Kz>~v-tXNtB1xB97`)xtTrj#^hKuUGdwFg}Ke4_l^B"
    b"?(PaA5}G|ZyotJV_)aqnO;~&9>btVd1;FyN<TTe@ZWY~3icR?tJNWnS_yZxazMnmZ@ZRjhoS|1tD+e=jjP{{O;PV<Cst>ZX9vS"
    b"8xX`FZ$oGQhrcksj=VrN?QVmSV6<2&t?=NYxyhAJix{`3<`cbE|5ZhmEzUg@^o=4;Y-8DeU;<t~{N(onJhE*@A~M3}EvBFrZD!"
    b"H6jDqod6V-geH&^?Sl4-x0PP0g|~=^vbMQzq@sAVQ3m}w<Xx5y3xbCN6q!&VwLI&ZYXMEmNlb_;8&#4Ukf*l#i;@efg?f)uS+>"
    b"20bK+3y-Mh35QFnobI5Nc#(WQgcN`@0WXXn%Bl&Lr?|AaPIyXZ`+zopn4`PwhXxsLu<l34x^|;B~Qb|z~U#Ywra`A}nHQWSjTU"
    b"azhWbRBh^yF+7S!5PRf2i=i9i*()chMy3-y07?ZV!q^DtIM;e~knx_!A=KvCIO@QTG;`w3KpoRVf{niBuhLtj%}0cis<8_V*Ub"
    b"tlt9Rwhi4w<!28tM45@&5pVWFr{?qj{(P859zS+f10XIWaVC;1BX}2y{o4W~ns>Ej2sT0h^G+_egn&eB>ox#1=jK(sj^T0G)U1"
    b"6Cv2epkwBq3(eDizo{O>gzyu0nQZF#l~FU@YL<9a58Fu#zqdh~5sH1i-p^`%sDYMq&`ij6(%5NX;eHjdOscexK&rMMn-X&F%-;"
    b"q4j514uV+*qsCKt4`noh{?k7YN|1ke3sjAf_Y5Ng7D72M5D7U%;b-5E$dPM7Q`rp+}ttjYcI3RcS%&bZ1HbvxV9*5tsF>Y#e`t"
    b"9yO_^<ybjD9<m5fUet+d0mj-=hk0ViOCK@z=)Q$z?E@_>H+cdL}Rl1Iew_Qeh%_q^AGPh@wA5Zwy)2<eH_HA#myoqvn-PW+)OA"
    b";w|eTfZq=GPz?*o$bv@cfJ@#AE;PJb5Qhd%xyNYr9xL3mF;I>OvmE5s_JleFq1<qtJej8g&uY_gYk;NYO1}2mJI)<8HH%?U2lk"
    b"noKneVq1)qoV9Z#=2z_H8l}`*K@OSZvO&GneE#)I#pdtfEeJFSqNIItw;QUI2ThfEja1uwFd^IfM7qd3SUh#t8*RZWV#dQ{W2("
    b"z>5q=-O*OO%j*~M+bD7pb~GVmL6`7tCWgauj7vQ5>IVNE40sn3VT83zA>kTeTtD<k*JQcLw|wx*Lai!--qk0Z1qI=A`Kq+L1f3"
    b">p7I^4!v1dJ@+2ZrNvi{3tF%E5sr);T_9rz=^}T`rV%WhYRITq4xc!voK6rgmv0!tGdM9<<{95Sc33Fz;es-LwMJ1*k7DgQVpE"
    b"=shSUf|0pI2b1X(|K8l4`wqaSEVRM89kU80kD=S~m$x=Z3o^wG|sZ)l!{~4qtGG3IX=0<Ba0Ha9@h%4si$kgP~vw`hF@gm|}#W"
    b"!$uYOh1l?pGjIkF@aWy&b|`;v)U{y9{_M`KeetES8wRR%TeUu4S2lF4?z>_DE@BlXbU3rIU6VPPt#W+YCk}irtfp5J7T#V<lWQ"
    b"phtOtIR}2l`)&Iu;z<3_Vb3r-Y}ca8wn@2Ein~h3E=ztVX46~FbRZ4StBV_^G;%-ys1t0h1u?w$$e@jm?0z|xet-Q>M9sF3el<"
    b"CUqVmFI5KKG+AGL%g=jMWYIvn>B#z?TwNxw4o+%j~n*%A2R_I%J9AYb~uPj14!jewAI^$)!r#-nMtBN=sBCcB@#vG(e%{?+X-1"
    b"$s^J^_F|rMAM(r)e1Ioka0dWKGdA-T=xu%+67z~BH-?swV0mTrpbtDmZp$P>}xQwS&w$NkPL};+3I-=5n+Ma@R6b+tG`PRcB!-"
    b"@{d=P?egEs)^!ph+@s7iMTtnP;d}sY*cSo_Hg}Q=4m@T8y)U_T#3>p6@TO*!Bp*(q18u(&=+~zC3KQVN72g6ysfd0(oDWg?;=g"
    b"yR!>Jr*(vd-e&cEY7)EajC1Pjpt=F6#rrkGvOmpWi88ksx~l*=<mumL79?Bc^l2xCXT)p1uu}#tdcV@R-gzaQjD3s^3;5hJZVH"
    b"OmMkJ9QmZH0<oCl5zeiXENhyx6};;#+Cmb>?593Fibk^<K!b9UAFUp)76o(|*<VI_=585%tDWfGQxpPS!D-9MxPxl*lT`qjMSH"
    b"3VRRW_huF=hJ+hfxj?ITH-G8}G#(0nt@NJ(v@ZEStE;JQ+zJf#t-SGN{2&WXG98Y^?}1O+acs$^L-)_Un>QghSdZxaM+ziE$ev"
    b"+@=h$ezHSJ=H;KAQuJw9D%Lii_52Annd+cihDYMLTbNj1V%bf#9+o&2lGCWFP;~D>#foFg?W0T(_QEAti0nYpF2(gA(>LgI86|"
    b"}$#R61-#*A84+_ISNh>|63QuWZkVu>S9gKGAQ3ndHy}S39|I?<+IA`q0>En+#HwH?{Fh{!m{W=W-oZa^_Bo|9)j(0ovec&|PBx"
    b"H<4yVWZx3%Kn0KYFu%M!}<_m6TP`JDccH-hkL;d(=lgi^I3@xE)nLmo3*hvTg-xU|9}z`zTEXn%9i$DT8cQ%`9ox+=kcIbetjD"
    b"S>&OtK(`R}%cvV|!eK2`72OKfUye@$;JqYqy{D_ET*%-sFJsm9rylv=y{G1dDW}>Xm_wwYV6{pOrsUZp2}1;T5flb_&C#@u4s&"
    b"^DJu*2=d2bAjbC&o5+dVGH96=Qst<IshII0a&i9EmZ_X;t}UVGN`p^0csEiQj<2|Ato_#<qaYl)1p9O*V((sgx>%A~Ua3i$V%*"
    b"fnONw{s2XzI+^`kauvoG-v)|AFk=U<ClnrRWI0hY`0$_EK;POR%_mNW1|v%vnG(X7Gd;HQf2P4_QDpnw76=y>-g*7EzZB+f8s*"
    b"Z!ruGjAX+XS1ndD~iL+Ju&|^;{-kfw^jQb}u$5JQ-T(cz^G)|Z|eQ`lnlbt-7bgyN#yR3o0(k=rnm}oD@fo;=<_$Yw>_y4I*+j"
    b"y7J85&7DNh0FhJ)IH?7t&12qJr!ZW}F~BlRSoSY?wq(@<CVs+qm@?qOjB0z_OcCllA=q4jcC?3757k7TsM4+V`>?RL7KRA_F{Y"
    b"C?g|Qwh21|)@+R$WXy}qz<IbVY`xNYF(ZIn_i5BEw+37oc|jC|wN_dSC4O1)nM6qTj;;KI@R-LC!Kf|1vz_f@*iu53^@r;~j+W"
    b"97R1@FNEm!&0AbA*;@$w4$q3zr6q`+fBJPI~T(0`omY)()A_fEOv=x7&<!o^F(u)?yx_X?Y^l8sp9x(=R_sO^$2h5Y2AQQtZ}{"
    b"DKB7MLTl|?i?keD$A@uu)7)%8^n~iWEgByaF$TmCM=OzU+s5oY%Gpvy+awRwd!jTxO*DS%PU>UfRs*-zE7??&U6hevepEk$<B2"
    b"DL?St_KSjSmnGa7r^fu*M|Dbe!E)@_*X05|PWRas-$7&;ctjGV(9%;4D`1=i2B&@D!EsV2V;9ir&=6ZVH`K#Sc`s`SbHw4_Yr$"
    b"q5%SZ&CEd_<kt?S3!u+vag=Zth@{=XKPn@XS*X?tj2t+r%KW>q+#a+IMjqI<<**MbH)=f$MDxkk{PSPH)!`3X@HQbdr+L+*VXt"
    b"T5#)^y-(V}S&}FTfp42!k{--|4lCd{H;wp8)^m`9YarHDe=%6EXnKi3GIwrij7oV+8has^`&&pO1F*1AO90_kU{JQ=GTy8-F|9"
    b"tUi@W+rJXV{KmQuN{o)jyg_XP`SV95yLxEM`cF|{*i>dtG{6p$|?!jl1A(%Vrwi=40;$5X>4fTd-@wxwBo<3)a7=3@cE-<M<E#"
    b"L>07oHZC*&0Ah6J-n|!afkh?VRYsK=kA&i^OulIE072EoJsAuM7Sd@=Rs~q<VAMdgb#wFx07EQcb~d}@Yd_(aI+s=ZAmQEf(2o"
    b"TZbi6UWwE_Qh|}OK#7SRu-!9p%mMG#bcc4TjR%;T+5<YSc8mAVWvi`9z40^U`pI7czq+(Zpdb4CH8F24xO%8x`P1|gT?&iqAOw"
    b"@UaaCA}<A$bt9kL9<folwrce<DmFV%V6VFW@o7F`o&CN2an{_iziKt6uqY0cY<c%w#NdV;kF$I268N&969saqH2pjQ=DLEN(_A"
    b"cz&xlfQ~az$`+Dg@39R=;IMx=POT(ahxS76eBA6rz1k$IDOaAzyQ(hf0m5K!y%pfwV#!^3{8c_Jqek*(3b4fSe@Y%oSv4Vru`S"
    b"Mc9j1H+JN7cHA^(&ESG=0NC|aMP8wGc}wt0-+1oTZqonv~)+s-qn87eId79g1SQ?|j~#Y-mK(8yslW2XiKXR&nGIRZ5K(rfX~-"
    b"zV;ggwt|Sjij#dR8EZNXO;f6<BsRxyRzN5JUBn{n5*~_`XCK#xVZOBE*Ww%FxuC~of5Y7!1x%0I$o4NaK@eNm?GLrYrOK?@wEd"
    b"QXjJl|(Sns{vZSc$=srmY`YcogK@Z7CO=9#DVf0O?{R&S*FJzyh3TH6md^5?uvkB#KzLvl65)%*It4vCPE~#8iWm1zu%9{vLdT"
    b"&K-FSYp*V;;(5^V1>)&5+6MHNRD4xp+$F28t+IK^DeO7N5b7x_4siS5x+gcHh%C3X5SQ?C&I_S~*?;_3owM6iLvDI0@D7V7s>K"
    b"Fl9&V&IypB>$qq)swA!a-!qsPZAl^au^t+;YFeWT9%+Xk&8+eE8z#^R{f@A5;sr_AUT9su1xUFgRa0Z<f2H+GHFwlmqn}}-Ot{"
    b"}|LdV<4dM!8&Io1s??|gr|YsR47YJ;*Hx=BVmLM_#Qq1d{ubG9qemYaETLfP+M6YRZ4tWB?XP0_Yc6n;m@+a27RGyR@BW3NW37"
    b"&5CIm7b{HCwK}3g1>L^QTmjup{z9CH9_~H*zhxH&kIU2D!+|{75^<aYz&^^z3dh>S##fru*E1y`})nTFZJ&pPfy1#Ow`tr;2uN"
    b"?3+N(qs`b-Jvi%ghu)1ZeZ9KUUrCw?jsmmJ`9V^+%Qch=H{;sm;_IABS^;%I2@?J0KV}eq3tDc@PW1qVrPK0h2jmSgL7RND095"
    b"ps7(Ky9icjA_93@$AwC=rna34{49(V!_ZjlY$0oAI%iKHb^iZ(85P&TmZ^c2;U<l&kMA<StuhK&C&r#vemnNfhs*u;R7H(a8ID"
    b"A*0M?{pe>2=5p(|vUIS`6FC3l6H5(^R(AzMJd@Yc%;%*XQr7oNdQ0E(pICpc*seTGi*G9d=@2zgb2W6!@C10e5FR4;_+|)Ky+E"
    b"u#be`6%Yr>?qm%FDTf7?mkzn;ZquxR@7B&K+umW(qTw<>X`FDiuhydj1jF9O%XoNbU2f_G12GNO3K9Gr$T-QqH6Jm0@T)?4~;o"
    b"G21$|2y2Wjs7)P;L|ujjlt)wBunvOT|HZq?ge|0rCRrnT5KVI1#&ryr{gktvS?t$`k1x>CW>VE9ua6>F{U)OcL)etXt^htm1r3"
    b"3K)c6ld3(}x7vOkj;`p1B2H(q>x|YjW-j}`qE**C801tUl$%&`_L|USO1(aKgJG&Jr3I<8*FAl%UxLoriN3hRwudMz)dn4)i>T"
    b"i=yN6pb_T(?{44huz7#}hCN*Ts`b(bKLCwKJ@`8`5l=RrvfL$-yF6Dn(ll(d?e_v;1#|1aCW1Mq=`4H*igX*}<sW1w)66u6Mcm"
    b"D^tw8CAEo0o85O6YOfe*-}j<CGpX2mLATLxTNqcxykR_Pk!)91C<X70)seV{dnm#BEg(H2jvLW?X(b?2xJ9z0Fj82OrlonE-78"
    b"C(bi(tP#e+{0&?s3xF14d{fnH1)wco=e{{8@;yjfqat|u<))3o2k9ZG>T{V2v7$5B?L{=WOJA(M!RdgK_mKiuwefYE*0F(lCB2"
    b"Hg7}-#Aw9HZX;!Rc;LBiuae}`>LQ^3!4Fu_4WKbK57Q9P8&qCyvN|kV<mK&R6Ymc<b6F(Bb{D_7&g-OS8yl%J>8rN?kP^M2<H8"
    b"@Z3S2H;O&!09r+x$W#Htrl%n?(6yg|3U;ZX_aCdh?#-C&O2w;a228D+Rdgto;mrf^Q@!5>DLTT*>_g`&o2G&?M{g@=&=>WGoAA"
    b"JK{;2S6Qc8(0`%<pixEXq@}jaEVb5X$9<EwMrENsk=G>4?D+3RSzZP!Pi7hPgS*O!sTJ$*M9IrBn3g0_;j)BvIn*#yzy|<Gxwe"
    b"pwyAX?6IxEOc)w)(T^;I8^6)|H!1sy4^#HkUSF^CW4=4QqmH*FHVE|F3MF?P(@NVI@Hhp=VDrt<Is{1NJPAS=aItBE);%8yDlj"
    b"Ng7#6(t7Vg8JZ(0^zIheQ_dlJ-P6yRN~d8@7Ht2$xMPHe^EQZAwP>+P~<$#Ug9v)^?WpIQHx9#0i3AI4ustJ1{%AVI|W!TuvYZ"
    b"p2V9F?#`KAh)GeeLr$(nAbU3l6yXetuE!9vhdv}+DChbs+wfqLesaRGaQ1qDDK2uqK1|^Ur~?%9i(ZC%_t(UQsXLfCgasEGjm<"
    b"y-mMH4?(KB~{Nx$D%`0aT$nm7Iwa0p5^0tF;+sI@W9ae9c2kOwV-Gf1(ry9xascXCXEL+48$63W}1IpM_#v9vae7=g4zVg5tb;"
    b"u_-NqHJsAhW#ftGxnmqrJaKq`ZY@jKNvR3+1Bc&{uGR@VpIY3@ivLZT^x0MdHh$<qo#2J`qYLPBL)eQt4rvl94~`q|*YeZe?hI"
    b"<lCOam>yG;h|wm2ryZm3^>YrBaq&<Hsdk4Mwi4InEMl?~aX`Qqh4C%Z>1+Jcu0d+%Qu9r4d5ah{9wF|Dmbo?q?XEKwHFEh{dPF"
    b"XB+A}rk*-j3fcuT}V+;Xw=9Uc8DA5ix<YD{PB9oG;W$k<p$QWm`{G6>k6hRqU9+RCZo4hVOJ@6+$PKTFzh?y7#3`BArMs66z~G"
    b"2&wn;KF(S3=rKGj>3)y@ot5cq9dT)Ysj?)-Z}`U0S+xq_bHL`hMkULrEQwkJLb)uCV~~@9u(E!;f%4hJD23LtE`7*%g}`S2)e="
    b"~6#60+!`0e+jm^6zj{yxn-*P5gjnG)hTovq<Yj+A10F|X=BWPY-T=8<i5whD>>m4Qcp&`@hXx2;VyU)RBIHbZ;I}RC6!-x6`j9"
    b"uk=J03&*Y=1O1hbf8G?s9FQz{Te6SVy-@lTtQR(J5+JJ^~iy?-D;tnyl~Zp(xJD_reorQD!aCc>l`57i@vM9X!ifqQBS&mv|-K"
    b"D)fu@t}xxd9LsXG^o~{z>qK?Q;PP^fywneIQq&GlX%=;SXv)G0mxTM&wu+@apo0qVs(xto2QgEm(yw0EuGqJ)nc6`@Ta(k87``"
    b"xI>jyT9M*ICD24MpJUF;a7t>1Tj_Np5gJ*{XaWlg9cGz8Va_tz2s58&qRO$$Wp5<I(6c$O2Y)nheX#78gmK*X!2AMcT&?YWAJC"
    b"3`ihY}6FfMMvXDo6T-yQn)Go#rIauZ1v`swt{0hB0tq#1^ly<T(j>JzZ2gzoRa|QE>I=u*$EPlV!qp8F4`rkpz%6`#vJ9+-hIP"
    b"w{GFF&FfoR=<0%E{i99Q9p5SJ1gs+E^hU=G-SX9DVfTJGQw$SWUTdS+{!QPq^C`WUxJIelANQ~R{?7SnDsP;O-28|TZ;4Pih>{"
    b"S>00Q$Sgk;SKv*T@{uE{=$)2mwPxr!?l>){PZ2cd^=d-vs5x)SS{ct>CZFLzC}da>x%_nfsWa(Mg!YhBp-BvK*nsZvH1_t~ujM"
    b"HF-y5&jH#7l_swKqz$dH$HHsVt-y6B6*8b)sU(Hv)VJ(0g0!}Jm8vhBf0kYeZhqppr2N9un?Q3Ed#fJ+Xg!*Py&;%xL1JvDAqG"
    b"}H(IL&eXHvjBRNVi`_B0q$acmttQ)~0wt>Gk%(_#**xB$*TP;rCUoZLgC1SndfOO)?Sy-V-d*S<x6N8qD&Z;EZ0U6`8T&KfkV<"
    b"a3)ib)Ip*#a7krI}wj|tXz9wKx@u@;=@LOccQ*636e3uRuJH$F?9_?zZ>05fRJq<QukW)6o<nk7k=MH_xJ!43q_&vi~_YKVrnH"
    b"{A++{4xzbIO0iVoKhH&b;JChwGZt!S?ESbS%wGZXKWy@d1=gt#ZBc==ndXHmfAhShuBQ<fzE#+>MT)uf?Rju6%VMp_79*O1m(r"
    b"z(o3@*SHd^k(Dd^NO}AQV93JU{voSN<s%N}}wU?<NeB?o;F@g{@9QLZ(TTH8(6cGaJGo+u$<P)Z`?S;lw52)#hs5QWCtDIQjab"
    b"HMTw75^~$}t4<7<&QPQV#%aR*$J|~2_i+$$_HtVcxFx<@K2^NaCl^4Jn3t8+vgY83JlF71TKAt*ACjo$oE?F7%uJWyQopm(!qY"
    b"T}l@WV)UnRi_wSRy)->oqd;T&K3QQVTT^wGTSd-}K`NhmGtisa!~H@lUHp`mBCXyRNBvtTBVk|A*@o;87ml$_XYXK@%BKRu(yd"
    b"DAF*b^qvN)==l<W!*oP#ES)>Dp3m6!-Pw3a3trYHz;+UI_@QNSLfxQDT8R@GJnU&*+CSVtw`zMI^`mQwSUWdQ{0vt_dT^L8A}B"
    b"xZozna*<W;74hVwP6iZ1mM#EF{-lMoD?Q{GEcx72gMrz#SxN{2^mlt!MIgISKy?B))yFLTCvGUGfV+~}IEPR{=!8m(RW$6;=@X"
    b"Y$XxN09lk}Iv4&MR)_Jlyu2%+`zo$eb9H6{_1Tve#i|R^`3J8z=fyY*XTo;{j==xx6pVm72A_G0s!|AU%evB^h1&>rgIED~xfj"
    b"Nwx!-KL}xFNETGE;Wuu`77*>CNg5bF(A7l-9%=mP`lbZwo8E<ZoZYY%Fs+{VYC@voCgyV|o`w~TwHt=Iu>}r)kC|EacSLP290$"
    b"mfH`H-apbioc&2>*sv2dqlB~LrtjXhnq9^e0MBj+4l()H<AE>#M^A@6!yNZwF794*^HDw5Z~{B~$E{LQrtKo;3M{s=^UDTT%oI"
    b"g2T26;r8nb2@f*eGhQ~C+f0rcI8{x7?qmhhc9imV$sEtYyq6>ACxBJZa=zB=fY{Z(=*wg$ToeN%lT6O(z(+}h;ac`cHwp+h)p!"
    b";yHt*DKlu`GgM`RJ9#6Kwt7Xul;vL7Suo2T_55`dp(!-b~g;71}G!)H20Apz-g7$52C@E`d3XhoL&o-nV&>vo;R63820ntm+AH"
    b"Be95IVe95^)nrvRVuEs$V9YL1Bcw)`Y*KHWV}v*Ld49#v9_FB|taE*$GAHq{1+;ym6s#2{X*Li~Wv0qlSB~Ai`^^$E%Ov^yhM-"
    b"(M}n6pK}6wX7mor@*At-V~Z2gY-XlgDHv~|)MoL8WByD0NpTQx#RL02AVjpuhxxYOjKQ*$|GgY{1yFlt3g88Qa-6t7djgVHJ$d"
    b"jcxE`Q<Qu;%q!s%mEMI2hnm-*29^X`^v#F|q7>`i)G?_G)9Vj&zYD9CK7MWN6PF?q9EC!tsRpWgpH${UuNbYIeAD7xHTSt#Bi6"
    b"jSd-QjLbkU%0e|?R~c`dn3M3XD%(zk5MXcyPB&UU6gcpC{OJAK9_PepKT)l^c=DOgJELyj9N*jpid#**h_PO&boW{z)bES{NtN"
    b">i)=1hcB^app2;OO#(qxmb+4^HoAlqyB(i;fz}cwnc^i2-NrWL8Xc)&DggnU#$!_iT<Q0;(I?&^q$8w2y@g`2FhTZm|s2T^XhP"
    b"?y%O^n;rENvUFiDA|Dj^7_vnf)}cZDq+_dgmP@wYmJ+*=du|w6Ot@hyF;PHM8clw#b9~6iHz;9FYaKubp9c_Qdp7Odw(xa`~Op"
    b"Xdwo4&FG-MV^+4tF?DKX_N9pRe7w|hB0yljZ#z72xVM9?VcTBj{Lwv%Ua^&q>f5DNUg+D1FXr3sWP(-85UX$R;4nb>M=LG7zU-"
    b"Ty854P*8qbD?5u(ZcTP8Va&>dNZ=>)?5Yz29!w-F(62~^|TL<>KKQ|ZD-1Q0{}|5XMQo-~=Wa1BUyQbz@UP%V;-eTtX~bM;P?="
    b"=5YPey5`0@C<1B7+85JLjuyjBTjvfwCMyRScEr{oJYzVxqu*$*1s(RGQhDZ8lusM(9s*8q&+wb(%r(+k1^Gnvvg&6b)A!i8Qdk"
    b"!d#pQ9FF^~}9wGO&5I1yr`y$AUWiZldwwt>fUe+?0&mcog@b1$V>IrFHzS-5m_yo<S1GE7OqR(LF@QN-(2=RtAcZAq6@zjyNn^"
    b"I9^-sNnlmrGzitT%3_&D9y_4mlmeXIa9I2a%9A8*2nt5Mh<H)KEX~cSk^`7!x3RZ>bY|Y~<n<gBs76XzuDGjcnune@jNXGS?70"
    b"Eae|xQGd8gw`V-Xcc{-)MacZOv-bHTpO=hR%YVc`SOHnAJZ*@CA#ITcEK?0ELOm}YrA5Pwu<&My#9SpZ;?v0Sbf#(L#6-=#_rX"
    b"s;os43mwIJZGcAi2Af9aWQ)SuM2sxEYV*JE`Ty<3)-28<<iDp(E(R15C1!VU42$gN7X4SP=NUE_9!W#-kEUeaM1*z(Bkjd-zyZ"
    b"EtXLOgLo$D3%m2G`UgMFNLKH2T4&+d6EZg(7*KSrNDpx3F;^{coA$!#-e+!h{N(4)(S#gOrgD|RWdB>;5C+ipD3m0vX6t^3*kq"
    b"|WwoS0&21ylkzx&E?HL1$grJ!+WOlMO%8|=a;#WOFeeA7*dL4?jTB>gx+(F+=mNQ&K?vddwRyweD<&rY_omx<-PQZ+^*tzVkB="
    b"P`rwVz^<LTq4Zn}n?;$(!ay@v#(>(z%mY%Fn)XkLzTN(r=%!R5f3+Iha$zpu}h~l?RiL!j!20F7$w#$tkZx{tD8)%aXm+xnr2O"
    b"Hc`1d{!RbBCYJyKWYl&w!|f(bn6n=#j#l+8D-#_~uzAJ8P=|DYZhz_=N9rNe=Aj}!>kKCM%MBgEF+IdlzjWmX9tH(Gvo4kA@gE"
    b"k150Vtla9E@VTjmvR>a5O@+p(5(&;mbaMEr|{3pSZ^4JQKHI8!525eJxm4pNby!7z)|GLNHmK9!=K&NE{-Fg44xWN~>di4ncO_"
    b"TC(@SpKPzwg1+;@|)J5wrtDvbY8_^(-)IpQ`hIDGk|1a%S*%tN(ccGONF?`2H2O3N(qlCUmd+|1MafOQm;K_4>>M1tammcJ(yo"
    b"B|4GZdCpR6PCV@*Up}U8u+Gc5qJr5Q87^2wjOf&;==Pc0*zSHn2iKgVlJzn%1PVHpX0<C*Zgj;s-;Hg5EK$sM8_)@z4%$x_VZ!"
    b"bcxnVnXW{Vi_w%pov{X8aHNAI`$i_<R0rh=wJ}VHl}waQvw2qrYWHVo7^a9Whh?k&^>jgDndmN-%BK{MMYX_!Mq<oXul4f<dhw"
    b"R@Pq};U@CcX>Jhwo3uuYl|f6j$q<<Gy-VPEXN-w5*~z=q7T*ulve1xs9pP{LX){W3g>f4j1pQeg^Z6%uBZ6KENVM6zf=52(wgv"
    b"gaj`*GVKd+HY^&_hhjmN<ZvbZXJNcI4aNmqESj!ZFM!^V()P0Vqo2%E1p%WigKGFzxdh0pV(PuHZ(_VrEaI8nGtH6qDYeQ(kn5"
    b"KzM+%ETisCNZ38VgA;8op>S^bp{1WL?^R_>BHH6#n)jim<-d)xX8HFI6PnH_jQ#<m7<rhg_Vu|$goUuD|_}sYoP4%Y445gow2{"
    b"dcnqqL2n*v@xqh!}**rm7#&27WCULC~iC@#d^r+E}f=Lu@maFuq*7Z9hTQ!G)ubyJyY|IZlZ`TOZO0B#4yqTbua#5F*Ze?@QC^"
    b"wdA+J4uVXfg}W9?rLq#!&1C1L$*mVH-TxU;^|BOXy594^;sk0<FiL_^)V7_K>q&oU?G9vtWoan@By)GJU`i22!eR#<fShQ)WZ+"
    b";v=5kI;i4{%_8Xnz)5oct2vIbj1kQ-&AsTcgwK1NqP$+mjB?1F1=NCEv{HZa{~PNn6kJee5fP~G#T>0Un2f8G$3_h6Sbw2=kGc"
    b"nyWE2RU;q#X+{Jn;Z`UIvX*a=yNer*GY#lov}1e<h$D6&&MtHq0n?phkYK6_G=%_H{KeTItl2{KW#Y}u-95$A`kK`s7fp7<rRM"
    b"xI~)sNOtm<P^maJJ3o5e&#EaA0wQ^zSiN#ugG|C{LaR9c6}nV2p#uzwvAPQZ}~`^h#WM+Fs<k2%O{&P?6b<cMwwy;)ZfVfZsb7"
    b"EDUZxvuVjF888-db=ddTbrpeJX7~7z?`KEzwuF~=JRwT#l94j=BKG4X8n_cJ^v9~211eH^SASXgW0-D`#&GBl3j6UxXa7?Favl"
    b"ZX^yrjSHac$#aW+YO#GI?x`{iBca8yj8!Z2cYXcFt#Av4wq(8Z)=5?GY;PwQp-xz;_HhF%-t$dgx+Di`MYi6ES{p$c$_0AO95{"
    b"w8G@q=dDGuwS%x~Fe}&#k0y1rZoYohf85>)B@AI{&!Du<a=MQqGX8}eHC--jRI455#V_|JIOj5r2xS1SlDndzq-*og2=~Sh)6@"
    b"~BvOTKjP5poX<7wRNw)P>wTw9n(`z=o&1r_j$!6`VvV}HPf>XSSANRW-1pmYIc!@s*N#aDCOIPcZY>~OuTQ&1C6z$i|Nv#w1Y6"
    b"Cy+cm}Yw)kJK3u1Uz9dZe~3VTh&Ev8*LKJG4_<>j$CrPi5Bxj_#(g86USuN<~>&~i=dRNrmxQC?BSfK&xf$ygsDgv38j3N7!bY"
    b"j-{T=#KF8Mgdeg;AXs?V6*dV4Z*PY`PhLBv0Z0oR4LVaDbOtTB67P|%a?lz~#GU<^|_Q$Q!@mD}niQRct%XCI$^!hzRD0EIf{Y"
    b"hKer6rM`1>{ZdQ7$rW33qZ#B94@=X!_-<G$gZkR<u3+P)jnpcd&#>%)WnDlVwin6CsbvOHhj6?Gian)PpP4#z~2wANg01our*}"
    b"LMr#L3Quyk-Oq_Iww6dxOautN{pt~YlU&@GW)q{XYIfdwg<i8W{AH=GCTZAi1{}(++veIMXQ=LJ3705`Dr_*_UlET(FxRRvP6R"
    b"j(eFcvq6o!Q57Mu(3&<g!Z^jR`RV-;UZ97e#4B?~V%7Gw|h3KgSSC*i92-z||N?Ik<=CVtb!r?&A}@|kIrTuU_JKU-#JvG*q@u"
    b"l^`g_4mlC6#PnOYa)}FH<v@Pddicn9M!eojQou6*|pP$vSgOh^sNbowYMSz+#6?x_0cAQ{Z3xiC~B*8NAeq;D%H9#kT1A;;d-;"
    b"tU3zY{p-8AZ30MZ$`~FK~=7%_%xRnX=crt>Rzb!|Ie1Nj^t<mtJTyybIi7Arzh#3@QSFNGX@heYJu8jq=S=)s=m&8T<Qm$-uNG"
    b"mnSNtO4`=<a54x<?yBxBV0XV-s6mq6oH0Vz@)W$~uU`>Id61iyvEY3!B8WyYG=?`yB1J?47+PilOk2OeI@#h(oAtQ0I%Jy{q9A"
    b"8WBXwk~(L6D#zFomP&fcnP&}>TO&}f54LK#VZXLa93L8bS=xFUQWwecvYlK_8ojR%dSSjzw@uB|M|4T_CQf0eOM6|aN&bPL1ev"
    b"|?o=85k{Eg5GE5|v%%BuS1YajvC7a0`#Z!cB|qg}O!Nn0fm0pOAm)5N{r0VTGv4)p+|`d{ckdyk?B@&4A5oJ_xLE`5<#dQ(-Zf"
    b"<6TOIDs<Q8TORud6W}79ECQye6V&B$N$=-XON=3-v^#XpO&TimIDCNta3p<Re@97VOlhdUy|2Sb6Nle1NU0SKXe4+rId1Mz6&9"
    b"gnyEQ4!NJ!0>U;hrv8~Pir8aNv8h%;3Wx;P*LRbs?JbdO`^BT&NbHbI@-gha0m5>wJkjb3MZ=tvxd8yz9`WPcAlXzwjlB&Y8ku"
    b"1Ho*I%T8;>%p{`-gs2?wr&FL0fB>t998vMnp1kDKjm*9_d<2Hn1#zjPj6Jg&W`(ghdRb>Elac!So$3j5AancG<{Ao?PCc2iY>O"
    b"BgE}573XXK>767yh-Tr&7TE}5MksJaS$4Qtzl`wrZR&hfiaQs|`nrJ64Z!TX)cWL{+MMEE5%PqpoJdktP~;02HJj2}OKh;1Te{"
    b"$Jd!0EF<S~iPd<y~b_uMg*#A8^>iaZxvzMR!@qR4&;X;je^hv8q2n)BKE2U57wLH#Q-l0*5*ajFaV>eslCOZ(rbeH|w_Pqe<_3"
    b"eLo99$E5=vu?yD#VE^D#ry(xWb!GkMXe}tp<B0V(S3%Ow-!ZI)F0ZDudHWMiP?#JqfOqKc7~K6F1Kk0S+1Gr8MrU^`oDOZs&#*"
    b"FQ8`}z6kygJ&Aq-~idI-PjW;=Ig%t97eFGf+9a?SoRtY;8Tsjf|+ZOmSyB-7<^Qrv_&&XS1`knpXkxRt<m8=BPZ?rAVzW{k$`c"
    b"hN%%(r>r{L-fQgajj`Ws=e<w3Sjjq>f<?FOD~!ct4tpAPBl{)r;5@$s+z8-8ide09hffcXm7l)opp_Y%B7q64sX#^5)CO`%P5o"
    b"FXvB@FLX3vTUx0t8m{#>f};rjXNZ%d5D|sA_tVxUgDC=pT#_?6c!6BsA1Qd_CwLW8skjI|qV4dJN8?|EY)kIMg!C-*4$MV&2!G"
    b"nWj_}U1=PE+?Y>Lfhr|){+zvK@wk;z8ivdcr*q)VinH2>O<j5=PLq(B1=r1ps7`=ngS)S(7rb7#Q%1)VX`$&Ctg)9dkl3BQJEp"
    b"$p21@Sj|(^c8<TU&2%hseh0Jgcam^zjK&G6Hb7$>uW~V@7R$+r2`7RQG0tdM=XI+t-;Ooi>YM3Ve(1!=+4r1m9e~*FnkQ3EjV|"
    b"<j?eyUw6eFUa0Y$Fvb|6M7&t?1ihamAyw9nZ4t6BF+=s|7o#q{((mGN^x1=v~qI0_4tL=)3suOFxG(^S6$YrgK_b_6lQdU3iHe"
    b"1581fYs}^saLPg7#q|Q1j_VDVm#)%$i3~OgCQkcFrJ+jW_|*LHqTbYg=LIOXryZAI<ua>8lULfDL2i7cG!(j@#s&L`*%?9n;?r"
    b"XniCaO9GDcH7T{jd1YVoS4d@jgJS}w>~WKpetkAWx-eyB)mvD>zd@{`;^;X7vQjh}g5edUb}>f~0&44RDYC2k2^~{z5DKIM+R}"
    b"VM3@){YmG(b6afOq6V=Kkk(WK&bVv{9tyGqAM-gxr2<c(i{h4SVFY~NG(7M1AwOj1^;XC>TSDu?>jVE~TDjC~7{n-z&HbhYb6d"
    b"bvS>c=r>Ka@MU8G%UyF0qHA-1d!N#hyS_SvEAq{ZQS5dXux-WpO{Hgx3TLUjb+47JLYYzA40StQX+Y=Pz8}BM%HXJ`dON!l`L^"
    b"(X^kgA7q%sPE$!EY$K}UxZa%q<%;7FE#d+$vSqM%TUFX5~GctrXWA`+k{}=n#-B2;KWuo#fHcyC@$sOP*F|G;V2MEeI|1vlr5>"
    b"vO4#H~?a?V-rj{d;8;$9OFN0WApJQIfzl$J%bsxHT%a0%(<28-qVu@@63o7=q@ksd{)%bL`W<j)3cBj__k9bCaJ<8Vr&9*V)Hy"
    b"qpFC{>IK)1E&*g6S6to9y!$;GjWc=4numi@9$;x@$ot9XKvhmndbh=)q{=a<W^`Gx^7#)&fD2YzSOset+F={sq_*6DwriBf&e("
    b"e((Qn`zT^AF#+cx0&SCj<zzkT!aB=$n=&soN+g0wWZD4IP9pE42bcs5!%zy&*a;7)kks`-5x1lFG3M{U#WqZ22S!w9+<mCUZWn"
    b"~mED>r|W&us_41+6JU?6r{xh0Pn<;!dwuW2V_Eqvhh@7UNw<~o5tro*^oIV|7}fg6SJ%4^RDuxU`KuM^FI!(@h~3=zMNxQ&8bb"
    b"1ZM8cQ|4F{ahJ5ciyAp@6u+D>HG{ivhM9?NMv`wJzcY076`JM5N)J%qi!yHk6unrYB;}1V3q;dHRO`q7|wY~Z7J20@(_MG9E^h"
    b"L*9D+V6wBm4O?<I3|Jl&Z_RE=J>u85;1GIfW`8R)Y4c64n&(4EQ17>`i|+yX9aHI6^uOGXrAEi|EpCC=<{y!&-9unwWdDN&Atc"
    b"5QgPGY64{>aluRbbuC(~V3rt{F~&hI4AjypkVQ~@#oQP<Dk3&I;xeAnr$)x(?p-uMa%voz+j%B5Ve+P}0+y^!Y*v4gLZ3I$%bC"
    b"E;<lyY(@wW&JFO>Chiu~00ty{(g3xypQ3E)_i{c#n6_xuw3KMhKn>3gn@Tq`DLG%DY-yWAu1XdraU^Zdm$;W(Hl+q=gWM1}O*;"
    b"x!7GCb!?3Ckp~PJDaXR4XmOS$=+B(#y@@Xqnn-`vOGnrIYm=cYdIIfBP@8oCi5Mo5~apT5psns+K#+|zU-qqH}8U2IME=-#N2X"
    b"-DX@#^{qeC~*_G79JATd~sK@ypUyb6y>%zaw-pI?fx5Rzh>SYGA9U+@uT-0mtj&-uJHf56(l}I~X=SFO0%;HG<+ONI9)n<b@8a"
    b"?mkiazmo@;xh43JOSjW5T@nwVDJ*tzZqZlYs#kc;GWpZVtz@gc7t<_iO-Dm6hQbxuKYkVRAUoUb~Z)!Qw<RJ5IW#Q)z3KN)1=;"
    b"3E0j07u2VsBadUu7%o;8^wEO*sxA13gk_l(nwZ&%kBAX|$&LR6-=>|n<=ID2a{I8~Nr<CzNy!r<kTF81iEXKX(aISwh23|0ENf"
    b"!{A~4wPYqep}iCK~yM$!o6jCF6=!4RxJa~-xIseB5i>#E{b4z+_`Vj_y2h%v4ZCegblhDYR%o&Wh3UGy?J>%t;k{mJCCYwtjF6"
    b"82z|6%=qrFvY{Waw1=KJni@g1z7bqo!_25Wpy=FS$)+e^vAqyX373F$5aPCYkAVSa|q%bmF2|!E3dLpkni+YA@1ziZD}#ro;6?"
    b"~(JCnbKhN5ee)j)#dT|ObJ$II`<Bwg0N`AcKTR@d-ocMhgcaL&d*TN9?^kSq7`Uh{C_U<liGfZBusOtyw<4%tcig)(b9A*7!rj"
    b"8Nfz5x^y{1>0D5gb&GH5WXx^~g;${kW(2-TnwwURp#`%sa1(6(f*K*1pv5&Ima>-UyREFUUmxxeM@ZoZb)clrqYaesg|U;y{-u"
    b"54lxTUAD$L0Q*M<h@+D1XjOa1a#4T<RBO7^wB)o=F*A<Gam#1t1;Ka{E4hw1dM`?-X%GYpJlbtvC+NVF=i_!<?C<dW+JYDhYwC"
    b"0l?IguKHqvQQ@~F=NJD0RHu9`h`G_VoTkLxrddInWvB8`c7JtKtc8NPsWkG1}2IQ&#<>{0vjdt)JOrn1C6$WQiqDP@cwY?arcy"
    b"qPPY@Bl2>0-;AaZmd8y_bn}#TPlLVQiRLh3>~dl(Yl5+q`nOhu!WW%2(O8?fwJDd;D=G^c`05#;6EBW(kvN-C!QgcW;)x3P2Q`"
    b"Pj$mOMb&ntZHR1Y~VP8Opj)Yf9K)^O`jt0dcJ*@)*_V@En!QMxQHR+`MeiRCj5jPy5X3Wve;ZB*1aRt>v`dFJt9gbG}2uQJZ)%"
    b"yb;SrWZ^zGG_`N>?_u^g}a5W24)rNRPU4hKp9;=eX5aL)}mcuJJ{gFAT6dy{)s|ves5C^7ll(JcaRz;;u$DA2RBi+^sZ@Y!17<"
    b"q^lD9ab@WI*M8av@)~}u9hM)%aH^Sv`955n7vIB^*T3*h6}Ej9Aw50;7Nm!*p0uVO+3y%}v~bcq3o$&+TGkmy*2n0cw>~=GFH^"
    b"ZnG5_t|KGqC|yX&2KS#+(Ysa7TIll;c~u4JZw{(^7%DMQj^7m=bF<hn3&I|B%6T@ao2`8#qEi#dI#Md6n8<Q4HN;solzY6b?`g"
    b"R(4hakZGsl;IDNI&0%UVeg9gv&r@e)B_ph5}Bj0Q!2w8RsZmAaCJSl-&^*Sf@zaHU`3q?B#{f-?vYiE6xvtvGrcTB<!WYaO<QV"
    b"wPHX?qqqdB6y9h@e{9V3$t@D{k=OB@BqMJX^B`((tx;R~El?cW2IIZ#?HY%1#r{A9+{D5mHwWPqhqcw9D2Ne|W79mnMJduL@QC"
    b"mud6Pd|g0nlFF*ah?&c3*?)3x&(LbMw(!7xT1C+LV5i17NLSGhy$VJQ}50tmQn%!M_n!CuNgTE~XsNj-r%~m!%#ALH#rOFmK0B"
    b"L!%4F$BE|2U|wj#x{k~E$Qw!lq-(LVR0Z?T_w14o8^y>_K2sM3ly&GQEk08En0(7eyNsGP5715=Pq}h8MZS}@-1!hS?pOJkXR#"
    b"!^Dl`4K*KEq`5e1Iu&4_!Am`?$JZz*}iRV#;0XZ;AmIo2}pis<yw_@6=zQp}OT*pmKqD9*gCE@F)+{n)ZTllB1%yyXc(gNI_|("
    b"OgP{UPA=8^x^1fr>WgctX33Dc}_=<qD5<~QhDBwjQ|@=SoY?47?%f0vP#wF3uOu<A7QyvBR#n?W|h3eTS&sn)wel!>_%t)trWZ"
    b"r@eRie^4Uk48fiI<VOV>Ivu<+fv%S+vrPUlK$Z6OO!L5S22HU>_Oq^<_y%n*7p)4S0e#1T2vfH!WrGhj9$<l4*YtxI}$!R>y8v"
    b"`yPfF8$JUOwDb2$ZNVrp)iOL4q|V<6_p;=R324sI_4A-_ud0<=Uif1Y2pOSgdsdxiAUz3zo{l4QyG$lCw<x8UGMHRtgix<7Tu4"
    b"8Mx2%g=Xh^f`o0An}XVDqHHxYfvo?>cKs&B(}H2-r%QV|%JA<%mstu9)37dH$I@t;YJs?vK3aI3z3duqU1W|Ez-siQ``$()%-q"
    b"BsPIe%+n)2m)2Zcwn61?0(WyTu7%01(xI`Acogv~<|w7XL=^oO~9_4iTaydjOaq#abENE2Idy{1Dy-|mK$@V=q;79rf`5#%WM%"
    b"Q9@DWsgPo5B$&LN*8}*f<zYD<<=VV{7ZqQ<DlcL$kN0@P2^4TfCP;jXa|Ueq3bcTBsUgISF>#`hx_+<s>pk9G0@JIBTMK*qrfI"
    b"Y06jC+IiDgdXYJt2YFyjSi#b_7*?0WI=_T9j2!t?I3bZ+TO5o7t(&3%OE!g0{4e-`*A##-_BGARKc*}Deqjazvv8}7SRL6+!iS"
    b"#pmIH)8kbf|L>jQ7SU*@3{X>r=NTxUv=)&npy;+?8MZAyVdu-*X4~&G_8$Bb0V+R8F<B(~)nDJow4|-)2p-#XKk1>aJ*qrXW=_"
    b"BBdPAgX0!B2(GM;jXS(5E$=5KL?cafbd`2f%qS0_EthGXAInVG<0ki07IjLaSfELornGH8k(LddZaIe0zS1L6dGGO9k)EKOseN"
    b"LeQ5t*mJiNycK6dmLJeg2SLP2O)qp`h|J6BXW0HyF~Nf!1p<`#M_GbhuULbEMVl*~rfM{Kp-xZ7;sJ8Zo0a~so+ZR4|qf-zz`q"
    b"fDr$w>ErPQZjul6q}m8o$t$cD=JrQMGJiLCsVv%b^phRW{qILicc6?$6%8f>u1BXf$h|G%VtJf`F^5jkUm%Rg%md5C%%+0JU)S"
    b"^PS9@5!ANLcrnlkv*<nUcOPA?=KPO@Fi69Bqq@?`g(5Itd@VGecX6Z*iZJg9ubojDZKCj7;lQ%4SIXd%77vUQtvTXJ*0nf#tA>"
    b"IeSOZag%6FigX%(=3~$CmWH4Ic*qa!<@n{@|p(^>1$XJM{m~79IrP%uQ&6_@f;r(V^I?>%+*?UspQumv9Z!A@$3s;N5{hOcC`<"
    b"MI8mdcfDAxqQJA`T}8B7r;XkWL<M&>kNp~jqHK>l@&bq6mS4ZkkTw_zmZIy&|94vQzeTXO@7OXroXhWph|3XSplP;_WCkYFh%t"
    b"(n)yg}wJgu`~5rvTMkDqL-n8RcD3V!eMG5r$)ApGAOq@9-;ZD+YdX@OSURu7R(e;v&z=+Wdyr8CoM1+VxWY1$d48QVwx0M&2Ca"
    b"12m3S_${}yU!V;m*B8u5rOr&OoFd1;CuE)cIDxhlXX6=G>ndvApou5zWY=!_aAH4K^<k=7%@gN^hP9UIZ@s+ASy3ckLlq1{E*)"
    b"{^*egWGN(5a^ov;axyjuhN3kaBHoJ66*GJ$6o(a*pp`~nsOe0z*+Y?TLA92i)75DwKo!`a5%Z$toB<(2kE{e-qT0l2&sG_t}CB"
    b"*7SF6Q9ByS?nHd&0&x{|aApPN~GWS5xE=;I2KJ@UO+{K^}^;-&jK&3<&e9uYZj%{gyg&@c?0TWZ^>uD+<%-B_0+my|TTa6ERi`"
    b"R~|heC)?ViChx1@IT!OU)}2w_DK;fVH@zLbzZcv8ednCJ?7<Jz6DkQa{k^DGuUVs?ZO|Rc$2G>*{l<k}{sV0PGui"
)
SMP1 = (
    b"c-l1G3z8(ejw8^m#0JXDe{#9@zp;x0<(=v7_o^y0!aov4f&lpMxxepv)^VTTxWDuF?>yh<xzFdF_w_D+KGu1CU;ggQAMgDAF^_"
    b"K?$1|Uqf4`sOx}JO9KIixEd#*XYIqrMS{KB=~d5v@4=X|blJ-_q5#+)NxbLXdi^IgZd=6fC2^l$SX$GgUPT*vqR{^kFUFTcO$I"
    b"KE$gY0NKw_vF8Q`R?n^MO@cd^PTJcuHQM{XAFOL&+k2c`PC=?d5(Fk*{eUle9QHn-|^kQf6uqx<GJtg<m!(6`N+?oW4&*_)7`K"
    b"2<=XQ|#+?g2T*8q*_>TNBpKy)$J<sP}&%A&6zxnv*oZlGF?>+P9bLCNvJjwGuzH83wnAdeYxt8xZ-`xHjGoLwr`Mj0KkQ@1OA!"
    b"lxE9l7#6&nG|aEnVmJoJX$pH}c5yM&4^(_i??i4`1(@M|R|Dj`f@8Ij{G+uDr<icg-W$alLt%BX|D(-urp;8sBw(^Bj3f`L5jQ"
    b"m*0Nx>-W6te%5-%lh=|JlDmAzl{Yr-$KuFs&wP8nKW``Z@UwXCywm4=@)7qhKYXA0g^^c2-rqf+G4lf}Pryq(^FW68oTqj5Zv9"
    b"ps@R`fVLis&;s987XdAXePn(G`-USi(DapeQD*uMK4?~#R+x0LH$S!KtW>o`s~pJ#A=c@i@p`un%?WozY!@@{_DcV|JLE6*{v{"
    b"L4emlkseCOX~JLNB$)%CEw=a?ku0IxV)t|-}+j1$1%p6wefyq`uZ%kJkc{xH-D20%8JOd$W9q=mVo<PS+{fD-?CMHSpm7#d3`H"
    b";D3@+6zi;mS$a);>e6tb9dFK^>c}01PzkJ+vt&vwU)_7<3Le|WB@?Pf{*Y(R+U%3r0{h0afysJFxENlDn%0_+jLUP~l^<)p-7T"
    b"D!`^8fE6FD+|iJ^9yn9@Fn<4`eCk8RQw}_Ve7H{GUA6+({PY<+<ePyzVJC)pvO0X4ksy=Ioijx0;8N%`zKUKCk7;H(uEe*O%Ck"
    b"6+T~=;x#>aL|<N;cr->flULLYdS0ID*WJ9v%==uq=X}Am!m``mywrSB?&7->AM)t)MlH2G#bx(qzvR<@>rQa_-mLH3*~mxSd7j"
    b"UF?fI3z|0Q<iV)DZy7kMRS<W+vtw!Ly+uct8bv-7h%es^A0me!Xim~WT~4<7&5m-1!X=B0Yf^LTyY)33X;!RNg5Kl#e+jckDY)"
    b"k-+E0ds}fC0RC)FSl^=y5DDI-{n<$%yz}`WZ|6&dc$8_D>t0YlgscI&zbL9xsB}3?7Up_Aru^WL3y4-aLBq?p9eF3xla-N$cs#"
    b"9&(b{IlP#LJ{beU!d8vI_iLC<ib7$*kZRVXMNdB@Ihj*5@BK+UO3tmEMwvD}>i_5aUR^m;go`c|fv#zc;%dyWSaqvsH{=RHQAy"
    b"tIW{?EHkkjYM%>l)el39C6~vO2Rdgy45r;9YvznEBj$Ub&n3OPEV+w(@dOy{adF6mIiC@=FPqd967#5^!^y`G&mS;VZ`XITjpm"
    b"iGTU`FQL5)?RLWDt><B!zvsy-$(`rHWXt6?bF*2->o~I8Zs9tw&09&dKC*lN+2r~1{IUZmZ{&D}C}=OePmZ=H+bVG+yY|Q%?%G"
    b"bo&!Lu!5{2$uaZcnf8!GQTe{p&sS&Z4%)^&Et%F8|-R02-ozWBBT5ogxVs!j;ZC*}gPJ9A>3XKpGXevEF`9E-ODIKelc^~>*Hc"
    b"VBJxY+uyK)j21!<nyW7YuVs=O4)%43R$dg7Iwb(%bv`(yYm(KW3D#`hQr?R`?#xPjmEX-`{mfmBXQFXyR5Ioq-^_yR_9fg!kwU"
    b"h=RM|qWE<pf5`_}*@?J%r(dU$?o(s?M`U(o!?b&SKk=yJR&rg5(nrx7~zPWzcBf0tn8WHk$X6w$ZzH8=S%f|a%mdZ?&UfG~uwn"
    b"x@QwtLQ_TtGHgLT>IeTP*oQ5`&+EOiqxK>a&>hCKA805^U?dc+WX+KcA4@B$PN?ogQ|GU&vJ)ub}LqBrMwM*}%DG?=`C>c~ovc"
    b"&qa((Vq#w>JIH_L_HWrqF2RdQc<@gN;(1S(98TUaB^(l>=k@z})_G-59$xYwdo6oAf%nT%l{4Hqv_y&N{~f|c4y)Hb{2p0?T;#"
    b"L~6KwL4SDuvZb@}2fKyfpVDW}w(^C?j~NkM{r0(jQd`z7ckTIII$T9c?`$6G@A2<LsSIVWMBZqkRx_R8MNmQB=H2}(I0pWJ35m"
    b"aod$<_hlVl}I}Bzq#`)wLHUrxsbf>Wh;1Qj>?3_ER$Su60Iz)thX%8YxwC$?4MGrLr~5q4*93|miuc?{JxH!yzyj$*73-BkX8S"
    b"9M&}_ac0qoLw#R+E;$EWPl6mG-%KNmT^Oeg7epB4dLe4(RSu*!6&qVQLvU!AOPt#mZ9%$CW=uSv{%`TEe<TOqI8BM?6Ec}F|Bq"
    b"g~z8SiqPj+MlPyrXV}>;VhF63L=U#+-~KFE-CAVShCVI_2<o<}(uwrua2wzSB$1V{<{LocB#k&gRS~oJm%4L?yAy){)`aFx?$i"
    b"WzIrDyoskxkq3C+IRUZ{zF&6IomZMoZ)ayqx{z$Xq{>O%o~GTmKP)v!j$pev@ioynYx9;m%$`4Xkn<wPje;VJHFus>b@;hF<k{"
    b"4z!B8r_Wczpa)Nt2X+~cpP$b(5l?@q{%XW3k$&M~C#3DsFp2@qLi*=+eY$ypB6JNrM&Iol{VJY`o|`zyIjHhF$UUYuu?xa6_gG"
    b"zkfLm<eQwG&`f0<T^x?YucLG89AO*G}D)4wdKf7$WEA-AZAe~_&wP!UytToT2AK#wZx}K>gp9HQYKNzLp~j4PhQsRQT3F}uFb|"
    b"uiIY3OS5C<U%3RP$;7H)iWAn|^hIMA;WAdC6oumTOqC71Zxwk_;`9`1Ya46=V6ZX0)^RG_Mlz_?vRa{c8)H0tVWL(m(eC4IGaY"
    b"+rVJ?^utaut%SB{|8lIz8DugPa#x=&2?>{v;?<qTBCXY6Z32ardCe*6Xh%3gm4iA-|_LeC&iK_qJMtCTb?Cw^+#1blfHr&nC?S"
    b"$Xm-{(Mr%klCvnQHapfT$fHlmlh62CkLIl_Uh|Pz29E56$S#P4y}TKZ{C43&Q&M8(tP}T9G9{r*3fVZBd^JzulkyHb!B5Kjb9!"
    b"ZGNV<icTt)sQzdsxYLq(C?G(VM?=ETg~P)_;5x$pXsVJ7MfL3-RRlXA96@;@1Q4#&ipTT1N*1&KuMN2xUOXnwiC?BJwO$rDu~+"
    b"4EApy!~v}yq;D|**#e%3F28V!>;Q=n`im7+HQ58<18`8K9Fl$S9w~>;bh&X!(N^$LZ)s=D9+jXxE9Iu<21gU%vs?Hz<H96wp_T"
    b"v@SnulddUOH!hDhzU2>YNfB&&&w=V4B$ZL_q`Chr^<-ndY9o1pZBpWA7KXEFzsSe4L9&(7h`tSGkaL#&D1^_j3u4NCZLLTQyUV"
    b"C0^UgK=2v@lbS=B;Lh{J;}=N_ob)x-8}8@^=O7@Hxb>#ER4siOasmj>(hoMW-wyp=>%=yy8R{Ra{d4uZ6z~Az?T#QF)l$HLpN="
    b"lVzTR=1PUqxR=YxZzMVW<?O$t5E4qc{V&Jl=fKS)%Uf%TlawhBI<IL;fO7sPvS)iHnUziDfcLb=FWGBW<t3e)&afmG@*X?dN!^"
    b"IkG%N8YMS$Y_pJO7Ib1R+4?75<L$|s!3K->@H=vFdVN#4)xQ6@FJT3_bRV4_q=NsFhzn75cqOxR1X&gt3nI<MR+xRnSJ(foK0%"
    b"N&W$gUjKQyH9TAh)nLCIGK%eNN0a?`lK;aEKv&NUsG0OJ7={X%FwKpd}TtM_uVgB-9ibaEngrFxm@{Xc2fdrGTq#hlX(hwPm@m"
    b"g#<0`#s+|ttt7hj33wcGk`(%_^n#p6b(0d8<Xob|IF(<XKkXy(`zFN!spDDW7O3EFHsajO_kh@9TO(vAk(LmIKBWpfS?N$iqwP"
    b"us#sLi`>j*|G0`^<Tp$UR$sXD`AtvRxCTFR3rs%ks?G(d2vpoYXpbLqNPljM;qT&6-XuNEo=}L)mQ!8Y$!R=e&(X@53cJAM#2a"
    b"1?q~zjS22zn&LS(lSh<mw#?u%m%2D9RH9e@y4&)GDm?<W+A}*?ij-A4oi?Wv&DABb`aD*}u2AyzUF;{F2h#d6$7+w=VjkeX9Fy"
    b"zsm_396IL7%DhJ3B9yCp#*trhH9+%6`c<ONG;o(41N?gPS8zmB3UxnvOBB?Hd;$qyycCVNuXT~4q|DggM*=FTS0OMd%zL(P?HE"
    b"}JUPU<u~3g}lU-0wm$w)hKk6ke$G#hKwXHM;4bYpKB8tQjLCZYgNEVwp_N(4Xb=pdge5fxp~mmcmA8D4(NQGB8szn?7HMqu4i8"
    b"+ea^1R_cnb>SbRZ|Fv_3rNnxCo-XtP<KIp;?G=KZ2qCL9wz$#s=30DsUH-Y@IoL3%d5;iblO5=I9&dq7_LYz;<{9#KMvB~@W+<"
    b"0y}`||zuFuVb&tp=Lk_HpLPC0;&vVF%~BEs%3OaR7=bvR{sg&rVBW+e~A6auUTG6bRZ@2o}grtjq;v#byEY^v*&`evy+YuQt#9"
    b"ghF14I!U?`ggkP2P##*&l%>kghvsgF!Xe+(tb50jJlwqGWVMh>Fc9oAdB-Dx$&H*o{V8JXU;>Nfx#f^ec+N%{_EV1dyhAC5f5{"
    b"=4FHd&mJxe&Vs9xs*)Bs-hfygCVpI4G+brzE7A*Hr`?8XUOQucrne)$jy?<F)338~aIFJ-k5US3f`Qp4Y+zRhaAT6pF`C;q+8="
    b"_!IbsB-C!@w>q?)s6Gl4-{ic0BTWiOME4WiQu{JWT!t#2-HX-a=NN4q{lwV-tYO7TKBa{J?|pjNApd`v@G5so=v$kybu0zIOHC"
    b"Gg!AR1ZXmX!;>`*=0poe1s+2q;Avh0MoteLt`!`1go)6b|0i9nJx@Wc^G5PWb-hFxBL(P(9yq8~b!F>1wT3aCYtGK_obO|MjmI"
    b"Rq3Z%TL#heIg5)fgTLaA~w61`Ic=n=QY*_V+CyP#7zFX?T43(IFpGGVG((X`9b_<<32>foZmu>hUM@lg+`?niId4T=J|WXGyaY"
    b"CXzk4s9c=NP~MScG0t{-G*X0#(SOU036Kkx{51-HvIO}5Q0)VB9#7@S(gOb^q0Wl}wSa-Mv~^UnZ~;VFr#Eb67fepXJh)s}s)q"
    b"~cc_^n7V0>BA;AFX=biI`~XK&AEZ}9^lPt7fFBnu+D?tMM!UtVT5WVTBiW8TBjRNZDj;5gYKvVcpHFrY$(dVYY4?8{S%(sL`zD"
    b"etrm7_t7|1?-T4=Oc64B!1pbt77`e@s}rfX+UYz<sByiyN0}j)(6vLdtmyxxBDtYpts}1$ohRDaZ*(0&`9c*D0pZM-6|%jT~^8"
    b"q`OcL(Ca<<59Q}tKnALWvxbvV@4k`O`<I0{RNpeDm{9$$jub<74zgPA+0Ueet=M&&mz4=rrF+e#Ll)VEAf1W~=io<NZobgBZSA"
    b"uv_wruab+$9~!71-3kVa>Ls-QY1eu_a7d_3~1|Y=EeGG$&Ka<)4nrHftVea$8suUYkEh#VOYV(zsT6gl0oNFk3O}PdrcfIE18>"
    b"c2I;IT{2y{P*KZ6;k^p==0ymrIS2)jti&VnJ#Xl=)$^F-e=T$&&WSZy3yx_|H{ml;<t~1dbpVqPwVoWXie>;%@9=iyIUpYu@vR"
    b"Vcp66w&qnz2GgttZ9f<z_er{a;*O;09Sd+tVUQ>Zc3sU0bD<`(Z}N_i-^9NKB~Z+v}v`SCVI^~YMF?@it&N4~F*Tl3{>c(|Q=J"
    b"q`6B&T;PWtB}dE%!5iq%G>z_jjWp-q`8c*(Jp_TT`wn>l05R;C*>z>RuOf8Fz@2pxwX9XPnq=tD+3K44cA>dC6L_`p01nsZibd"
    b"OT2x=Lr3v-S=|Qz4mo=4znX4|wBe}~(>W_i^J`iM9o-OoGJ3&VO3Z;o`0CLELb~unW^{us&V=ozH`(@Gs9l`7!NQawDzWoXdc~"
    b"#lmNonM`64vuKa{?w!^qNz<q*7Z79$@2LT=Z7jCk>PiC%VdAc1Gz;&L6Xuyw3%r0r9=sY>7|WdqT@n&MM#MZae|uj^f~_+{FUV"
    b"rpo@)ngakfNaei!<r@J7r>Zk=*ka87g!HCb5vYZ>Y!@B+f61>@yhr=ic5Xj93%3td6Ii{lj@fmUrLn-!qdik08o>5mZ4@~Ob>A"
    b"H`Fi}q;|9-26o+g&rz^*vA+{T$M-6x+_$9vam`S#~VKmI^H0MIw6_%P)XWGm0!DYoHlv;k>l^1vo9`NGxi?2*GY594;SI3P6Ul"
    b"KA8x0LCY$NXYjtXZv;^2-vPprRE9C!9|un;6#g4z1Hm|@;MjA0@k{2edS(BDlNezPxET(E375rNPL}`39|QSW6?s?vX_(o*3lw"
    b"q%9?-jH!&hdl8;Q%p*oVVOlKbC-y>?y02M2?u2*(TWl|qH&+?pH>Rm)KFXnyZ_V@;=izZS=9*&k$_O37@?UFuZbvZSVLmYRC@x"
    b";A6vFn%hs&kr<u2b9|ceaKW-gWJ_pJcjC9<`_+auntn>=i5g&Yp0snG@c$oR&f?XW<Fbf1%vT8(zEQ`}&e|iYYN1mHE0tNaX<t"
    b"FB(LbzMm>nv9rOWT;V$2ojz$)s5*0sBDg%@{+!>I+oR*JI)ICynW#2)el}gHq_v0*nnSiYkU2py!RhS*Rz41ZN2C9fyeA@#jir"
    b"w^0kbN!*Y3I7>sh8tZL1e2K<4#kb9|nTHp1)7zKUQ?#jSkuSqYk19hwu6`5eVVYd9}|Bzh;*T^I_s*!lr1Y-C)IUlV`f5#W}D!"
    b"7fkiKJ`z5!z;P{)pSd<Tz5^9)&4X50fD2bKFH#QITs2N9L}BDCmMLT`h|J!1s+o;oUQc{S3X?<Ihcbh3ot7`uOUGt8w>;BLv?E"
    b"ZN3pCHZOW7_rWKW%{%ikx>^AEQ49Kr5YLJJL87MI>P2gEp$kQfJ(mq-A+Y@xD!g3#YI**>zAug#_ZpWsAUHR0oYWwFNvv6`u$n"
    b"=4vnuU*+YXU|JvO|)%0FMY)eZyI=BC;YjOUe<YIV)Gc+CJC)yseV%`5RLuXJz8_4_@lUInQ%w4v3tmo8v7x?ypVUxg+keNh}G="
    b"N%GKLa{TP-8}NEd?0$F+k1PZL=!H9#1dTs(hpgo;lBqN0od}?6V8N=jb#aEoyZ78pqlEVc%=W{Tq4R5dTu0+;2jy0;ChF&j{<0"
    b"@?%@=HbLux6$G&CNO#kO6TE;;8f@c+&X5)Iz+DRMs=WOzX?C#(DV<yNvkQqaI0+N*f*&2mZ44#-WVy@$ePrC+?-UkDraWKx=jz"
    b";|P;|MOrlkw&|V2}w94S;Pss;<477C3`o|J`-K?P(1$<3?%6oF-zjs2GLT?jFsn?7pY8W(pwZ4h@0mPd^_d_ebA}$*?wG8DUSn"
    b"PMa;^92_3y5TBS2gRi4O|x9s0j*nB-5lE4oM&y*pba^k0jg6w|0eTv`HBBe1IxO0GR`u8gNyj0ohyf=h_{3anzu>DfCLV-mNV7"
    b"Qg9O3&L{-d=L26Gne)Alt(tqZF)trWWCcruZxV`c@FQoO0*{YK-Jp#f`i{?a1W{<m(9*>(tx5d+V3BM^bfY5b{AXthX&&d@l5`"
    b"?0hT!k?A1=NkQPkkf)8FHCfR-e!R;*)3;rboW^p@yO{24Kb~!2`1BLC0Eh1EZna>VeYgAk8+zc@)YO1PnvlpQHndrnXyZ{N>&Q"
    b"aOYXDzh7-o0tR}7Iq+xJ$8bd8n3mkR81ECWC=$G(z|q#1b~`niSIEwj9^)U8K%-Lb2VSIPb~dZ3RUO_`GAyp8jyj(|)YHEkz!#"
    b"sum1yDzUi@u_<xH<Fy^6EJ|HU~>RTz9d=3Y9CM{<JoKK&#SDD?7IVXL(29moFQG+#LY1Tu+rjsWlPy_Us*_i<+Aez%<ja|dhi("
    b"#R1)PKqe*uXqx0bWlk8G5=kSAaB#dMy^rS+2!-&xwI>a2k0)2LThf^2$XvV3|eI;jdYuA~my%c|#3oYN}AmB(;ga%mzAAP2yb)"
    b"&90g5Nm{Mh|eDj7CQ=i)w;IH4HHVLHN3rXHQR6(OuwUdbg*_^Isw>Zpe!e)5fTy27^xNq>GIbnu~g_B2l07^l0xsr)VNX_R5kL"
    b"mTG&Hb2HvT4uCZY|08%OOcxruzyY`t3yzyhe&4nSw5U^n+$d=iB|$H(+2Q%MXns5;uemg}M}yj%%qn&M-6FE{P744Yr=@w!ma>"
    b"->c!NKhN9E1ubZFh1O_W!r|7)AheLhRwQGPEMkpP++9FGt8L^QYdE^(**p&VWaeI7J2t+q(2oSjQ2kNe;WN@je^PwT2co<nk$w"
    b"tC9F5e6S&U&u_v!J^8^o(-FzSE`{(Q9Ikm=cEN)$>a`1fUA7BW*)lXCwNjoOD-kC;-f$Uu@10No(=bFHfjF9$iA8e-C3`I5AIJ"
    b"{nBX*@ww5lCBo5%+Cd-2k2K#A89X;}v%P1;jk=f5Vy^;#%(O>~%os~J9Ke|EOFpz?sqnU{waQ0c~;Y$Y-JIbiAu8<@>0)>Q=c!"
    b"K!vVitKKpq2!A!KCTdgp)ZSv#6h+^vyC9jKL~Ng&)~PA3p@f%D~9YsikT`G@lqYyTxclp;n;*1Nq+FKK#&App-iOA6W6*{HK!Y"
    b"l(=5yble=>Wyw6IhSIC3^Mo$g;){R@3iu(8Bx8aLCCVk-HaBbgu59xcMFU~2?RJgZwnJYPOVY7i;lejfOvlJBGy3xuk9NA+_gK"
    b"25s?mXNQJRjpm8gI$E7y~N;kG1S6w5(N4uDlweff8vUC@dx=SrT=hl8mF3!_@H=})@e1OC#c{UjH;qX#+5tH=h#F#&1lI_669w"
    b"+^un5qFbW1tk>U_Rg#k2wpe4H>DaB=bxf9rN(Ko>34kY_(3wn7S5+#O-Gvpl}-t{JaBbOVa&q<_P=?2PYLyE#|vjIQQ<vzuu9m"
    b"Ho8~#(o4Q<jk(108OOR8uEIqW}Xg4cSF9(LG?wuuzyCh~;(a*7p=z^wy6aw(6?B`~}mz91=!QURYh~I}Uxe_=}_a|9Gl+>ehFg"
    b"jA4B8YSU-gf^VSFcF?c?wCrUdgabO(|Y}{Y!v=ke-E+SAXE?|C6JG6!S!ny(xjPqL<_f=AN@_pcC8}D!%RzbDx|MwtOO0GFdDY"
    b"udD!nLjKn`cmgY}%j^f8Hf^LfCUS=5H%}d|6hS{YvDQ`6$Uj;Vh7C4!)8iuhkkzb#B-6m0@80JGI7olZgDgk>#B@MXS~4_vk;a"
    b"KSc38Z$Ef~}ZHF-9xOw3V^VRjc?iBN$Hc|jL7J*92}_p1&_4uC-@f3my9>ZgrpzjW$}P+YVUN~9hI?2()jGc3H>v-91W8cZ+QT"
    b"nTUqvbt>ZX&)|+462*E*C5;^i9=gb$GONGL}MTpoqZ=7l(P6#ed>P6@S)=+=`N{6^v=DgDV?<7vnQXShDbgBL+O#U=2O3cB$Bt"
    b"B<0o&gd;#4#RHw_r0|T_fmeu#kIlS26@Kz0_a0kAW?<RuYy3<3=TjCbZxz4Zs`48u8SgqH+8$TH30zporc8wocdBQAG2d#__j8"
    b"48<(ixKT4d38s;*@Oe+s(00OYouFczpKLCe0yNfpiRXmn>SR=g}B`rLH(}NhaFhEerZk>9bcRmb=jE7=Rco4Qd2}q&f1~uL37m"
    b"x-f#iBt>u?qMI>yC;nfl_3DJ|n|zo^s)iNSJ~-1Y`^%A_Z`Nw?>!vLkP&I}1q^a|ivXC8v4!^Fl4xIg{_!q$U8vE#?7|EAHG2u"
    b"~CYF!(w)&yiMTFaQqNW<$Ve`|{oY4~(_<pj|t(|z8!ujE>5bM-jL%5sIvRVM=gT+nskAmJ$C(Pv>`^_>b$aIYru(}JR`GaZh%o"
    b"o8kIBe}(!7k0~-ptixMbvI%o_7U*j_C{_}$>*zK5t3E0=B|26@?0{s6$Z#iDAmS3u+N=$IN_Ukl;up*W+zumQZjGO#9V2?azr+"
    b"q0z`oPvZS?4HHq<~oN7zzY>Kq3w2H5wZAB?(DbOE14$9P7RJsy~_Meq~T82(B=Q7p=a`5ki^Ga**qA4|U0s)TgownJMgy>NmsH"
    b"*?uu-OHN7AI&y<uBY4tl=e76y>x;B7TaOA)zG}A{kz#sz0Mqjx<l@o^_?g_q45!L3~#X(nh&ZJSF_3S@}`TpjSg1Qn6JIWAh)K"
    b"U_S}A7AIMlKn;aL?vu_wXQ>;?9o>BN(MO}J<lQ{)S=xVrl+!u{$8Eg-YRHt`jvw#`6Kx*t)8WkT*5`POc4dv{_|g~6%56ogA@f"
    b"04>}^z^BA=8V&K$A(28upqqwVt~C#^Nox0)+M@|~MS{s3`x(dM_Cw8eiec=xXv4F-<xvsI37ob(l<Cr26|p5_)II&*<P|L5PO&"
    b"g-s}kc8lpAD33^U+WC5tF7n63;K@K`^mTSG^RDYFmy|MB&|YPD%n`cg2HqtaHU4}V>La$r#ucn_w>yGX#ux__9-2=DS)UNoRD5"
    b"P*;TQWU<?m!gUX&!^|qTKa^=7&N_9e{RM~cZ`)5VLNI+38&$Ddjr;UA-i7ZOk<#m+-gah(zS|6-OVy>7#$Nlh0N~uSM%@yjnWS"
    b"fF`v?v};jHANPr;QV(tGYs3;B34B`=i}T-INO*=7qWb(F866!XHM5Mjqi)Sz^G}(fr20{M4;m3Zz4o)pA+Oc^j!Gpu%|wni5}`"
    b"N*C%QQa~%De_bx}_oO&EgMXg}y%f1}h%91>tA#c}LOu1%P03OC{_y>CAR$#IuTeAQc|2+YD4>QQg+%^zlqiiDDaS#)N09pggkU"
    b"_jSQjP=<y98V)zip3KnM7oyHdBrcd=|eO+2y@PA%DF&62rX&$)VXRvCj->zEpw3%#xiu1?((xF`suBB1QWb_u@1g(&Zj;&c$T9"
    b"&Z&5h`Xe9_C^X}vfF`ZVC`pVJ*Bj&Tn>#)peI1_e2N*Ws6GHC%q<E01{=3<vrK}qdzI?s+zNCmpO&mhA&HgnLNzfMD24Pg?60L"
    b"pp85x+pd+jaqpe)a=60@pZ6{1B61j$S7H)Jw0qtNKVl5YfhFqRT*|aSW@yq@}ccQx1)o!oY>QHc6lM_6)`@)5z$P^LWV6$EXhS"
    b"S)v<1Jms()-~9<o>?~2e%=jR_l<=T9Kran<MH6rJm~gGAY|-IMv%ZD3quTn3sa%pDxuLrAL>$xO*kJUYVq@rpvlYSwLf_C&Gt&"
    b"wssK-aPHD^jkDP!Q0=EPrIJr&Au~8ztu-qnNcI*#W#_pzCllN!z^8gu#5*2WX>Z!yK!leV;s*tFc;N7PtFoE9t=gmFvdj7Ecy0"
    b"-Z7mvW1Sf}J!Kq5$8<+*T@Y?Q0LTJr20eN7+E#v^e+zAA-zmcdNlq`W%`mCMRcz9y>CSR_f-BrA3z@v@u&IS)=wWxS5GZ&fCp$"
    b"^pRt6$AOY6f12-%m<)fn!A;}5z$QCGf>2WmE1=mpjR*FQ;1?D`;V^KfgM=+<)u}G^e5XbG=L5^y0yq5KU{F)gR<Jt+NpD?@Sg4"
    b"osQNK!qBICcDSi)mW?Q9bmoiutkUTHzyDHQNzfv)uKrnQV9#K((d;wW{S-+~Hl<6|3r?NmHvb|tj%!ATiY57#AP~ky8EniqtV_"
    b"W@M>J-wWQ5jr}==v%C9Vp0Jg2wuza^(D`*U^;(O@C!cyVWxJP&>SqoFMP<$EGHiAU|!J!yd>r=qeojz^bfoZIfdwBkuN}rx1=I"
    b"d*hZ@lbmyZVW?LZOcH{<__ly9yz1^9FF18sxlO<c^$7yER{s!>z%yD+C2ri+AxUvDcInLNyKTG@=uX}56IM%~_5(Je&*xd^h+p"
    b"S6fe;L}Vf7Dx6+7iix614)QjJ`8*`o*-zhp-mQu^_*=&ybSbXK!HP#7vPSHp$`O0Iw$3mYgKHU$@Abt$!;&>yK`;h?H=Fz#~tE"
    b"CfcOOxo&ks0Fn<kOE$m!&&)iWu0D~qZf$QburHkyQCi9$MaYC4gaX>NolFxe+BOoD)`*(H1{<eB=TrwGzQu4a`8ugRLS63i7vu"
    b"fj}hC~VXRvP<UZl5_%R~XW1~N12w=JrZXL5N-rR$Qi>Gl{KrJh;X3I}AnrPxnF3KnY#aQd6{HBRr1dJ}isvU_)YUR5M>!&zwZ7"
    b"F{3M5r|_52rDY2+g_HLkLTH`M}*n+I$fxTqQ)wz2PhqF~77}I2k%p_Jyvs2aW)*C5NUY&BLJ_e?TqzkBaIk5+^@|wO=0krZc|4"
    b">m46SmSv;~tsk@kTf8*}I9~RQlT6|b9L~8k5RNfC+J>FwFXYFup=2bYoi^5McV=yJA^F%U<dO0YC@4u-CfaAoP`*kUs`dG;_NQ"
    b"b--`&O{#wzud3btVivlI6ocGZkV=YmwNnhsFvt6i$E<`B3`U)iigP9QG^+5~SR{@$Kvm3YtnzvYUAu6vvY?!H<#pu}F~80Fij+"
    b"4Qd3dM!?<6GKI$$An1fDV6rHS|8z<f9>Bsm8!^OJ&ks}9IeDLvrN#IZ+ElqMr43R&l!NAWmoDp{!!g9R!L6BeYMByXOea#(UUP"
    b"9@YE_th5c0`ib#k~4^7q&*i6o)3z!r8b`scUFZzQ{aQg-g1rzgJ(?1pT**4dza=CccYQv&hg>nj)*7j#hU=Ao~5e^CBE=9@kXn"
    b"XBc)57BSQ7~W7wxQ8Ewz$2B(JYWqW^Oq|B|leE4AVmNY>&k;ku0P(HrdR`c+{m;bSEO^nN;KXuT>@GG&t${<v{z8AfCpRe;i$s"
    b"O1O@a7lCxghQo!CTT8wP(@Qf+NO<;IR0Y*M_~YkfY)k2Bli`+&cmZ@%tHQCbgr$qn4nIO2(Dnq)q6AJ15KFp-_K^g6%_>3VLbd"
    b"`RsY1E4OzY?3cF^V&wtkIZh;>DE>Tk^1)^R(zmzuq>CuO5e<d{0-P;b>I4^&kGwzTsQS@i+7EdQ-kmDblI%yx7j-4#zgvuww#v"
    b"y#{=0f0MEc#V>Uyb?;$1&^+*;;v9D=YoTqheo!-)TF6eB+CbezAYhC4T)x>-B`HXrZ$(mbXK1GdFxz7G=d!Xj8D#5EX{N4jHFH"
    b"*4aO>?>!9IvG$%EO`%EHo?PI0tpe2^|kbwU4B=Iez>hF)Oi9hB^5ZN8_ERGF`|60IMv68S}-SAafdJALaao#GIm8l6u{`veQ-@"
    b"qYEy%N)&uh}&cQQIJBQ%{L(&-Ir?XmVmIY%3+CE1+1ey1?V4$$Q3GVrt!Z2+5`Q_@&M}l6$NgEx%^)5}i*ZBd*8X!|t(P^-_Tl"
    b"lQ@QsH($lv;c3Tm+=Wuwh|CK;T%+uD!Ald81uLx0ola>V`IQ!G6;CXi?a`eozbt!wwy%x~;FrE){}bMZ`q-Y}6#KSwjE(Kwy0X"
    b"MT^#j<V{YGEx_LjdmR1E{7mRB|l{VMf|wn`OP@UR?#bt}T>n&5FYQjtaH!xWymYdNv$XD_^Hgv@;WK=ag2nWM};vFsHsvnmUs="
    b"=>eCyik;k$J$Z)@!}|V{i+Xv+8!eJJ`G%-TB$A8tbUAQ9R&POJSPoI#qK-m@S=ZQsuv)UdD3>YkvvMWJ|O>3@Tw{r7*fbQ*%~z"
    b"=g49tdF!2jA73G7|M03CNqc+9=RCJP7J;D0f6#Ht>g|@dp4?o7ZEza_TS;&HwySiFaGXX=gbgG4#dF$(6RVdwhR;6*}PYNU?vQ"
    b";G-%FNdeN*=<A{-^mOgX`_!xV@GE$dfGl2HF&K$Fk)q#u=bD0dCS8pm?Na_*sCcpPV#Q(f`;5%x$_;3dgORZ`0;6v=Br{I!5h7"
    b"W;>aTchD%xqY^Bkrk=`MS}HyIQ`ZPmn4-87<>Nbli=P8z#nReVEH51yp6u8h20jiO2!WzvLTS`VKG9A21ZBN6SWpuHq*YGtV-z"
    b"kNMObb$G|?PiI(a$r6UmhR(X~lBCpVa)GQ2PR0&@)NkHi!JwKE4B8^Qf9e;nSquybp|W9#Qry_H10>J2oM-O;txq{3f{sO5ybe"
    b"w4eKct-&eV2Hxvv(6l^#RJ-X`)G%8OE)=#PM5xc{sS0}nWCiHWV*9<ampFK9NO;)=9>JiD!eOjsZ;i<Ob(UpXq_#nKwb!4B(n~"
    b"gE)(&Yc76V(PYTz&ByjoaQDTDXoD^4PL??ph`P*c)t76o|PEUNaDLHE6W(R+pZis@wqDe>bXrE>C-|*A7OIQyVNo%9+3uYxUw3"
    b"5`RPi3bL3w`oY?)oehXf?U^ZLCJ*qDRdRO4`+kQgpRfp<XCoh|HMP8rc&&i@T~`TZP{NLN$3JMLp64cuRKm0asU1LH<PIChve2"
    b"fe4(l=NqUY@%pX7*EY=g;5>`m`uNpO@n|)+dea&`bOB;V4HPv9G`Z$JaaS4Uh}(7n^6zK_zT2g0`sO2?b8VGFn;}M^rL4YtR@0"
    b"s}@q)1lv(YOxVPRj0cB^i2fGbI*V5flaMbwPyjr_63HhNFMcSjMP&Zt|#xp``=Wazyx=z2S{M$2DuSQ94_uqE{*WNflX2;3zvB"
    b"mu9`@9zXa%|y;JmEk<VP-Yw!_0}q_Htvh{-d4c#?B--KNfN2DnQnwaxG2XB5UKp<s4Ec2J7Kz5a;_Z(MQ4u6PooWqu;fNS&G>3"
    b"llRKS|mjy<(>atL7c2_4hWMl7B!bw)fsp;gtIpYzXyahF&$FuGj`jVt<l3nf|au0vdP=0H#M0os_D{)oWOJlDpX5~i5r(4B0(%"
    b"R%P!3VD()<isohqJYN>s5k{09C|0`lPm_3Vb+*MadV)i__gG(CL7Nw!q0Njd0N3xByG6YOP#2?E#d?s<eS<yX1SnW=9V>x?1wV"
    b"{6uI#Kbk4;g@9u(dm;xV)8cDW4N{&Sm@1z-D<o#Rchza}>snFuCkkvX3WTNJoOtpBKU0}FTSGM|LLU8Ei&Qp1f_l9h(*lpyWg)"
    b"c|hJ}i5Qh<5_W7UHU+B>VuqNKSslnz-rQQD}D9U$=AG|YOGeYM;JJCKQ^W>2DLhJCAT>h_i~e5dGd4eHclETOsCD7J9}vci`oN"
    b";zT3V}IycaRYqB0=x{5{*g9bRRkYvqp1v>5FC{CJJ*uj)M!tS8ruH}k9wr-ES^@ExX0%0D4YdoxQ>bh%Gg-m(X|_K&@ntemYb`"
    b"L>whf@s8>MFS>Afg4ts4k%o{u!)fyR^Q`dUryY^KW{tvwoZczg_j&*H>Ut9}NIg>idNwBM(`31JLD~SKvSvb4tv@*{vpC9$!bK"
    b"I3`hI_(G@<kHRn5$dDp)HDyRj)@r0q96hI8B`!tFu-GS;;l$_{2Qx>mzA-O7NKwU1wWDevbXO;s+d~>0P+F`_BUs!ThdgK@mU3"
    b"L8Hjm5A1*BX3xrJ|6w(ho_&>fRC>Nt3S+92pyU}A83~Tc5+|aCtvtx#TiUU{?F|pQoQ%+$(Zi2rDROm-t11ieY324Mv1$vkXgJ"
    b"zTtguB>ol*pt_*KohnnEj%AX^RA*(B{^pscNSl(ZGptCjrMxU=>Zyv>N_bq)C>oE}9s{*>o>m`5S8cH7RT60&)ww4e~Vz@+^Y-"
    b"FSY$L~@Gfy(4nJ(%zFg&6ZQ<LI0A;Xzy!dKW}|+?vlNZ8tt81fU-8{9sm4Otz5z;r${+^cGFvh?D3rc_W+PDh$#Mek3&UNyQLp"
    b"V=<sLHpz42CQXZL8g58n+FwlW6ghcvkZ6b{3Q36GE>otR<lkKDF%jX9yarg!Lpq9*04_O3;yZnOjmQ{F@Db*May|Rf3@isgl(L"
    b";84)9%PYCDWdW3(i8}+x%^>s<z($)hPC^+6&o!RF&=wq3^SBEprwN%>?pb6NQ^X6|HTygv7r2f|wAwx6c7s11C(O?HvGzJK0C6"
    b"yy2HT{OSp;q&_N1(Coh&>n-VTHo0RQ*-%sZwFc(V*5UCR?y4Zb+L|!+8sU6dNDdtG(c>u=DfP+fD7S5v5+pT+JUYj~Mm1Y}Do)"
    b"}}2n)FXGOr5tdVF2JRS`<Scf380*@Ehp=8Cvy@qFghD`(dU!hApL;V^1%GjQ~;*4Q}Al3)CnZ3?Wg|B8^jRnDOMkDVH^tt$unE"
    b"vQ(FjEBhzhk@2(jC1P6V{g=rlq%|H=dIcl60XoSBGge{{4|qFZJ`HxnoXeJlox7W6my)lr(!DSHh>&;8RGo7G^^xlatZ>*xAqt"
    b"Rr_`LAE1l<avMUkd{g>@%o>=a5x3Cq^Q_K7Q&HCm*yi3IS`a%catDdeF(9mxG`7Fl2xIFC{OE}NQai-ULj|!`r%1Wpn1d^-H6D"
    b"R~uQ^YmyBs!}{d86fDs@FkAHLXQ((5FOhxc(B8tM1siCj@eog<k>aoLM4AtFpm|hvJp}*Ry?K$sQZ!dnVIwz3qIwrQ%;DDgm7R"
    b"F55~>>z(gFXle7_S}KC~*?lXuubqu^P&o@dOV`!e(%ataB-(gND*medJW!$-lp{cvS8oT`#lr8S&D=bw^gOV1WV8a-wflv*0B="
    b"*T4@#V;)I_(9X;j*qk-;o_^Ur^kwBroC)oNk0aDJoE0&{^@^Hy9MBX?Gun1A(Wmc?Z~X#Q5xGHOUaN2_DH;<oQ7;z;;#RKMzP&"
    b"pK3+gbnPPR%&I!te#R;abQQmk3dPA0}d)9`0RF5L7qKWo=R8|p}A2=du}}y&OEa~PW^T$_9SA!B$>Q+{8g#UspMh%hD=te7(54"
    b"wXKa4(k}_im);6v7f2`pPja}*}FvQviA%-<X;nzf(46!cd3aHj_`XRqEptM4;j@hfO64{Hcl{|dHS&#bVR#gV&L^6QWV-wjEz2"
    b"k!`Jxlou1yb69e0J9Y?;dNrPt-N&s4E<Qh!Z`yE(*6ghl{85GpQ`k03AjoV08HF&ziAL7`!H%w<p0Zrk4xdd^Uw+mg~E1)5<AV"
    b"NNE~&BViDdmtM!crOvX0QSl7n5wPjA*YMFuwxwRkQBq~L@!Ki#s0^P02e=Xd-1fOd;k6~6MEA{4ysDi?xoV2jqSG3vi}mx?&E~"
    b"Gj20wZIk$*IllB6CIpXMu=HCv>n<*Q^VPVjdfr-~-7Ew(>=007<*C5+Fb9R^tNh451Q`O-bT+vlrgh@1#SLG4rV7>;xs_PR}c?"
    b"5yv*Oz+|~n8w^|G%l(%r~sIWRoB<5dwBhiq>rogAJi?p%)3U@qH$$s&$hoGEl%5sS4dWoRecr=9>i6XAF?E9S5>tpO<)z?*ut1"
    b"YVq}SXxg?G~C{$`)h1Pa)B23a?J&7+_sNo>x%`N<m-Wz;d&M**I)I(k))y_}?7AXF!*|%xMubO_w_tNd0M_8u?FbaGrYNeLkAK"
    b"w}VFS)%ve77ynei#iv=GWxm=uv@DNboMP``X)`Hk@cOp{T?Y543G=^T8bIrDOHSZ^RIj46L?%m%Lh==PhBpFl4P&-ntl;Jk>IR"
    b"6_9SNBD~)4vS#rIlcjd&7``~C#cT)lG#XkRoDq@{v+y0^{=csWFDW-J-H(<P#*Oi&Aj9C$!_X1<m7sanjGhx9cmqA@16tL}lx}"
    b"a7Gb=xkJ3qP|tUvE!J_#Rk@oRf7-ij5N;16waL0n+7wWxL^yGWew&HLj^?)+iN*lOc#ou~#Vr=4TPZLR}zb$e9sX_Q4>0wO$ZQ"
    b"7hd>RfTUYta!(Q5zBf_?0NZg6i&jp^9Y|R*#4pm!%N3>DdcbndCl332x)xQO^`+7Kag;z5xm9OJx63D-{2sInO>EL-`XWj-|HF"
    b"t;&7LMiHut(g(~czlLQs7PuIbBe{0jsG-hr#xp*QBy;RCq&yiWXKOl_HM|F8DJ!Co_Q^^!nW&GwKB*iw4zQBw81N4rN;~Q|`^_"
    b"bloYi9TXTVt&a6yIHUO3PNE-IA=m7p2y-0cs`9)7tXhra$dcJ@wIs;~rabN=p0_%EnnhU%gZtbL0!Hsk^{m#}<?;^3`AlEP(e-"
    b"dvTJuX`2wYR9%Z9$1nb^S;g2bBh=@E^04U~J{*F~bkpCiS!!X&-WDCS+*!qD4jD<)T_er2RHa7;OtYNA>ittKZI?=5@k4id{K*"
    b"ZnD!q5bkcZqvx(<XEgM@a}#T}7F%<1TZDg>NdJU$yWw{dlk_|22kvASC_=4rBdlQ54`XA$>n*CuwDbm0_dMzo!eWf^t9!oMhsX"
    b"BG4M^r?zAX&TmzrA%?D!d)NxTF75j3N6oA0)g9&pk22Tc$@)4HEbQb{>M2dCIG}ShPo@6ZW>k1v^Ji+?W@*Po8UzVB-TUW{Ki&"
    b"r&bP(~CE%Y`ggbnJl2>O#Y_=T!#Z~pF20u(3Q<YJhCYl4Y?w8Fp^vgI%FhKny&nz+!$lz?VKsj%{?cQbW1#X7MRT0SlS}bc!7m"
    b"2)J|5tnT6-;7nG3F=$Ul}a!7*>i#(og@x{v+|i^5PWARsCsqc$48l7*c^PP)c_3)^^fTr5bVAeZ9cbI30%n7+KsXXYzjT0=U{&"
    b"DNzXF8%_L54%--zijB*ZHJ(-3!;YDADczfC)~?}K<?2FNp@bLw$nwzHD?7H*psq?UJ(8ZDN}Nfq=pa7|$|J5_Eie@`TVF)yLrw"
    b"GBl30MhR$1cBYUjD)wI9~@&5tU#a`o;98fx3#lTYxk`UOV|Z)+#lwH^HFze-qBf*lM9S=r>)8Cgoj@o={n*@c5QbgyW9?{E9?E"
    b"c1|lzLv2Flsoacu4*Jz_UL9M9|f)QhjWvKI7*=Fp4FN|GcS--bq~s461ckD{s2|pns)iG0;Ey8IomDWM^&mq<lA=gnz;v^_r1v"
    b"(mL-;{!~n$wpY|=tga2eVjopTNp=9dGr)c`g(;V5969oP9<`lkkN^F2WN88`YBin1TY`1m@P%9%Ss}B7^=f@SaH2cv`!(w5b$R"
    b"`DaPwH19j`8GKO<qoRAO>NuyeSEvx7^Y8<XO56njFHFK+!#+r|0jkYWDvXq91rxc&}c09Xh#u=jmv}wMP0@&32#80}vXT-(^SE"
    b"*WFC1EGcSv(<&U_ioeAR4LgyiXpL!fc0Os<Rej!lRWT03Cbdx%93_WeS6e_zI>$gK2enk6H6sDRq6QReBm2lA@zUlGWo=c7@zy"
    b"9yv>I|Rxw)n?fX$?Wqe3v<8?B-1?u3+v+ilwXZHj_5A)-4ZTN!xRZ+je7_~IU%NPBlZ`wOw7of!GV73zEHRo4!W$wk#4e|4r-Q"
    b"NKM!6S+%9IqK9==MD`P{C#;C<rZ@v1L5kQ(m`@O5=K2#eH)TZA2H>#vhr!arJkv0)iB5y7VG%7tEF*s%0q~&6~!S?i1_U`$1Gc"
    b"oRF1c69l~io@9o5`%OLlD+uv9JomUC6vm+ly*Rfs3ElRhIjQRd^sb_EnEa%~HRvf1V4B0RuPruVR7hKoHWrWuBz}S16xBi-Lt*"
    b"5gWum~`}4x;TY6^(HXEvGB|rIN}`v~anM{h1>FO2t!rVhmNV^;Ln$DMRmFVNl;ueHHzJ=F9&^OKT-x9lI#f3JI^@S1!4kAcq3~"
    b"D3Q6T{I9}8@$2bKrVl6WC~@ViG5$GfiCza^xv^{1445sS-fCi00_;}#ukZ`fw_rISHp(MCtCRwD;9B-SU`QkQEcz%Lt)7NmW@("
    b"jmWqIoCMhYYGVVu)m3eA-Wa@K$M-cH*33r%#<i2!K~&z_(2n@g|;tARn~MAgR!NI@=5dpl@Rv#DOA#>~?btY_sg_4>e@eycfSo"
    b"5rsSL|<FPmnW2&EKM60)RM!_=A{B)B*yo)$E8D8sQZb!o!+`y93ML^&zuIE1-0%ZSEsgMRe$s(I4bASfU1$gTNxvsb5B1{WANa"
    b"R${=%|9b8uOk;_r+$%g8pu>18MR4u5$FC2QFj=brj;qpVK{_E^O@T&)3@(MZ9QI-7(3rAM2URTU@F&gM300tt8Hg?-v-JGc;`o"
    b";jjx$W|&_HDbghC;6H2<}adtVk2I%=W=SAn6d$grcfdp=brXWaI6YbWY=9z<Zg+$lL~xRGX#K0a-}o^%v$mD>XhPxJNB5W`WPI"
    b"4XuaK0P6@SFkalhscYEjLY!o@%qE@vdvCfA`x#9&o}9l~zd|F#&OKF;w%!54zu6E+va>pwRvX+oG#u+N$bQWMapsO~Kwon#TxE"
    b"BM5`)=CzFJeP?TvvcJsNz<QIk=!@ZXk~w+h#3yJ|LgDGeXVHtUZMSyW4@O2B$uZLI=MP~`+}_^Rp^aRtBML@38X{WTndb<bx{L"
    b"YIQvB_>vtE;wvyc7>U+_AJa_#adT|M&M`tpBl#E^4x!U7aW0mq?ury*3+C^=Zw?Ax2+J3=&8F2g4JgNDx~SB*J4P5Fqs(akdh<"
    b"|?yVH%ePuM>W<`ByyB*Au`_pHi)o{X<YH(7KY(*2WN2N-K6rqZ@G&pxc`<D4GbJ8O*)u9tD$h)o<C4(1^&7o1F4>CGc6`fglUY"
    b"&PVpKE?QTWR=c!5BMqD2`A_uvl7Ke%*_NS+%Foil=r0dr%PfK$qfSE;n6egv2Azf2rJkb>bMeQjVu@U0G>yWc=(C%sT1ezM7u8"
    b"uevg_M=PeTK~$R&VbfZ7Vj_-xHT!xiD3L(d@#L)sGPWWFSz$GI$Na8i3?3M7;hPB(`|RG|S#x%}^t<){tS1$uNu?*+jIleV9qh"
    b"%zc_3gpC=?64zxX;4YOki^#Ig(%xm#Co%uI>{WJf)HqmDFtf*tl1+<L3>9eQg+NTZ%wDBJUGM?!Un;GzobFLtC36jb{S=UC0A+"
    b"t?9@t5xtNOEFMxV6>XDLCbu}m5=6;yd)l3YA0LGntzNv$f80#<N3Cx$xuXnfO9vz$96uLjZKK8we>MNgms1qBL|MmuOvVA*z#X"
    b"2gNJ2yeRTjqxw%dtzzBz{sP^0d8CqK%d0%hG!m!V1w#Ne2@p^B1l95GZ1G{@?@tbS<?m4v(N@7IUffi^X6k}tzy(s9J(Y@uL-e"
    b"sBm<lWXCnnwev=79VS(-$d~LmRC8munwo<|A7D0}{Rn$3R+|wx>WV7TOP@B>%3sPV69~K?(lVYa51FrYxhX0*pIF?F?756*Nog"
    b"`ZVh(&xB#CU5QT}k`-_0@S3ArSO2`z!t2*=gddw8IXb@b>-v|zn`uPxMl#w3p^8QqvQ#+%G27t|Qy;P_NO^+%8NAl-4x`}R{K9"
    b"!{9ss6lCs)nV4M)o*-0;Lhfd+7i9L#(lwqbCZ#@27Ua;qFHmcxurDbl@N{!Br%Ww|FwpHT3SGbov4J?@*EU#U*ko|Y<SP#6bRD"
    b"O6hOvPCjEW1f!m=(s6*)9sa)jX&DkzIg$*P>}5L2%Al+gngqq=d3e2VvQWE<{6!mn$K~ljgkPwQlBiNsDfbDr>vaJx_VsgR-qz"
    b"RX;foxH7m%4qxrTlWz1Jef&mpsSo(>p1)Nt{{iKDrJ(cQkT*&pW)j8_ND!v00nB(#QYi3r?f$qe14z7Yr{}8mTLLmYuef|78ZP"
    b"5Azof6ZPrmO_IOU&pLT-;h?u#a|)+JSZkwq2dIsVUY&`ka;gK|J^oNh1t{`PDCGeS1e%z0(<QOFjCSb8uIcmj{MaqW8e8qy7Hu"
    b"tNo^J2jyG`?fh8u!J~IQee91UNJTa<!}oVrq`}av7Cu*v%M)%ofpic0VN25?reAMsv{~xMloiI1n2^L*f0iduQ8RJY`EJ>lmg!"
    b"OF`sSUpGiS+YWev}-7F3;`J9gnJla{g#<~e0K;@DQixUnI`VSUk!YSFFp$3Y}OUvGY4_MRVcKGicAFff=bDm!}`jXL0S9;h2lr"
    b"#&EpKYK12AJ5K3*Sf%67KYHCd5sS<Q|qJEmT)Wn4l2Pydh4Iow^7$E7qj+g9FF3n+Fmc2{lP(b)Jl)??CO9Krdf`HtKw`GQDvY"
    b"EKGAg$@ApW7qdSUC<01#HMH3KG^sFA+s1L~9Y%;9H$g$<F?Teb7ah2MQ3$qCj@18J^D?ZD{MeV`;orc5M<WHSN?-n`6%8~+iFn"
    b"Bpi!mG5_P&%_u_lS#*A2V{M3i|}LzuC)6SG8TXgv_rf7jUl@exu^-U%S4x`&~YZ{&k(>j%tG>vQj(qH&rEfXSX9wb%$r$T^^Zl"
    b"=n$96rrN+6H4cRx(2f5J;t9ZJ_L&=sz-jWhEX=Z+<zAF`T!Zne4l>>3bsz*ew!TfNjxsq3H;&DFO%P*^V+M}1dF`35U`ck7MY}"
    b"{K3Dm!uv({6T)gU%T#Rm)<jF`uJWPgm6<DAq;WPp6m{|Cxb)5t@{PMkCpMqO&Va_ITcRmy{3W~e*`*zsK6ch9~w$hLMK)1Z;+i"
    b"5eaZYHf$VWO6QkU<(uJNZ3pT?O0lO&+NAI-P<Xp4b*0@C9mm#iYyo^4j1{4Be_EZjA1pFeAVRr;7@za|64wL>iM>W@}tgjrrl1"
    b"zcJFo5&)VggpCZ$1`dVYxjq28_M!GV}SnrAE#N`WFM>Rx7@1FdKWC{K5bmVoq{i+55o}#y=fr4jg3|u`1Db%yo7^trfTpw2Tw%"
    b"q6>lDXAco#0XxBv`HXv-mXEo+3sBs)^qhTCM5rdfX_3cLZt47|gyt9#`pHzpA7K6GOZ^jP|P?vW0wf+L>8z*W1Q2tbvIIxCtkp"
    b"k?f%G-X;S_&4Uw8pgN~n*ffynrGQ6`1Eak*1bXxHLocjasJWI^L$AcpqBMwew8hX_!=u(To%YAioeAKc(uv}{jtZii&obEmP_?"
    b"8tW?dWOhF`>?`mB-U`;<6V(ULIEGW)FelpeDUHJTWhQBu?NziC(Ez7zbY+u-GtbPVWkjXi%J3H5W+9prX&+_+g{vM&51T#H(c0"
    b"44{OoaWh4<ucHBQO*?wsTtIs`EeRLz+V8MU)#zJ73h3^GH!<&hQwqgF)82MkZ<b$u|I2Q1sVJ_scN9abh$@YU0wBi5DC6UPpfz"
    b"nJ$M$qoWaD4ZH+>HY5D@}^~Z*S<Nt{lfz4+}4I>eI(2+KM^`)r`3|O>DhNO3P0P^ho9^|P}?{2;y?UL}C(xQhL)&Ps{p3)KB>D"
    b"Y*;P4#v}5N8p6v}%Y<D<EVCPid6Pcbz7Cd_o~I9NxRKPb|=4Rir%sv`W81owE_FK8mEEojve%l=)L?6R%x%_Dy=&J4;l69kq~r"
    b"-|7VAVd@;rMexEoN?xuz6Ot-=*!^=QvqgW|;NZTx{>*mtW_zcz13tgMhL?$3jQ!~dI@<gD(>^qF?SmWZZ^{CrN2PlysC=4^`me"
    b"|vJK#y$SEt`cO2y0gAtz|zc;b|O&o-8Vwr`+zONeVY$Lj!_41(V>Z~Z@{v2`5%TbA70+Q@5Xn^XP0eFI?PrCq9YOE2%JLO9z+f"
    b"iP?C{hC}%<2_9reA*0?LSv(YOzutAVVc7g81nlAH1Q?Urz*tltbZyGJ@?21c_e!;g*LFqyiOi0_~$i?D_mBK2n;k{Ynx;84?*M"
    b"T+@8AyK>hJ+7C!Gi<+N4k+bMn}#{;K;fwIg$n72ov69Q`!(e<ed%vZ;GrtpyBz9vI1ytWQJQ2`axyJ`o2)h>pX^uD*ne;ESA7D"
    b"v^7=iPm-RaTnBCT#2Ra7QLkGaP{Wyb^)RW6ZG{bwkRbp=*Og;V?Y67xz=1Ge1_qp&<n1#--`0w>lo$l-swb@nwh)aoJU~=*lfR"
    b"F!U__)sccgu<F~PGes2R39daBaCVs7)ts*mccx9U+c12&W4x;O=NR^F<VX&5X?U#FSz(4g{mM(CM(YS`vm0i$U001f{RqtGdrO"
    b"MwtZ}nK%zXIOfa&Y_mYPKWI@Ax1O-%PhD*!NhQm^|*a*vhBR9_F#><TAZxn9@yXL~yu2~ah88&dO98(PV$)nXCJQh+<Jk)~jkx"
    b"zn{dx0h;-Yk0$$PmCN;rZ1rGtC@)d<K5Tu)XJy4in@VmFd}`M2ZuX-R!{j=eMDr@p!D>yqe7^aw+(CuzkW~8`>W`{uVa+>PAOx"
    b"KZD;>>y!}_Wrqv)U<gN$Iw?i2in&|^7{8!m~Jpty?p&z>cS!pD0R2Xoef1M#i+0JC63IRPt2|#C@KP@c16)E1mXFd~<8?OXg!M"
    b"*s(2(kCps7nLnzgao<JotE27B*{EO;cbx!uRfpQMGk&7|W=(Z*NC-S5CCg>I>Zv=L26>O~R)x8QJ+a=XrEU*s467wZ9y>+fkCM"
    b"kw5D~M`s|+<hZL2Nl}`#o;YP-9y(UnCf5Ede?p6>b}s_R>O7)@=W!)YVC|>%eaEO+rl!9@h4#@fYF@45arOkR9X4#@WlvIuH$d"
    b"^J1?qOC*QmZad+{w1yTb=nm#J#+>QC6VE`~#AW#tI4Pd$ejvr#QocC<`@Q@ETRFSbfwyNV1#yn(c3cJZ7r?fv`q*-q#6R!{SR9"
    b"FJ|zMVxWeMb0RedHhZ4SoWRssr+drlM+Y+4b@5bKPscwBL9J=u%lM(40jV&kx=txhZgM-D}vG~`N)(nwa0Cetjjvi8W)uudv>U"
    b"O+m8dn#xhhJ^Vw6TA^o31=B>qFbGGCE1GN(;*Pc@SlH9DjgBJ4sH)EqlrT?5iw*2+y22<xk4(y-P(3a5Kv5%e|<2!QbVcu1)AX"
    b"xGMuJ5^mHLYz=c}H;^4werj_`lk_Y5brB_rvRP@y;5GGCjh<>7Zlq6Zcn;av3L87Elr6zt>kx!O&PoeF<(8ViHR6>sFPE9iWCY"
    b"w3i*EiNKHNQ-#BI^hF)3gK`ITOA-HCBd8w8BsD4Xnz`Vhfxyt)M#DyF-bu`H8KGEmG9qHJRq**!$KW1`D5+K`$-vv`XGm<ndUQ"
    b"VpC5&sM3cv`U=1qh&1iQ>U>%W2nGFp=}SU11*&l!7U;LoTlUNu*ZiJ3zYA2JYb56qA|@Al}{*5VMIOCf5r@T<tFNRR<kc<x8Lo"
    b"?ly38Wi`rC#vw<DY?7Zy~)jFu*7C%7S`|sDfcdC<f~eo)I=X!2iYLtx5?ktCU|yiW$b5-naTI{mvmc7?5OCm9i-7jz!?Pb-UjT"
    b"DK?m<oqF)z{wRV?^ES5&QlP}PZ>)=+A9s;|m3xp#r49t&F+7I48pguOV-Gz38sUYW`IhHh;b@O17XrP-~Wo&bu+8M9TgBRu@9J"
    b"BU_8d=)0`6Wv2v8B3~)lJv6Z9Kcu2P>SlyHI!k_1@E8J0M6)tHTM`cA*^gJZ8&%!&l!LS?x@-2X!U%|LU}4rYF<BQY;vfU!8zc"
    b"<thsu0%hIwRE8)I#)v3_zrTph`yKVP$EmUCHQ@mg{p;i>AjsPCav&ogsy~n0-&V~tBj`lQo*hR;$8B>zrJM0(JG;7c<ezdSdYF"
    b"#dFp?&kVqAdh>H$Tu*>)C~fseu3RxDE73(x)D=5cK)jAN?`igZx}Jne!!EdUvK@3CPeuos@jeEHYu=d^H4uJo_oT7xOUe@|VK>"
    b")?OaY)IOCZY!6j>&R!?AZud^RGo5;8*NxmxAf5KZ4iQd^YyORk4{j5X=8$4EyivnU1TZ@ApPOs+u7GB>~~wPUne_L03jB?b`M<"
    b";OB15%S-564d_DEuB9Ag=Q@`o!aAGgp=6kA$+3>_&OI&5;)z7j@l^vC_`Cesf+qYZptt_zWx9G}Q09Fw)e)Ozod$8LTPX|b{%-"
    b"Xfaa!7gDgn9Rznx9U+5iQCLuc6d#hHBy$(m*Z#$WnUnnLp^dOZ&w`l*ZGq>9BC7Xv3wZZziU7F8o_0)SK@axELFYTX%UC)SXFH"
    b"&8tEtZSO#-<VoxE%u>Rsl)Hbx9wwu(FJworNnyYcW0O6RgzY0wR^5hr{c52Q7$})Hx*|gdbHVnS|5^WcYv_`Po)U4*1n6XpOSP"
    b"o6grb8RKUPOvG27EUv7SsYRIV_Z^+UA*QDB_9+i$ZNXdDu~p@nmcf_E%F$N}5N)R+ThlFy9db#u@EzH0)w=YF+_hpwO7$EIVm*"
    b"Rk91vahSfh^ZRn!fVuJ?&%O1x}&SJWHGeQV>4fwZNIgbVOre@yVNVtA_hbR;2jB1aAoaFwU2uA8vAMrc-L~7eeAP51ZcoAfT%="
    b"Y_18bj1PS}~XMSh$t~NXHWP`#0Yeq3fRi;v`g!16#1L=8c);Z8~o|09b#u|9td+pHmb!Z-;D|Phb&o?`1;H|ocFDuhY{j?3{JK"
    b"KnbXjeJTC=9-i&-)vl%>1k*(`_=TtH9fv)et(LQ&5)GCREL%?wUa3XL!4^Apu~aVT=xVX1B1X3otzdp}|Gqu=+(dEJsNf)e-e$"
    b"&)s59s=-x2z@#X|C7spI_p0^1e(^m2NPdQgkhHR@PEOk=oxJCyhA22;HnE;D7dWTH)tpwA<@|hW>8&SUbEA5@6x=H{@>i7IOyj"
    b"$1VNL4}v0$}*m7$`MMHr}SW+YLYYbV3S8X;;EGx_-mb!ZIi?(SaLs*qG~j0Ff~j+ttcqT{M)iJ-CyL|h{kEM%-6Kh#1;PjcP=v"
    b"V562P@>kU9$SZBa6LGf%ygo-v%XL$t2%mqpLlm#fH5fScn%|nniL<b3+kcur`@GEte2}a_%w6S33rwZB_VOnFxUBYG>wp0S?1X"
    b"Dzeeu_K*Z=%(pm<kmE4X&Jup9<<xwGLiMq)AcYV65-Z&NHTIKp;v%ScZ1(0@(z}khXFNF|qDP_N7B_cW(HqeaG#FH%MlHZ>bXK"
    b"_s#B?#+dDI4xTo^nfO{46!S%D0vKmY2@z#mtv^vA$Nx<p-4uu*F=|ZyN$b-z=xQPA}#VwTD(|tfEb`MEU0&lR&(lJRxYyL_Qpp"
    b"IUZ>NtX1<7?Yk7xZHDXGoMqbDU9ID*V9Lw?dA~pmc<}0wny2`|csf4(XVg2EU$=ZENax+TeugwjT<<FL;p`Nn)gqwc97S|y>8>"
    b"W!2=u79J%}JhUoA0}9Np7qKXknH*lK<WF)yV(TAf=1nD(t>_o#2)UC|3roT1u_+tPvVRs#B|jl0cTaW)(K?h={XVSfLBS`^J+r"
    b"&wb-vk-slr-NPr_$t?513-|`r^9I4qmvCmN8#g1<4N;O*CJMU)Tfmrr0J^n_cs&+3(O`$Z>X1qk<}PZwNzk-s^52!kvqr`G-us"
    b"=D)}^n>uSxeZFHA6C$^O;`L=07YFDdWs8$DbvFWZmKLMjL8}FtOQ*Z9`dT!2~35A{9LsD`7New6J$M1HspPf~0ayQX17|k+Acz"
    b"QclUMiLc#WetZg9ey8QLdyRqk|?_>x;(UV{-^gssh+xs1?NV9&7f8IdH>eKeN^9poX6@JF4hx|9m?`nM(;v@3cgMl$wGXFt7)h"
    b"ojs+L3a8e2$B=a5U+r$_HJ*<2a`?50;xHYKkAA~yPjkZ8CsL%@vxVn?vs(v71<?st9Yk4`k61{-NG0$q*M+6cQGnd=+_!$3B}4"
    b"zK#~hI{$G3WAVO^Re_$P=rfR(RzJxJ?jNN@MZmrKB5>LR67?(=TdLTPWM8l<h-r4`3d$=y<I4%NE;RWom{w!Bej6FZFgsReV#Y"
    b"3?aW#hnb<zTha`=3fmO?j7l?2^O0_###o{w?J(ME>u=+HVA%=jqa~+w`DBHnr<@7QG8Y-ja9~8^!hrFyyHO8A56I-LH>w@?(&}"
    b"R-T|b|ad~z0vdH|5Iz^#ERBc+e0v8Jz$yfGhJ(M~=TnCSZA&7vn73=nwkN7N!_Wo6oan>N0Gpp|DSuHW)QM=D)jd5rZjXS6Y7@"
    b"*IF6e>+2&~bh6%6V>+X`{XjT|+bfaD<t{XfIqPSp87ns{ubd^&VL2h85KM|5ewT0SS?U*=W4NW7&QQPxjkczmL1q3yZrvTd?0i"
    b"`+naxi|G`k(WWJ@MCl6WqE(2p{0<;1P)x9@pPd`|-trcuiWKytxj%IT1J^NjY33N7NGp2;W$vEQ#jvB98v)n)-pe8wg}$!#;eM"
    b"Umw+i5H!iE}=rge`TdCO5!aJq`Oj4z~uEn}nj?vSD9x2Nogr{G#M^S(}N?j)14j5}<M^vXmOI~NZ9ZVf4Y+a7~_>~a~mxC!vlm"
    b"Zqz^x1(Px%d%Bz1OR%N7hL}s(T`o7lMZ$?%+t2xRfN8>iMw+#9u9s515HYEo<C)s=mm5Xb|N_7S~2QGgl^O7o{fXGy?o0c5Q~p"
    b"C__pGdG3>Ps{vRkH+QCnqi=A6?%b!1!SrYv5aPbfi6-6DYAR6*1aL&@-UPQXj*O__At-sDgVovXxs+GjIx+@d7I=PEkByQFTf0"
    b"*51on3X-21Qlh={`)IApEkJLPOLaiV8BqdMmA25o`i#OAVbF4e;7dz~4L23&wP6YuA7BUqcn6jgEx1$w?VYj~WJ#0G#g5RcPmi"
    b"SODcM8~fLJ)W&k+F*yW@+Cf7`z5UbDH$7QGnQgWzh0xaNz%q2W+Ar20c{e?*AdGQMW|Tf`%r3XHV_%)E9ej5&Tdzgt*iT7gU$&"
    b")<Lf1gTWO=E{Imi&%ZO14b;N$tzK_EfD9X`>SPWDYb&7bZ4Ebl=1P^l196NoyOR)=WIoDU-nI+dbLC-aJ{)`qj_LTi9Y=m9nw*"
    b"{i~GOXY0?LXlo0=-r6m9eB3A=fmHvJJi9f;=RMjJ57>vLM5KwK1E#Dw}}l@fPRqG&cIlzb$#b?9QuS6*U}FOpgg9H_iaZ<@Ly-"
    b"^Md45T5^Pa;)1;i@S<Uyg{oBaz{%FFl&b2nK3hUcxU`%^&4!2eTDZ6YqSHl5K8$faXY??iK;88o}YT=Qq<b7FUP)lcs1_GiHw-"
    b"zm=O*o~mV<6@Xsjaq*?d!mdj##2Pv4g1je%R+7iQJi{6;H`)YDihf%CezL>#Em#8$O+`Njz$vTnhmE$E;TqA9foDgBgp#d+g}l"
    b"hcS&7hEV$>AZp9eXja<u9!6M0wR}ML(^@lT7#&ZVub7{^l&Yym?SsI5qkM|GHkR4*Y}wa7RcHo~TCnwg2)90_$8C*ukaxdYgIz"
    b"@zP@$=a&W@qpI>SpX@v_?QTR3@r*9VZK%RApt>RDKD7J5Zv(Q{?RW6Bujf!b!9bX+CfdE@?Q4Aa?8-&-5U+1O$HB6Hnp*Wuc&Q"
    b"yOlXPQB#>{B%%+&PC?c`d2H{aZFb!2}LK9ijc_aBy{%N+<IVnCjel8Z#NuaIj87A8_rV%akpfywjFSW24QGC$OmPPUp~<l+>%l"
    b"5ACsMhJ&KWeX7v~0e^3fjz0m7Z#xS)m>Syf`niRe;D1|db_}xA_6!u_ogvLhDZuqhNr&mvuf(gv-f0aw}94~99hkpa*wxb5~ay"
    b"@BWoSjUv8ZEBv`i#Zhf!OC(2(bgipS(MFyyuvSGM@O{BY_K*ANU=shMd)1(ZIu)bZJWmU(|r623DqUo6=SX-lJ-+VOql6_UQbu"
    b"X<M71v#!<m=;R-iI9_cJJ8vWb&jRH~*-{Y)2R9a9=(+X$TANd+gZgZdr`>-Q#;!(P4t=Y~*`dfcNe$__?|pSOxI2r4Z{<b1YM7"
    b"(7bu6H=6)QL6n%TMQqx0$wXx*E!V+0l>rVmnk?@!y`qsQ4ju}U>Vws>pbMOp?^h00)x*N2lo;C0rdmguun7CBXr;Jr^-i;laeB"
    b"tkXr+mfNvsU1Bk4>fx7IQtn3itt~qz*x_8*HQ8gTk@l$SjM?~{RnthWgE0FHg`qyb@e9>fDxi{9>vCp2M~MMBk$tgL^Cv2Dft7"
    b"j{&D3l$S%X(9xoj^VT4p0YYY-WsZU|cdxJX7z~r(&fmVY>Qd9Av_#o-4Ub`dSq={5uN4q%Ek5ya>q)AyYIuouW&}3Tg=GNbP%8"
    b"uSAnylRG*@_jq)IFKlJ3wmgl#{ybfej8-74%=#Q(k{tu&^e;SxcyfT9z{Ghk!SpvJARj7_Z$~4uIZ=G-Ffnls>-T-kQEgdifSF"
    b"*;VgLn|T~ncq(_L5Olvza)zE%ARnd8+6?})t^RYXRE%$ev2>O~y?&~ueQF+IocK7l8_*X0Jf%!B%F^NWAnSO~aHi!U&zjMCv?z"
    b"w6&6qZ*1FY1p!Ow7Bb~rDrhwWttOngQN$YthT*O65-0L=#`lpPyT^B7jooeIwHf^bz}($Pi#Q6tQ`6Z%F)l8>hYAKPKX8CAC^0"
    b"#*GtfdH4NwvPB^Xa#xr@9qY1vQE&mNH7IWA8{l#!T1<tHhJFlRQ8dhf3=BPM2T9C>+MnA!}e+xVOOhPtw&aH=I1PKcXtIgu#Mt"
    b"8FuV>g8TI`(m&d$r?d7Kf&fX4Xb*=rrqrB$2>tA)rzO>Alb5K%kkmCCq20Leb!^S@En>ARmOXRd;JARpIN9%{4+Mxpg5Im=^0w"
    b"&fvpJ85tKW~c@?pyp)lENFbnsn#yQ!`z>*sJDm-l#FM%D!v$g_SG;3VAwS>f{MoJ{}wDpNa9Zgu+^NB2r(MQ-&$#yITgKrd}MR"
    b"%O|g>8Li~oww%_#=e_nUa-vg#wnn+#9#`EA53C;W3^L-{s)V*YJAMiX^Nkvrb22#Uh4Ni{0JYqOSrw@C`k9ZXsN^AcB(ggbJB$"
    b"|C#c78Dk+W`=N?u1pFzPb73jJ|2P@cMKUWLll(R(P2mSsmQnPMqhvuxPepCwqFWi#VX>&;+n&#F{dZ&?E5^9()cwjan=Ef#4Wl"
    b"$GTSw<gj^J=;z7QFr-E#59sq64JMf_yYBm#`=X@<x4nw;Y_ug+=0xMd!O6Tj#5BhnC|8UjyMq8YZliqn!S5&{;b7W-Ifa|?Nw}"
    b"G<o=C@-G@2BD~rg)Q6%73KKFA)bh^mWov{qoLHJ=etV(3X^Ie@2ZE_ne6cH7e^I0{cG=FUSo1ImS9-FkdN<=BhsYFf6-07L3_*"
    b"Vj;cCSHyqXa2}M{uC_V6x&DV5)&QwqwRwEzwcOt`4`uA0io~N#ah(9jnuFCSjj?m`~QK?XWlYomI!E^9otD>$tm;8cX+{_6R^="
    b"@&_$5&qlB^m1z%VDdCrLwVwROBN}GiVL6S@9U+F#WR1bFy(CP$+x|R^PgM5Uj8pZ#XQKUPy_O7;S(_VM!C)!-Dmw6XM_HGZi`y"
    b"c;*B!scMuv0}3}TRf_4!x4Zt9bUEu#Ii@k<PQz+ztA&+N6U%Rt)^z%ctl1-_rUqO@PbT08a)l@OMUXv-*SbfVweeizMW&Fl1qO"
    b"<be(6C_`l?e}NCT|?vM0A}%WXx(#9d6=^NS6KG=T76eFUcB0%<Kc34@FMC5I@`rf(wjrMudbnvUN#geUPsrAipNaUOq@Uv`^pL"
    b"SHCKnGJf#+{&Zbs6u)8^_msXuV-wq!AH#)DEp1gd9s~!YuomEYQ$;eWlp*l5k$aEx<sYHu<YOg)am**tkCfYF#Od0CO4SGAZw&"
    b"}fS+E42eEbE25(0t7$SYcDm(P3G4$-2AGL}uG*P4u2yE8H8MojkINroNqpfa|z>`+C1mB_iA3rsFPQeRJEJRTq0!xlbx(P@%z%"
    b"g$SHwQvC1T_CX158a_{ny#G37*4iT8`57#0_|mIo(=J_Gt56pS=C|dj=n!rZ+qhb91b4}cEyx&akFTx{&Zu1@FZSe~f14!@4O%"
    b"6BgA2Z%s7L3Dsqi}9>)TC@q%ZggBmyXe=$hB|sIvaZBxHm2(`H(O?SgbszwoDHNk=hS8Yolu2FusYK7N~6tq#n!{J#!Kv23t($"
    b"=PR(hWn66gXJRFY8~!^Rq<A<&%+P1SxXQAI5uHH68sghsA7~i{?Wnk^-7}0Zr?+VBSZL(dJ3j!F@FN^a#Z7a*1c<O+uIIx{Ktv"
    b"Pna)^lBUFHyug1<;Jq9Q6)vm0y3a}Pt2A)8_6uzTVVK)neqrQJF<bdc5XQ<cQHl^uM6I)|j#l2&XDjA)7Oi@#-i^GgZgB_6V*s"
    b"AD+u054q^2AT1@-2O5xb@eu8AxVto!HklsQ*-rgn%EqZNCA^3Y3+LR^Q6H=IgD0HEhYg>4W06Me^KcWK9f!M+?mNG>-h6X0eJC"
    b"t5e~hZUxc=rmH2W@yRy_;;l<2K8E=eoBoX^UlGErXVWY-`rBy|8#4UOy3ZQaM~q<VRtp6kA@%#OQ}B37ur}-9C8f~@1_hC#zHM"
    b"XHiv}6-tJbW;zpYQars}Y+8rtoQfdgX=w?$-)F8cSoK&ajFe~-OVBK0H}dA5`FY2FG<6SJ<)m&$2kw6hv_i)-YurabOh1DrTPn"
    b"Y!CR%hxT{pqi)LQRVoxeHPbQf42|Xrzcch(<4j!x2Km}PzrQbwzRluSczxHZ}ZpgyzY+d>|k;0-&<k##Q2%*WNZ9Bv#yGty4lv"
    b"^ZkEU0hp%%`+dP3wesGncv<h_SGnY;d-e9n&Z#POw<t<WDYNx{BAGFcV#%Mmfhu5O#EYHdN^hLO+ghfPm1xa|1c9Edpv^0YHlZ"
    b"%2L?z8C_#)!`Ndvx|e2PooFex>qss`kN;`_JLX8Kz#eLoO4tl!BvUODZdLJaq_)8!>&Mlk|!bOxKYL1ZGNUz;C9H9BM?nOMq`^"
    b"`BNJpL^c)D)7(eK%lmVaxA`b_+Mocov(*W8H9DY@H4K)|7$4Q)MOHC7&Z4FzbxB9tNMNaa1|J)z>4#_dbf(zc0D8wu)f$(4vI*"
    b"fuqkQeIvihvvlGe)S0?tl3?}K7%YhBjl_N{S>x!<)ptX)J^W@S`Vjd9i`5qQZYs#I414y_cI)U95_^v4^z_grFYQAFF$c(cbJ3"
    b"R*>g+FsrxDeS+_uhi1+pXkxs@ZJ$7%K;l6lU7kQi}yOu?=tp~#cCY!mJLS4&!wDd^emV?+5s_LYPO|%7DGF0oDK(Ilda6=9d5#"
    b"Eo5iBl*}-MWJ$QfCcN9_Lp|wL~e>PrXEy=3SdW`MT7Rv`5EpKux)-Jm)L^RXpLRcnD>F=FO-*s<=5f-E2+?SULExcM3Q-E+JXa"
    b"B?_LF9Srq$K<o-t8lQKvJcG);|Pme_Z9MlpLq@sN}2yMIHK8636YAbq{MGZCdUxVFt)%+khRYdB90XHb}NcfX}KMWwc@d)^FS8"
    b"Q=xUen^7@pCNb;&R>Ob}4Kv26=}1kdx07SXYSXd0f?8odd+OTS0v+BS)=Y&&hJ)zIIi;8@Yd%o~t}TDQ5i1w2_^3O`+i_mXr!{"
    b"-RJvHR|?tT0*$W*M%D!xx6FJ~#Vzos~j4b1VM2FR3Tdr8P7;E2_sO`>CYL#uXrHH>J_;#Y#J^V2^Vid<5b=1)(41qK3{BSj=y4"
    b"zg#fJn-Z2ro;mMb95seZ8SpVxO9GP|70gRAL4g&bsiI8s%7ZlXA}k`6EX|JbLWVRa&<`j>tx`R|9;zgA!#4q^vYPcO{;i>e4+B"
    b"L5!Glfnmw?H_4MuGK3tW;%s<?*lUyiSoBlDzlPtEeQajbv0hZ`ab)J2`?L7q7Wdw&G^%~ic-!f%Qj79o|?RBJ#`cF3=oq5!tiR"
    b"6Si*VmqxRxSD(S;o`3(4Pf>om`|X#|+^wkIZe*&1v>4TT^@BszQ}e=-HN0oONdN9U-Ci8ny30%%gtp%<kG9l>M#vK+pR~&q`)7"
    b"#L$S7ngg>l?VRP;l$lv41m!r&YbP+KV8DVoYPOu5viU_duUALHX(2K&VDoG)oWiJEta|>el>}5yAa~Q9yA+9XF_F6T3KUzNS<s"
    b"nJ8WQiG@lG+M+9^wGR07oe8`Gw~ot-j9zff~%>~t|j()8UOKC+w3vm;px!rnz?w=BQ1@hZ9MfTM_p7gWOlr%9|{&7o_JU=pi6F"
    b"pX~|auwtBdGrOaiR(7Ph^+IXFlbSinH}`_=v&n+1k3!MdR+O9i}dDSi99t0sB04+#=HFqs9?P`fEcryUj<hUfVsMB^OhZCtdfa"
    b"Bge%4#-ZdsEhd_51RT*rg`>Na$6L+QC7}|ceDyPcJf^jvohnuj|b$B~Q^*HU!+EVFIkhbvjZwkv+h8;5_(tD3u+yl2ba^o>vol"
    b"gF3cGK61TC~!uCPr8J{!=3MbD%hY+s(8m@QhfZ7>8G1wb7}kpvkpmy&M5_gpMtuS)Kg-wZSZapba0OAm*3nu1NGGA%CPZ1l%lk"
    b"pfAOQxm?dqvGn(KHO$-T@G1SG=E-Jt)Ef4zQr@AvYNw!nY$Kv&Ye!_1dsU@5N``5Bn;<C{DVcBn*@3POtT)L)S%#@6-(EF8qML"
    b"fElD^PS3oIKXL@H>9>4p|<W!G}nUQJSBgVz1}NBmElV7|}K%q<5L`csxvN7zeT=%RJ&=23S~Rq<Q<Eno=8`UMt|q(2>YbJUuku"
    b"5=ZfsNl-d2HfgXNPo8yv|h??_T%o_S*Q?^iJ40Dhio%CA_tMrI2$6}qQ%-?s_pt@0u`$H(Z<8Q!33~HXYFaaAqhlzt6%lVlXT!"
    b"Ow3Idst>bMdYub#@F*z#jpWADlfsX_AXkw>4_-c`VmdkDQ9T2pW>t0PJ46-_Fa{Z8-wZ+!+`>G8m_`D%mh~{A1=^dlS0uO&0&M"
    b"w;%v-8@B6{{MB{wWjcoyT^w0Z?AHF$C@3qcRI}GoaXHKv|Z<TbT(9&e7KS{|tFYBI&FrA*5g1AHC7*ZJoc{=*$U?y5BqobIWYO"
    b"CgctY7}TT4`_X24;ry#sweFYRQpcuMx4SU9N8PyG*y~_NK%zV_{`XVwn<b{4(H$G5KXP1AJLo^X_2_!KZQiCC()YHKTzTiPpT~"
    b"C0I1DJN6t{-Yqm)ae!Jf`yxOUN3&!w{}b1d$fRO?X@4?`kqB<D%giHni>VF<L4k=65)<?^~P%&UB8DX<yDn^SkQYC$_ICGy|Z3"
    b"4<^;WFF)H3<m}^nlkgNLG{_@&bO@^7WAakiu9QuoDdJ6Xzc1d3vvLN+O7C9QGo=n{oB<5jr~=K@PU5UrF(U7Z3iAg-O!@nY6Tz"
    b"B%)id96>Z#m>XSmDf7XKv_;(+LI>BbT3cRD-oavBg1a~K`$oy*D%)!FI`xkQnGjU6AYfg1moL;YhIjhkojy3h+d@G^1@W2Z-$b"
    b"Gkg>(w#2N@o=>Ye-3CHD9ZW<9h1JG@T@?6VF%%n8%F$Mhm~%^<gQE4D=Q-U2o|Y3U=h`WxCo!<j4TV)`5!+JLWkyX=RVRI;sP7"
    b"vdvoNYj5B>YDb|m+sEc?soNW{B?*vh8KO1=bnyN&_h%kv>tnPX&58*U#!>HamEhYMLZ;wgJ@8r}E*bix1~^-Pvom>~watC#kyK"
    b"VlUXT}nj!LGM{wVFuiQg(>+VUtz`72fJ`8EhX%L3CSq`{Hyx0R*Y{1abF1UstF`ln|EX_3hs0Mk{9=UrE54zXCU&sAeFz6Fnfh"
    b"@95OO}&l{8`NLFJ2txlH!3c@iIUtP_6p^vZosJDt1afEB~LT@ZGmK0d|P*iO+TAXJGIH?N#&n<*J*PILZ<e$q`aC{@LPd7T^%m"
    b"Skl1)4YVHkJ7{y3M|7RgjP^lo=^Ks?noy=6Rdkxf$|6+m87qvRHukJkt|BmMKhK1nOl2E;64NUS#jjw0-Ds^BC$z5HKqn^!MVn"
    b"|K~8K502f7cYQPVJrL4XIyud;0EFjU{<!*$avkIw~?oChTY56-{Bb{@P#eIhRAO-q?18$9i}AVyC{3`PW~B#nDb)oiEqX%y)fm"
    b"un~_!n$pPf16;x)6}mUstp=wAk~M_<*D0s&=dR7N+R_VCPHmzTM;ocXQbl5mb}Zg^!pB({ymd~!Igq{_=#F2U(6&{64jr?fuj2"
    b"7^(U^>FBHuM#cEx6toE?5!2DwSft&D_x43g$rHN$IxXpb5p%m2;9wX^vqpuQ%%N5?pR^^D-Wu52S3bAz1_yU+mjI*L1Ye#l+$N"
    b"YT+g2j%AP?u0ze_<G+^VCPxrEIp-<Ix?RQQPn75UUasv`46_l3erl2Mr4!g30L=b0>92u`bKTaud9bS9Rd}@o;LcEW0c&kk@T;"
    b"+800B)-YQ(?D8(rWg%kFU-*|UC3P)|1Qqxy@E(d&V(Y9raT5j8_;`!ahFgrHg>Niw|cLqM`kHeHCl`Z$rfjcVVAz8Jg^rq1qX!"
    b"zL1?Ky6^ayD4U=yDBsEB&p<h16Q8FffWfkr<-*_4vu>v56|YHhW|zkhtjfK&KHvyLNncMo4I`4m^0PLs7OKo412p&Jwkpe9q8F"
    b"S?z?BJ1BxV4_FPD*FY);u@z$yi`HB_XHnD6a>t6hJ5zLI4IVN6hUxgM_67z-9HrVpl;>R4!5!vuS5#6`6oaV-xUD*<bE9U~*Gy"
    b"2)6x*T~Su%lCweYYpm<qqrzKmAKKdg;q89$`^&^1+mjS#d=st%)%DAT<(Np2%Xu6)K@Xs5%AxTq0%NkX{~;Lo?OPhh95b#=Ck-"
    b"J^KzaZth`0(y;X>>aeOcN64MK0D~f3x}OiaNK(~h0!F650#ws0F_N?+(~n91-TVaLfzS^6bD-TqBNM~0a`3)jR;Xb=xkhmzH&7"
    b"G{j(TRaLCzA8Tyq7GTV&?K$x$KJM^^lfJP`pI)j2tHtE*~MVZ}__2E9YW|J6dm4hg4#oqw>(4jS~FiQM*kL-4nQxCqdO5Gy*LU"
    b"r#fc3w!P4;y#OZ9;JepZ&8xFi(l#?dg0`WP`IVuqcXF*u{37pBE)T7f}JQvaB(g*{~_$$jmRNDqSU`eNeeGb9BPVfvhjf2CxZt"
    b"X2-tTtd!$_22ZM@qoz%ThUpu?dn9?NfZz54?rZ_Xp;}12t(xwhe`T=Toy2H@gG_cAnuaPk_gxFmrtEZxR<+q0#BT>|6aruXHmk"
    b"y@=<cqb5mmG;InDmlU`0LiJ&F9R5J5O9R`b=T?0Y-5@vWm9M+mcin7D64iw8%*z|YyfXs3+6TdcUS#yWd4%XT<CoU5$}&dy;$>"
    b">*cU%VHbbKsXF|P49km;6ob8T=v{{uv$^iHj?T@@D9Uf1%;nR6;?mGqH<UatMm-sWWwbt#Qo!LAnB+UexoJKStW{Bk9+p|<R~>"
    b"1(W%>|&8%Pi-C;_wt8#3W*%W0cs9FkHOj++VgypW5NGvLsPA$(X1Ntn)Sqc@yeC@^a*pgjzQRc$y+ND)T&>V=m@7oy#PI+o>DN"
    b"tW%oi^vsWLj<aPWmZp?bPsvXI@(#il}_l0-)!Cfr*gd4let(14@-8_o?{WYp;rs@alx0@3l7S|JxCSvQYQkW@F8SB(6fU!w`%8"
    b"{hN@=OB%$=3QS_ip$+iJ0z*<mN$kSS?EJOKh%9B5y3e~N0Z!%IiGvU+TAyH)fvR93YJRGBWRXO<c2;=D4;e1jxjKI~w4H%4pjZ"
    b"0Vt-7AlzV~EAtrIq-3RcmQjtRSAHBC9&kf{;k^=B7n6ye;47Gy0f-IK)NBXl-^C&b3<{Ii-8UAA$t?N%2#b|KCZ?ko<;g9-Ps("
    b"aZK@m5tOrTV~iD`lG`o-Q!VZ&DWZfRza1HFGl&z_JZguIg_cDu&bRbnwPu#KPFo#mEKM}HQ%E)aSdkrdToQ{K+9=;wjmAZ>U2y"
    b"wPX{>u!wbM3d^-S(EX}mJ@|+!g@bS*}*$&#OHikW=gXxkh^50Dk!ezs8ZMSm|N#kH;sNE``c@LrfwHpA7e=1p>8UncOtOfOB&^"
    b"A6?fR1$ducte~kt9iyEP55YKmfWg_rF-_`|Mf306pEA8R2fGD#8oVr(pC!;&82Blc~(9f26xRD_69e4O@IzMaQp&Dfa^LdWZel"
    b"%98CE#8Rgq($ByaGsKKp$(I+=tQ6s_FyQl-Blv0t7fD@Fzcu22_u<fDOs<gwCZQ@cEHQ-jwx)NZGfxY#@)n#Wyq>cSym|FKP*K"
    b"+HLXPG&>4FJ%^C@P<r!K!@3g3C%DVZCm?PW6SA7x)K|5{tHsCb>-*M>KBODb=zzjxY(84&={UvkwQrt%$tfH(Xuy!(wpWfoAH^"
    b"p@>tOU~nQ!3ekuMvKBa64)h8<&|=%^o)#G=aN<9j0Ug#_?|Kl<TuP-qW?Y8!`8eTMfpjV^acjh9Qh{RWW;}zx~2WlT4=no*`J-"
    b"7jWYlq-i+DhST6MqtHhfqic>`sOvUUf#XB|j-*%ZGpvzRwbu;g4{D^Pq*rO&xVkd8;sx);pq(suq-rNT1Wm!Knva;xVhOePMNC"
    b"J7;I9bP&4*)z_=e*|_B-HBm14~RFhy$T21qi#*)>103*w@-8&b=*0SV7N6Q;6Wl`GL6>88F|eb?krF5#zT3xAO%+ig@nnXctWh"
    b"`XuuVIbh5VtK#`E4JThWNLlT_iHVySnBzT50jm-~EI}m68*dlJY<=)P6a8rzRD_DsXmdB*Ib+KD#sT7WO3i3pl?#h#WsguZuvb"
    b"<k1KPxaWEIL?rrSi*1n9-nfkDJ1bDYa)xSFCsAfd>uozaxoaFkk3EBZTS8HBb$($~id#whagP9-}hS*_vK>Nv9NvW))H<ja}#^"
    b"^JGJFvoMpfCm{hF;ZTPxk6O<>V!ZCocJl@OpROGTm6`RV`BOGTVCs#vLs2zx~pC6l(H&Z8Psj_cf;;wx&IQ(79Xx7<Zw`Zw_u~"
    b"q$iD<aD98<Hzq_NDn9d&SfPA*ws8@_Q@Y&f}dt_Ku-m$BccGb$rGU1%mXGE7LK_;)mi6Tp=B%#}vMek{HJNU;sx7G7<-|0sD@E"
    b")|uA|>8vZ<SaB!L1piF+SNj0fLI!3oBmfAIgXg)Mx|jIg3m)jWykYck=07GA0z1Tnpb@fBbm%<kflftX~WiHzOX$zntFvXf3$D"
    b"<7s-dXqMJl)f<r@g<BpfaR~C738RbjDFT8<#?HPfXFwZwB0uRm?%d^D1_x8xhL{tR+xX}#S}s*tF6i|y+3%d?;HBl>;^i{Udu)"
    b"BzLBAltO(wPiQW&U<%6$7iiR!@dVh6c-td~*!Eq5f5?gkx7F;PsH%$>g67KpT8_J=-|iP@%2K(U*H?Q$B?A((W9-f(E|&5HcvE"
    b"p-1m{;rY%pI8nko<B=h6V9|{_x~Hwtz`Qm#0?d`WA!Q<A;vd(>GwP#kGVzmIz9<QIm1E`dy2^Fe)i2o+iIe10?VzGh4Y#-`gIq"
    b";O&MA9Cb(H7zH`5r04}K)kN;3=tw95<J0P|K6A5H!eAL7S5yOvs|E|1a!X2+M9h;m8?^#lm892jG(*Bb$U}CY3o3b`n!3k0Tux"
    b"cK0o!1I|C@=d8FD$tt8}Q<}A4#=I1<3i)o<NwRfs%#5oay2uePC&apWJhf$XG3Fq%E;CYAQ<brwSl8;jdQ!i;f<0l%ghEly|2T"
    b"56dUJ0#<ANg>__ly6@0D3KaVu4V=zp1kOO<447LZ3oV1Kv&?Dxbg}41&{uDxaeL0HqGX=1TCmr)l`@8cx2-|upH>_PJ_1{VcI}"
    b"$DErd7+a${UG?h5U%28>i7<<J_DtoOTRSVx4l7G^@OSBGhZWpN44fY<yLsQca=#Iv1us)yQD!`*Te0#E3AoMYM~P*5Dl8ME48+"
    b"@M>pn1fl_|Bi7x1Ai}d-`(S{Rwe0N2b9B{sB1d@R1;U$=sRNXwG|L6n2WaA+<Om$+IW2}Esx+;Jgx`d%w-H{tbZ<bRTf@>nVgh"
    b"5oE{+|ifV+(do6wLD$a4Ozd{=;L)s$o`$~^LNL<_kmYQOb2`_Y;su@H3Bmd(%jIxOQySacF(Om?r;_&x4xLp#+KHb<hg(yGk`Z"
    b"t-p+L*GGcY(j;;Y-hINU}HoP62ntY*PP_0~xlzfiREcz-~Wny4cgDOALwU=Q}x!3TWF}Io|vdJ^xE3kHVRMFiue+R=@*y2$LD`"
    b"(%d{jk{~<D#$@97RgSdb3<y)Z!p$+v;=SJ?T9&9EV0=-D-%^Fjx#;nIpBiS8!{!)<IA8-;mOkH-wf9*z)2I!~rk-kYpG0iq$Ad"
    b"j+i%$?+A~U_(vp~mkSUpJ#Sv=7mqPI3GS>cjbQoX%=7w{QDI-q@~*mY|e^Rrke=D`|lqO;fXKMn#0wvVTr%r~pxmc_y#{_49_@"
    b"qf)D?f4~{Nv4fSg0$fVIJTy5dzARh1}wt7-HlJx^O?vbcKmFerkL(@P=_B)$4NU64<XXzj~Ri|I?}cVq2ka)<jp^?zZGB_lY<X"
    b"n18R)X`m^`p4EJe$_h1-@P4Bapf4F3yvU!vr91jvPFB0G%!#1+J9#ZCB=`kdvRGFf)u<ZSJ&z<0<q)!suqEQapYEO$_Wt(^*jS"
    b"~DHiq`iwly|C11|kpR?q|4T&lQ0AucQfQkGaoigNbDC-v9ZijCVadnX*jLw?_0s1*Sc=xYcmm)H)nxo^q0d2-vWgbU1T}fcNQK"
    b"B@eCvMDzPx30C0dpCr+O3%@V@Y*C<^X;vZi)L0eI8T;XT$V=>1+}=eh?C)52H`Zi%$#<OGDP-8n`$FN(>}nwdl6NSTx3V;sS-?"
    b"d`dd+JBW?f~yu%4S({J~(2%Q?uC+?3FoUAw;Tt>`o-IrF)0g=wIi(uVo@xzWsSG$z!71}N0*=j<$4`f#jpaxHol%L??EV`@?5d"
    b"C-~IVQMKck2uuM^}ly-6LY)9p>nGqMX~X!ZLZMxWCWr*68cFe4WYwe(iy+s$+(9pYOZI+|3mzAy1+Ym<!vW{6J96o!LIK3z0&_"
    b"$uUle#x9P3(b$<)@HM|1SBd>fW!Q@ieia;{UwE*C4G<(u3UuE%-(T#1*2pmAKgo2-|%5WBu@r<-uN^Bt;K57yOeaHK!Q6_%{um"
    b"CuI$GJ~Pvuv4f9g}Bi$+MO+Lo$myo1E<ZAdqLzIyMs3p<q~}T?ugn8Hmlth?Yv5<(D*NOq-w>i=A1Plj2cMyRnN2vdKev@MdK8"
    b"M_|&#el>vFfx%2>aWSermeSzvNltj*#9hXrZy0Ww4Pf&<vXvKdlFe+7YnGdG<|t|I$)j-9zLAeuiGJ)teqh6nWt}E>*IwP6`%2"
    b"F<b)Dh0VXXbbSw89->lZ_xwj7+&q{8#@lxF&7WsYwns?-|TkP<e1|4WCd55FUsp7Y?EmH4=%@0uKU-rKNVY6nxJ?`5)YNPgsRU"
    b"W#}DPo~n;Ub)cRNy~iB$pYw-E^Hv+?pU?7@;mL%*+JK4tv9F?6lcGN18smiZv?+)a+M8ld<UbjLYr09_Lxt!y>XUrSBo2;RF*G"
    b"nJ#&z)C7~sZF6e9%Wk12=t+t>a1qX;PWA_5sRc6y$_PL~!3*PH|`{G(%HFfFI?z~w0-e$<Gp29$o5y%pGbP4A$0T;MSb?sPwyx"
    b"M6f!>qVRe6Nq;=Wu6vA&x=;tSUCH65hwu<$K#_T}?50mBnkO6}tUwDm}{Laj#0f{K-f*QMnfTRrOpUUVXyr*nV&$fzZWTLvV@|"
    b"O+5CN{UmC{J2Od^1%5xJrN70_-05Cu?bp9Z`jk1|Ftam5f9HHq>`@bDHJrJniznBUIq2=YAEVQgrjpdj(=(P_5;r1(xWr-Nvm2"
    b"PjhHd>mBywD{?gQiXOi{s|vre`*QI>i?0K(xaids7PVFHmXXyW=SYJ4m}B2jMx){j-%V2dveVPas)cbff12=rN91z%_9OeM(%="
    b";gg6HNPjTshG!N$;ulf>A`#Fwi!3()%;-z!mSB<DE&Mn5JDd80@1zcdqG|~z}9wCdYR>qfm@O`sCArJvzBVR%S6pS=ID$56)AZ"
    b"i0qTx~@0!tijoZ}CRq||t({XK&0>h?BTS7je8~^+|<_0dmN+p~Vb?<i0a!SGYssO^=DU9Jl7i-K}u5cbwn36pOIx!@D8_yDnXN"
    b"vlMUqHe_SCCRD+g%pW$oRNE<OV5n_o5u5MBCKd#Sy;opBIhi(#a=9&~K5%p3>SemZa()$?j(6zjVS}NFi^2V*f5FhI4WYizs7F"
    b"MK-T0)X^32@riFj1}ydC0EhxP0B(6Q(<=WH<SU`}k_Ns%ff})U)QAEQ50j6(I54(JOQ<uDHuuo={cdg)CVz_d%8nvB?i9f`=(v"
    b"WwF!sn3Fy$}@P_TpS$u#BV<u9vvI3|{<C^yI$RNKUyl<!MPeFi5O(|s92O{}1Rsr=0hdb+LrQOs>Trsj)lVI$;@U$Ht;C#p;jA"
    b"EQ=={m@F7Z2D?Hqoe+pwrfl8QF@(J*cPySrl76wZ1~Q^LxqlqyEoeYaiTp@yWiM(#cAn`ttQ`&XeO&C0D4O2Gk+gdz^vf4W>ig"
    b"fiaC-?k>C343xD3qx@5&<j}ca)54>oha5s-%V*I6yfbSjB^<E{5N(0w0@F!{w%@hmlb4J=2Mp`iu0+PWWSpO2zuAbuhlqZl+aX"
    b"qk4RjN^o5plEdCr*9id%jR1UlrA_1}3R5zDuK17oL%U<xCV$>>{%EH&fzpu~c&-o28(~Orn+zO00{9hrc6WxyGYp!^XkbDfBr7"
    b"DI%)#2G_h@*>K1zk1Sgy<uzZ)R;?<(LoMjI_T~Pg4xSC4?^vp&eAW(ciQC`hOG#}W7?|Yy`IYlaNlWi+O_#mwMFZ>H*(7>kM*e"
    b"~UbT`0s?VYJ;3|oDYS8mNF3Tvlz?TzFq<LiTkzJWRk;iKDw>(cO>?VEO<MS^-3{0#V76Lstw@f)NO$b)3!8x&CVLQB9mFFxyiK"
    b">jp~wW<Q_zRLG4=tIrBR6A*9TntG+_oi+pOlQeiTVE61S!=~5ssgxbKI#JyaT|qWtLGNXj|?<NTu!%^ohV=Cgik!LNDcm|;SIr"
    b"w;;1dz|6I6DoRjW4OZ7FXjAs^*hH@?eA<~Ll7cx_^G3_4H@-G#7UUl=z-xXCp{rxGc=Ok}QxkvX7!gkXsZ!}|`&;DO`x*??yLX"
    b"%x$SIh}>dB+};mv7r)au$S0Q}oDj2|#=nYGAqn7=H8?ke|>-K#^|6RYR=$VZK9&SoTE2bM`!GRA0r&9#U8TK)GLV*iV3k{A_Ht"
    b"AGy47kN}}()^BsQmxuN*?Wrl`PL21~{?G9T>oTA}t3CEP6P*S|I9E>J2HS#zOTEzP>3Fl>kL=bMJ*SL%n$$~{vI5w9??U<>y5F"
    b"78=H_WU8v9Y;-T^qS8LSB+KsC!*sMd|xaAu2W&OGdK?w$hJqy3Z72lH6WcJ7Mfjxm5qS*0HMW0_zT`*w-T-YE9U_o(GnEz~lU@"
    b"L{eB?Czi=kTI?>#?QJ8kj6Ok-kpSN2~ze5p}8E@<OlD){#QYg+}SioCm=;KlTz_{&I!QYAzvA&yyZQ9B{K@OaHzdt*D1``k-)a"
    b"m?8KDoocz5=yffIo3uuo}u+&vO`34ir?#WpWup-9gHVqilX8da*i!^)uuC~k3L2qZ>n&$s4CC2RIV5x$6^e@*GYhGd0pLB@S?P"
    b"?mHtlHs9EVFsdFw3Qqj)q0D4|~4Du*Vb$g566sYZ|SZ<#3m9<8j~_g>^&37z$#`DO;~`-4>x{S7fsZqr%Kho4O|AJparAt@7i)"
    b"+SHh$u$INcHE3V~?R4K~X+-I=!K)9-!>r9}P6e~M!S=1lkvHZb`C=B){4c)(xhUmICyol9!2UZ|6)N8azb2HyN8A2Px}f}In(G"
    b"$SWA4tc|7h=$nO>NK9ctfkoG8hwo~lSkWh=Z~LEf=uH&@P4gcRmGpUtR#x1gO{TZ_UM*H%-yiBZmbeQeboIc4j)DOnHSOywaAI"
    b"DWuH2$r5igoX)m$6~l}&ThFG*GhL2t2M8g)=f3ry-;`to|uXsgzAXN3W@aH9aLmnymjWNR<E1s#(S*O$y(|Va!u9emTE}P3I*)"
    b"uMmv`Y6}Pt&(K8+CTLNg<sM2B9q(7;fqPbyI>yw^PT{;~J_fAegLT4=_%Q{EYPPp$L`*phR@z7eiaJ{X|<a)mitM$R$n4`A5(<"
    b"fbWzHKsmBE{21-@u7(1F!w!7x9UQ1%d>FlNm^v^1>1J`kE5?IdT1vmi9<}`YcPhKcMM3<-V6A>Eu@J69_j7`?ZhYz@V4llYA&%"
    b"Tlg=seY?C>#}NFN_JUndbSM=MN%h@^oWw@oHJkY`&wRDZVOkXV^|@ywsi*=vSi({`=!*<7Gk|m3C(QmdTUzhr8`FvSw3$da^Z("
    b"iI^)Wt$;2D;X9itVjoeWeka1b2t1w9JvhPtGi{|!oKONr&2pb$lmTFyy{&j5gI9*-k>_EsTB?IoBQDbVhjGn^$~au$C<C3%6-N"
    b"I`ESd}4=;QyyGp+){;VD5~((J7#?f&iHi7E2Eb1U|;ouq%69biev`d=2T~b*r#@0(Or7Q(^vE>rt^#`z6W?BhiQjHCaC+DzDB)"
    b"mo(7GlnDA3CXIgok9+0(0<wk@&3k(Pm$RyQMxYJJ`rN4;3EAi3_Ge{$oJuKGM+B8_7g_?m5DJ=tK^TrYw0|t;8-Ki6<k{TJX%H"
    b"N}R#)~(+Iiiu%=|ay$1}c-=$*#csUYt-O9>%+5(^=dE6h;CpAGLWx0gJz2fsPY#?lCORa4KdiZ>ur4iPJlXprKzIqy%m)d-Chv"
    b"QJIapt-v6UkMa-6!`4#gX6~3U6C@zV4zD>>2x3s$b<I7i!zDMB5PzMDj(Vq%6GT93XqLv{%Dym$sI~bjmm4*R>AS>7RdSqS0xB"
    b"Gwwfs%Z?N!Lb8H+<6flcDt(n>FbJURsZf5T(f2Jq6Y`5$&PkFfHDW}KVFDSBCFmChYWNzAtkGemCGSK(Qv=az~W`0f+{vc@a!x"
    b"r+>FR<H}4X9l$tTxX`Tx2J^gCXwSa{XPk8{PzTuk$|(-oV|9|AoTiEoxI$xfd&d5rnR!n-g|7xQwcBm22#+hcdqV;<H!oIheu{"
    b"gn|$7MU;S{MH$|a-&GYn6wv<7tQdQAjo(dNRha38?hW;2%yV49}u8dXh;8wh<gTNj4{Dn~P(^Jd4aw#VHPgC-yo)jr7Dor<Vh8"
    b"VW>vWSg_ySI`CbP*}TW+R2fg*)C=2_<J5iKm#OgrOFr?I+3XmxiMtTcTiKzu43?EVp5mrq~?Oykp73AGFj8DWy1NusRCmf-CWf"
    b"6lUJ=s}f+03RA8o1v|cG4fP$jEIH&F!*Rj3*hYvZEVXeMYE{<AWU-tWw3)dl9GVt6WIO)wN|85`VyZ#%6M^W0N`6*c@jLM;QXd"
    b"24TL~}JbU*VM^LZg=C_*LPmo%f3{snguDns<W5ACCbISg0#N1<Be-R~TGzvG;EwY3=DDtmHhOGv${7lj_pDnY#Q^nX@e-$xd@r"
    b"mPqHt}~xa7-D>FrMD-|Z*iJ5D;o?6q7DNb8ujlj0jYTk+|k)Toqaa`Ti{@Obz7F7l{;2OUzAKCc@w=#$7J}qkFc)ywy?j}b#Ij"
    b"Xw<PbwTHw6GFkGQbxdR$5E}>Wd$RJw%<Cq(f&VwT_w8Fn~y)1kQ%_JV2vt}%thy{RO$w(5JFY}YhNCEcd;AtmXaDHdI2*0<v<&"
    b"<sb`FCQyre4cv0nU;**Y*IZgT89@wIi!Ik2TONTy^=ki`m5IB{^#$wItmjA9^~2%$?CW5;D0CeRrIOL_7KmZ~Tfk1nI@#*yRRE"
    b"ayJ!oQ_jN9Pg(0?r(MT9ey4jTIGOTnBcW!yBcQ=NS$7dnp5rZwg+syd?bvW_!6Z9k*o0CSo{8s0^jaE;CzGkt5#%3F6W}y4oHv"
    b"^`6_oGg0egY1e|u005+x&#=zvRVW)t0}Q{?Ct*n&;g(M+#1)(zXuU(EEQ*J^;_(K-^Mss#M>nFi1<E+4$RKCb8x+qRJVGz8<KD"
    b"u^i}&+Bb26HIS<N8&A4-5W!2Ib7ObBPZ*UqhO!nWUP*wTpZdzlZJrnRz&rz$5@G>qy#R><OVF&#nfL<b7FF2y--M!QzT3s({Nx"
    b"Idg_Q?P5;QU7%7}T7w+-t`rP^k?S4#+wm`MGBADH4gAb;a2)Xay&%f4mUGGS&f}KP+j8PS^_R=f<uC&SIQ*;<EYU<1*;Gp!qJB"
    b"!Nq9Vup5Uk#vE0*^%rL)n*tY^V!H$!EDQwq3uD#y!o{kN5!ZNf^x_#w6Z2jPoL1HdG{1cM%R$uBOCqK&sF@)E(2X6Xa~ypQH~E"
    b"GNN)aO^9{d@7z@EK~E-Kw~IYpIJaiJzOn_$DjyyOjD+03lqdWtw_7q&0G~B#o6z&EeD@_(wjWwgODF9CbP)~h&(o5Uv%#dmP5Z"
    b"nc_WrQLfDPp>&YTdg6*ubb1}PE))^V_!%^kx&lxS=E5K7`5f9HN@OX*J{)s7|w1@bGdG^p1(eX(Dwc)AM|{0@8p*|U!b&-wi<f"
    b"hVod&!PaYrJPVx=G?^A-0+qa@!3P}_MhL6MBV+WsqP$1ORQz8UlYLI(FYmlnW&+2i`2r3<M(XZAMUh$5)Ci2zn;Q8!XZYBUC%e"
    b"?LYo8GzaHTA%vt>CmC%Fpp{RhpHZ6Q_`Mn0KyW^@4&~8^7$riDd&AyRu#l9XBg}cVMR9Vw8!2WJYBNisg3M=56Vv48eEPh!T9V"
    b"Y17N}Emj`_$Tgm03A-N5Pb77_4;8C?3gU-n3$u7m>iv*pS@uofH&1kYr8{;o?G9g4_2VF~B1}5TR^xMy&$#cJ>KqrAUnelf`a&"
    b"#)xL?_e7*97%X9(-NhT(o=gIEuat4paTCNeA&Ok7G_+txpdyD0gZNUWSIW<`?N|#07sXQiB(RN%9q2}5LtfEmGN3*2R7#3u8GS"
    b"b(($TfEt;rSd(grhdTO-_3v7bV_4Tuig))GpIIEl7#Tj*X5wFnu6$@~}xT>r8>EFe<cQD!JKt`tg)(nxDGRO({7hy7Pr&s7-rI"
    b"WNB794@q*d5Jh78dO1RIpWZ)-Y}50=(SmG@I-v}WY*<~e}&yPT-b|YIGDpL1<?Cq7yr=%w0rG5i$SnRRr2JtW_HR~`ztT@%ps6"
    b"M4A<Gz>oD1(vv{3l%RPiHt|-X_?e*zk=r=P=!t|U8*o@N~a~0P~zsZ(+HZioue2goUp2O)rr>%94i4ck3qgFAb;s0-mUJ{sfBE"
    b"e_+A4Q~)oL04O1|G_4J}M&(Kw&<C=m3Ob;tN-|H%$z+xC)THHTV`)5H|=$5;->QW*>E!bM;NnD-Mm8aF23n1>yvW{D_(??d+Uj"
    b"Rq?o6xk5szHrHb#zLza+h}F+8TB4oX+SJ1YH&iSmYAc8}M!Dfh^0Kr1Hz8PiX7jS(-52+$_xpIf^ntwig-*3K0?-ej;)$W3RL`"
    b"4P3^^Y(3_()#CUU8=d7Lh4F5^iz0lj_+@~znTj7M0DoZM4b8n6+JuowG9r&g+X9IvT0VTVsEbsKZ5(x=k@h~J?xF&itns8!%qB"
    b"@vBeWttA6bzU(QNeRk~U)nZ1{w^CDWA1hQA<T8ep(r$NRtjnM0NPqFkwa}w%)zs&NPfmlZ>>ofyG)$q*^T#BfSOXf0lB$hxEY6"
    b"#K%aKl%4N^OF|2;en>(v2g6Qc%UCw&yJlt3<4aXa^mFH@p@Wk8P%cR9|UDA%ylK`d6*zX=g=a5f?6xQle`W7#IHWg-yZ64}*@?"
    b"vVC`zdpWT%=Bp5hx_=mTMm?=1lwujn<!GR9?8K4l(&R`)uiWr#F$4$#*aj@@xv{IN5x#TY0?tY;PuwkJ29<NIoT&BGK;M`u{rx"
    b"UdbyoIzNG!WMoH(NvB5h)$XDigL^=4>}lqzH{8B8ZXcB=xHyQ8(0^h0+psQ!r5kL{p(S6LVDBCue)*-j%J+8=brkw-ux^ZWmUC"
    b"?D1J^~#7NXsjL`6~F_xB)a{@y|7viZIZ-zASwC%APeSBaBvDOnuB<*}LjTbuiz=*|vN4$d%-0*Uq`F)3ywESZw2Y#B9?O+2x@g"
    b"@`Tjtyb34aF4qfYeob|p(iq)dNh?fc5Z|ncLt`RapJ2Q&&%K@>+{fH2T-gu{v>nz6&Mu%5)(~-eIO=BlcbV!C{5N2Zrq#)jL)u"
    b"H>)`3$l){?{U;J}owqmH<h&J~0_>F^|a7R9xjui<+QH{@-0@6+jz_MU?)4I!U)TP*sz+Tcky}h*rxBdRtOx%oXeQtN#ysc^j(?"
    b"Q&PC_Qsmb6ZjYEY!QBUyYDj0jwS>QJo=&2s$%-Px_zdEGp9w5|ok@d{4Y%B#9}YTrK}iYt>YI5@O#DcFm8oi-j%>rufK`a6?>>"
    b"Y276ZrT!xX*|%+k<CC(~&f3e*G?MtMn6mxpHSr|Fbp|?5cc{H;(5v{lLLr%<uj{Nj`KBXfoD=J7k7F(EieHnxY+3dA@qCfVkmX"
    b"(&M`?P?+-+;9*0;Muc%XvT$pXX6j{F*sA1dmFHKc%==xq^aaYR7+G*PZqt^;IG;*=+%r9+{q(-e3f+WJ-Qud_{P5dr8PbKV)&w"
    b"SkhWeCz?w#U_{*t!-}JW<$&I-#ptI<Lu!71+CZ{-W9HA5vKNi3QR;g)#I}4GhDvS5H(20NXXS*b~%4}-0qi1mbO(5n4dBrwtQ!"
    b"Mt70L%0UcXVx2IW46UvW%L~7mhr9mKSOCrshh@`hoN~al<r4fcj^0g5X?LM#ZUAk?ilPf*`?Xev#BVl8yO#PRlvpl<`2SW(==C"
    b"B_`v5;4ArfE8Vd+ZQLU}M*Cv)l=@2lVA>SZRp1-&Mx&UXA|KJD*oJ%cI-tXeTQVeEHdq?1AjA8CcQny#NV`bkTG9+gxHtk-w*_"
    b"q<Yz@&nF4sE~vwUackZ9eU7kLfGYExHo7Gat1Ehon+WU{P47M1E&m^ulyD~i>TU}MS{%6GJ6*Q)&wTLAfJ*Y?56gIMA)N2Tm35"
    b"vX90rBbIQ*zA>Y_h<mScW88LG7G&iq~5*bUD5{Ht9>J;&Sfs9IP>ISJsllp?csP@C-P1i(7T8L!4hD|u3tT$1+3CI_Z&BZOj#8"
    b"-^S5xxaHCCc!p7&~naj@b+d37E((VFbRMbhHL8^1m%~?N2J&5FMw||(PYQ+vY%yhzS^M9aobloArrf+fIZ+L1mrs{T^A;iO9bV"
    b"qEa@!TASREu?EIr!;~(;A@yj1g`_9D1aIAdk#9}X@VEf$osf&-98B@i*mt#NT7$KELltj&fE1uEI<cwkFJNKcce9vzrq+HTeJ?"
    b"#1!%H_7PNzxAWnzHD-_<o6C-xOF}qDGZxR)0dA3L39wZiTaW!vG1z(ZPac6x>JaW`i~NjFw8nYI9#|Ya_~crrNqrbj`a|W0DN-"
    b"@R~c>Z$=ymkfiHzgGpn*g8@)@$y=Zr`{CYGdV{)4)i!KVL4&=<Qv^<VQ&L@p9a2Zd+*JkCsSlaNv<X{_9aSm{NagInQIq{Iwkd"
    b"V{79++Zzw{4JQk-9U?>)`@4k>mkpG%mES#Evaj_VzcD|~uv3)jxcEJo|@p@{CVmVa@icc6>P+PqKH>OoucQ@)2Uqrnn*N+AO|N"
    b"7bUo++(wUU#7RIq12nB1$_33vNkxsz4W$#<dWdIK9=O}WYi!>SB>yy(MIQU#iy!k#qlVng6YR*is-2WM|460tRTFGy=HJnm!PX"
    b"26YnfuG($Gt6Z_uL&D@l4tMdxYxkjYci6ptUH5xm%;VVV)61f<%agWj5H~KvXOas-@t3KLxg7(`fbjQaRCY#FSgsZF1fNG_rge"
    b"_Ng^KuHtG^|Hs@{O)JHez9!(N}M%qwYyds+8VRm+%rklPWCM%A7etu@y?NJ8R=?)xE7geW7%BWI)tn@(&kIU=B7TBXq|c8S35O"
    b"*n9fx&AM_G86PXt-$rn6w}|aq0S8W5o{<BD1wp`$)UoFRlu$gOBQ8qgu%kbi-0=xW%)6`W@U3W^bV%XF*|`W&Pay_-&Y86rutE"
    b"Jl_OdhK&)qu28U8#2$_sMf`Z>}bGm+zJ>tCeUJ1glBiqg5d)jgD~kqUojXSlabAc*ML^1XBd%iKQ|W#+w4>&<`MS*~~U+@H^(C"
    b"=p{C`xCNX5i->ut_#z!J@yifPN|tgWYu95hSFdY6vcA*?9TeWx%jUllK)jhPXat>@6`tj+xNS+v6-__{4~@Y+1|JB#<JzlgmIT"
    b"5aTlWg22Or6q-{;|<L;W%pUW`vPkNQ}O7&o#LR;kVlYf~8?d(Tyn|i?vTfJs+H>-9t5XS9^4LpDSo4QHR;cZk>vguyJK|V51Dv"
    b"G}(c_6oGF=P)HU+&+gn_GA}Q=Z)E=9rJZ;@Z|AOK(EIJ>ziqA^s**JUG^wTyY&${yQS+JNf9FJp4N^ga|D`aZHgA9qw{^eI(0X"
    b"Acsno`K(ipUm!T9Fc=CA%T_bZr;_#>pT?5$G4g0NXNzuTB7?JE{I?~q?#az4&+%=zFM<`(!dB(*@@}2JzzHW|y6aXjfgjmN@Kj"
    b"afwk_pGb4tJ_@F!TzBqh)pE_qVIdh#_dNdamxjU^rY??@qF?wl5Xkj0iEHbq;$Z45~ouQlN+vEd&G+^)}p)l7D8G_Ha&pIokL("
    b">GAiAlH%$PD671(yBD-U$Z<+_yHw>PFQ)Cr^pubnh*&a3EsOwJTZ?~JSV!c6EIRR)%hv6iEpI<O^VNzAkkqw@t99+#e`IAxMdQ"
    b"(qhi+_L7dpG<thjHyKg8yzH8!~6dRh*WX{<Se1~soMvN&}S@D9k@)CeWipKpTyUCV)CX&}n{a`4a>z{@b3F|tJi79uIe}8Q`C|"
    b"%_^z3w16^f9vN%=4WV-)I_RNfRZS@kv~Kcwx(vg-Q%7BVCg1ZJJ`s%O@d9TA4TGMHb8qzHiCb#4tCh4fj;>Tv0u)rJI4xGCg=J"
    b"=kh=8QWF~B7F>20jF0Kx&`tw=m6BpqSi~18H2Hli5KdUi@jsZv+9=|z)gchhX0TOnNBvzaBS;Z?yWQMRm23R5++jk$ImuGS6;i"
    b"7(@l+8En!|4+g1((rd__5?<TH4CY;Ok|-e9_s-D@A3481#LuNdw-|4K1+a7q~h-*<jzE7iRP>s>atPk{5B@b6(0y^|6flo%Kk7"
    b"NX-PC^FuDN_GC{stah60?W?+F17J{M%>-(MzIjRQblLjv8MjjK@7}Gmc(k+@q~&XQrL4#)$=>hle+DBlp_6l%%O3L3Bg!7CsK}"
    b"9!?O5aXru0_WI0*I9KBBgP-P)ojAGn1mSQQmpBXE{lSRR)<7n$2Z^2v|!el&U3Lsjmqb=0~&<S4U#XGrbwzfDCr#i8yjG7B;#k"
    b"jSXFwcPlc+ejY?mdbhDbuK<p;5oD%FsUAaiK`Z#3Bz*IiV_wm<>59je^LDQ<9baV=L|y$E`Kj#O8NtnuSQ^UOd`8`&ZgD9Lc)~"
    b"<eCs!Em0H(`}k*-n8YOEfXVRes^<+BO!Umq|7(j>6`EE;#uPA5vIEL=L3}?Ku)&jp?e9X*J#l9w*~*X|H>h#C>XH(Q5$$i=@H7"
    b"d08F&9lYVKP#cG)UF@ha{jQqE|9zW;WEelAUg?1p67>h3XgHS?ZynEMaj7HyO!NwN_3LK4c3!Ni^xpI>>r2eNuve9PmN6v;?6k"
    b"to~`r9Ms+6Cy4tZTB)aJMZ8<M8L<~9?)w4i_CnGOO|vM;wc>PND9MtqY0(DVf8vnmc8wM4ZltK?sSfP{!5`^xTuUQR>yaUFtg{"
    b"!Fx5oC8xcdp06DLTV#B{4a0)@9jm=(iBORlXxrAE&_x8KN5LO8gdM3aiUx%;K>hyU3fG(tQDKZ>aI5;$GzvfKPcRmC95S!;^MA"
    b"P~0o-(2$mtqo7E<UCK^2I=m_rwVVAE=vjBs>0W6M!lL9Ox}^F>&k?FSR|R*d3D$Q+dH$X0b+$sF%GLrmQZ(!jK?QxIKl?wOuEi"
    b"&V*&_yOrja=EtTsybeK<;)DFfrOXL<M<y6Do6ipo$R?}p@@~qD4`5{C`zH>|2(=a^q=&@43JVNY;Kq4>_CQZFULCR{idyme2RJ"
    b"M!JFqk~rVkuU86}V!%^9-M&g%q9Op&L7U#2xY2Oco{*LO`T>zAzY3`28}x5`$R6t@)FZl0yXTgu2|lCfcRR*`Fu#NjfPx4#Q@L"
    b"@tlr^1cDawa8jNMu+dIYsKm-VON&kxa2Ft>aeuua028}2SjiksoPuWmOe!GAVq<3>^Z_TtE=X~bikg=mfIqb6>``|%;)~VhR>b"
    b"U$8-c%!=^6AjB*Q$>n6K8jd2W-YwxO_%v6>ks35Ft8Mx1@)W6ujH<ey>$El*G`}9AD7*S5QVdDD}Lh8w!6lp(mJPA_&UN1JqV8"
    b"PHoy(@b6yUtsti!aMWI~Z80F-L5}gi59r>KD;w9qQtOgU7G|Somqyjj5544YmyB+M*L?8-qU$X153gL|ykRiw%XB;~AbAm+J%H"
    b"P_!)t*lAi(+--2irKGy;o`a6AVRaHti6-xyvq@wwKRQdq(YTh(H-U#>)nB9&^_;^Y+9jV!o9})5OBW<U!S-mOS?2LdGh`BtglN"
    b"U9(t5WU23^_`!@Uq0Oz)4o$Yiu!8o;68Oa_rBlGawfA0QlL^&P}p#F01?vwqSLnY4`&g1c(T?ln-Xxst)>&q-elwfL(a;-3A*R"
    b"S$E`bNqzF^OLf<A@m^7iif?B(Cyd^(Pv%j_gq{NKIKLNRPoDM0QT6Xc*x~ReLrrQaG(sf(aSo#235@+6d%vlRD%l<L^8Mj%tu-"
    b"t*wE38CuyUzFa6U=(zrq`7=B(l)*hzNisp$0**?`U10eb@3grQnSkun`NW)fll$?kV8wy6+3U$;=#F662F}V{toubFj621tr!C"
    b"#hiquxJ@Ec4h)$7#;9+d|R<dXk?38f_#Ch#KE(e7q%dQq&FHs-U<v<jvmA#m^cn<1Dh`$2<U}y(IsNKZ-SfJ#pjiZ~$wxx||yn"
    b"LQdW~W4~u9@#BEPaRVlN#`cQswUv@Yy-`|<<umX@q$pig;2Y}++y(~r*Qh(mnx17%Y@0#@vF~r{X&y1y2jg-1spMG;HM+0#dpt"
    b"~d)?DONeQ)(ul8R{p_=lARrhaTI3Rg{Pq1o>>OS$+8mWio+U0Oz6SShW<4O6N6qwwhTR_w4lvy$?H{7`QlZuL8i7E7BeY44Np+"
    b"O1j-P#hpS)CAgDT3<1OU)8hCG`ypjjUi4K`wOn~Oo9NIAf(PQvrCw&_dmQwtB0r1ps(VHDDPKs9`-E0G(UVwUjx{BR98laX=Hp"
    b"A8?1)5rk`TeB1c9o<we6#`&Nw@T6l=ADZ_@V084HuuLAhdU&B#8SONF1_;Qe0-$g5JavYUs+g)%@y;&>+QaFiYE>g~MR*ppw@R"
    b"`bl{3x@>-_Cw18sawN3{@(q#7LnRuj<~xf9;8M8c*UW5$-rYCFA%~nDgpB3XZkG4bO08ZCkTqXjS)|D@DqZ{Uz+Q12nF1GdM*Y"
    b"4}@8F+P#p^>`5HDiAIf4IDQNLR2KmUQX+gOr9qFpB>J=tF=WwF*tc^Sh+Da}YiSS$ph~Pege(EI;gA@5&2%ekeiCy*4jZ%|$z0"
    b"-@et{lYSg)pjsW}NF8H?@n(WNXEWLyLqQ7oDA-d2bFsix9zSq&$5lfI>R)gYtffJi<5>lOZ9m3-D=%z@DxZm$0f-mCSOUtwJ*H"
    b";{xgR|CnQz_<WEO11I#$H%xL6u~>;zmChZBWEpt9{-<I-ic&%42gGJb$iCdJZ=Uhn->=$l9<)Ybf-VsI)v@kBBpD~v~v%5_zn2"
    b"*Re9!5OYF<p5dqe@Z{msmW+LeP*D_N%U&%k!0JH5qhrmnUdX-pvk){xEIE5ASeJq!o>}(@UVtXnSOp}b>R;KWP0%s~lb1W%lgl"
    b"gV?1ynyjw8`JQ^ZvyF(=~gpv?ga_k&B9`+tqQnP5>`WCfg^wbD?QZ%?wZ9;%kwK+`yD*I{yt6`ySK^Yv+hSTBfEc0&D2(jL`Ti"
    b"9?D~OaC2atP2MPD+@$WlpUwpx-L)s@H4kg4Wn_o;dEWA^R@Lm$TFo)L_gr{Z;sLZ_GpA}pY=TUUr_{TW8D97@uV-XBVymR@U+D"
    b"G0oiPNBs?ClLW=rGkf1T{XMKYRi-7S>@!7ipnLdY0@M-UWMjV$c%E$cV*l)l3z_YBIHBO&IZk`{I4AiGIS5*VD0hC_eEPiz$XO"
    b"F3#Lh{5*T#|;?-d<`OhH}88ytoQhOI;v=7Hs0m`CaYbu1S3p2Zjj0-2f(J+-|#0I5e>^(o8yO}CaK~w^rZ~F6zqzm2yEXMMiTn"
    b"nHj{TuCxolCIFpg6-4g7b6q&mj-`n|(hW-!Al~azK`zlrKX+mC3ZTXA}GH;-b@spgB8s-d)Yj4L1H;bvbcjy4iGJ=k<kA{iBSM"
    b"4iVVc=kX!~9p;T9bnI`FBg2<=6)%v7iwkV@#<Fzd#^`K#RXF362-*ZZjuuGW)456_A>x!y*sc%n);*B2R4_-7a4IG;nq>da-+b"
    b"#@kCGYQ3DQxRt>7jfmbLehKi*g=>^qyV9t0>9KQoWj=w6ut0kPr}w=#e7@UE`X1ueqK^H=nY}ZN|DNJEYI!MgP89SyMY(t-^&x"
    b"nRf2)oKy0CjV7koQ=he3&x$%~(MY-S2)^wQHtQHmCG)Sofj5w=a_;IGs{dbq1h?hr_<-LP#>XzwQrpnL9N<{--?DQ-zBw%m067"
    b"!O+Sv{DlYJq7Yv8XM8elP~0IO7hNr%y`9Xln^UVj5%T0t};)y@@Z1bU1>9@A0Aex?`+K1`~4vIQ1;fpT!O_&_9@!)4OLBm#qq5"
    b"y{l_igGGO*inC3z(`?%|ZZfw=xD?gz~7?SOTDcuT1MVjHDBFwaSq7I>U*hBkUV;*q{)<gqB0Y_qiQ=GIOfCnAm`>$VpQ)$J{jv"
    b"qHwBM<A#>(_+9Y(pZ-#;NHc#pQP95!{Hi30rG99<#^d{cCXv3ycD2gYJn89{GK+sc5VTOF?zxr9Xed>O0QfT8`v*$kLMp4Ggy~"
    b"=-WH`+q)+S`qtUPsvmF`c?tIPx&HM|y)nlZTj4JW8tnnUx87;9W6fC%1qIEW)NAxRY~J;Z+FF7m+xNt8?u8OD6Q-4CythQynzX"
    b";dXqJ#iwRnCqQ4j~dUEj$yPS~Gw*+P$ng)!6)P}bSsF)9<1L09%ddlZDB2+*cKR|JR-H*(6aV6f*bv1(|gap4sZ_uy2P#NE(Hc"
    b"e!|1RjTQIN2hItQZp2{eZ>~gzCGg|{8REyd*gS~&zlFCT69W3rCmGt91ersR7QP|nPFz!;k(Yv!23#+Hd!xRD^Jl;d_!*pTF@W"
    b"}#h2yXc72Vfqj@p}F^NCY;VJQr4or<%q^mSQ8zjsQ@)(D~F#Ep@2cs}BmEg$)Y+9=Tm5)&;i_bC?EEP1a)H!_Fv*Jq%;NUgRlw"
    b"5C%Kw5twMxzMd<B&XCmS@#-m^O}G1zj^1Tyf+uuWi5RyR9A5@f3iT=)&TI1W39{=`ibHk-3hyvrv=LlW#IIusysKd)>os<-0%?"
    b"k30`7p!5#>woGGHQr>;06syZ}XEG(F*NydP5=USX(+ItM7=BM?rU4Ce;0PDd#QvUKIaIG91njGYM{M*>urUhXQbfN`mEK6txlD"
    b"@(?CSp-BF%wfRb3dc6V-<N`$t=rXtm$NlQy6s%=fE7cRj^1<Ys5_o|gKW1*w%5Q7Gro#Q&YL9IrFhpGw|2(ee8Wze`9f#bvOF0"
    b"YI8>61);-<ub{<>f;GulK}@7!9TkH&>U}a5uz;3CGo{B+)QB9!_;t<n*v30G<UJL@#)bK6WGz}??&NguKK0!iZ;Ub&j##gsB;@"
    b"}VK79+)Ww%7JIVmd|3)-p7r2x<PZ^osT5}-}soJ+GMWX=T&by@ZJEF;-S6nYZ&sdQ788-5<2Js=E<DDt;@w)~}e<oGK@&o{)nm"
    b"U^7{bDGw<*cbu1TmcvAGcyELjA!n?_;_W&<xmfayS=vccmP&s(I8Px*m)ML+{bOYcU<fd#5)33W1qyAR{2rk!NuvLz6PdBBW8m"
    b"kb~aQGwk=Q{;8w#ihRG`q~iJ{^if&{>lhWHHDG$Jf4T3kPNZ~KHfR{}sWj|j%)m@m*Ef>TldVFfBqYKg{3DB|2+x-oTrRDeNy9"
    b"ITtS;8Uj+tQkva}tOB4B9veL+G)@1xv{EaPWA2u0zKHfS*+xutp>MgED6i<ii0zYGqLPQ;`BN`s#;b;}1&ChWcTh+bph*8H}Ev"
    b"I*eNXT@BgwKmn+hc%Vc!S2n0XrGx+#4q5mZ8hvA*~?wsf7W+Kku&>2S@E6F+oV%3pv$*&yrX@~6vJztX(c9><@E%n8wxFvixoI"
    b";$Abj5d5xdoB^sP!_yVIdB4@$dOCKJmNb!=g-zA`l=U(AlU@gd;j7;U2y?<uGGgp0Z0#`3i^O7k~FbVM8{<libnU-ejR}f>cy="
    b"&5ZG9j+T&60%8;?!`SN0p4*gZC8cXTGsD^+<wBiF3W>{G0;DY*pT|cNdRH3geY256pwm?nPcZhY4S&rcFok_UEj#+%O48WeO1R"
    b"w6F@|Sz+c9>1_FT-$9d|?%i4tm$G$mMs-IV$Eq$f)0RoAqmaxyAGUF8V^>laOyl+agI6-YtD9$c4U!CD0#Ja8^gZi<kk9;`@Ei"
    b"JS#Kd<UJ3x8HGj+O)RbuPyq(Q|wCrDL_4mkVkuKxi)0x#PLn`DPbhx8@;3XKjJkvcjdGauyfbq2o}npY|IX9>Dj{#!K;mc*7WJ"
    b"*m(T-#2d5^e#N>2<&VOn&l-)0g)TOS-VtGFpo{n&)>p+e>H?n4}N7+saHm|^!@Tt7hp&HVRIt+^=fRlr&^n|8mhVS|E^JO<8++"
    b"!iJ6!^kZZ-dZEjdLaZ3d+DwA#~;h2jQTT53uNEsDo5e%vzOswbk7H!$Yi{Z$m7ZbMOPFj&dRhJ+0*CND3Y2hR5BPInN#*sN{3g"
    b"F!;Bbd{0irj&w*CUDWzpmR*C&Ffa#o^M50}O_p3~0Ko5S&c%FRB8vx`Rsvv)OjEMOj${So2VTn#Jd+w=}BRQ5;I$L6kiw2=Z`8"
    b"Fb$uHs&%W9GA%A&gP*7xu9{=ut6{JIy^jfrW;Z4@#sIO}$Q8!h3SVJ@wU$2MnLCC_(0JC%j#U>x<s8=IwvO3$Vo&@mp+GQEN=|"
    b"wEqP7x;S59#rAS3s*EdGESgYoGAXMAUZ=+EaWZ0)(th8n4BEf4tnWOrn=&2{xemajl74`Ss*PO!Qat^S7NxpH(HFxXk{`z%*s8"
    b"Po>fWq6iBuN<}(asDX&4L3<wz)JRD0$VUS3W|H5fvJXs<+1mkyK&1P`?LeV+ATElbtO8$A|R^EEGR&b5nRd||7wAER@F})dEbr"
    b"|RsPI|+K1D=BG->pf-x?Ipx+m!6`WY__NH?@jqpsh?9C&raY=cy!X(LaA<XOveM=l&<N91toebC##_Ap36t=MtUZR$Ba<;XWri"
    b"A9O$Io8491h1RXP)f@!-aU~9s5VkGSYkkoBG+o>9}k564G=K$|1_>b==1JBD{)<IC^YqP`;$AxJkpi$+gN7Kqr5vMyB*tRF9SG"
    b"N2h}j+}tNgEy_dmsh$mau13k#T1?`CEK2)<YzzQob1wW7*R$9_hu`Ck`%iCn9HW4@5%LBo#t*~W(h41-=!(s7zHgO3-Q2i@S80"
    b"tQqs?%`8&iTgirW4kC2e4v7^^boP}b3W1rv$XVXn3n`GzK$p<B+tl5(5yFl*Yfm8OgIZE#J^#&e}N>X5f#4?RUQ7y2#`B`1vEz"
    b"@Y8g(`$>k!Vg==)~}{MCL$NPlQPGU(8pQvB4p>uAr@M1O^tX{n6b^ONSwZDebXMFkpRq#pR((njMZpt&;~om%OY3K%rI7t3R%Q"
    b"7+7HE&^cf!c@(0=`7}+9)e`idjWjpEXM<hfn^qo4XiLP=#E%U(d%mH`O%)iUso0vV9{l$UiY;%>GCErD~ErJV@mkAOEHuM4Pxj"
    b"k)5MSfQ<*_~gFB2N^LbD|qGF;Bu0Bp{FlCalf@8i|S8#UHZP?8A|*ykG>D;s{$ul@kXHGcPj9eokm3?k}Y7$enl~eN|lU^*DC{"
    b")*_hZ+@g278Nes`h5e^!g_G6vmujXJ*!wF{!X3rrnMqdg{hgDOY&}L22SU!3P`g67D9Os0vEAL$U^a);Y|%-(MHs4?4{CFUUI*"
    b"ZSVuS0u#`%5ja4V^xuL798LoRxA^u%oX57j?dbB4ec=+BI%Rw{lq8Y;v=Cb|DTzalgf@qG`sX>-e2QRmb8Ww4_ZSYq5`plOfy|"
    b"H21V;LhH-c)m_+inoLcwJ(i|F5~;@Ari<9W$^CfOvRi-J7ul^8m&_f2SpJ`V2bNKTD4PWhNFhBD)@Ia-L;g^YBjzN!P7cfqub1"
    b"aEDf6+*?KP}>orB|7G~h2;<h*_keW-%u8$tlkfMxF&zqkEVZ%IBrPAzB_z@F+OKJmsz}zF$46D1>*Be-BDsIHxUPN=sd+`=9mj"
    b"Q|O-8)X1`lI++!^^3FtSE`7jMRL3GJ-wI>ri?@N(&nIAWoB@CbgZjzt|go@Nn!~uE*>)jV&m)yYw(nkMghgL?hS?4&`OyyEYCX"
    b"-{cvf1{{K(g8+a9=nbn=;JDN!4|C?HvmtKugSUxVTvoHCUy6_N6NK~{t6xjD6Vg#W*C#1fKB*`-uq;?|4t+NYEhZ!u=~T%!w7t"
    b"!`@vj)r-=zuMvKIW@l9sm~mpuO57Uk&D+a9&oCCV6vZh%eKyr7mv@?vET{DS4!hd*VrjAGqTS47w~VJ$vPMksQJrD!Cs6^l*Ko"
    b"$F`ekGcI0_ocb<Up5x3hRqn=AbL~=tHv-(BvdGf5+7yxHMx!NvIbjN%POvzjs~UHyYT7(PMme&FP^AzYGsf<6*@U?Wf<R_Z5Ua"
    b"jMPz1}r!v&U-MV69QT6F+H-xWPgm?s>I!li<@Bp;6&wSgT*{z~oZj=1+o4rjkmezPhWs5mj(+f8ShjZMUqMFPDzHzEk!|QtXb5"
    b"g5;A`&6`KS}AW-X1?z%BJrMfux`h)KHW~Dz?Z-C+i|(ACYvsPJ+C1K;GjJCr&4^ec4VLzie4=vswN!I9Ssy?PH%}>4K5!)Kew4"
    b"Qay~A?gaRE(^Cxy^QB-A)jiz(5lZixN16D<#az8iPIrb9%Ldz+!GyAvH#w{367JlUOU3AYV4vCJNp2J6D!T_(nVH9Kg(_<;r{}"
    b"v#JV^#HR#P%72Q0V#?FIDqU@Q+rS}PD|ve%q#IO}Gwm}Sd4A=aMfcTBEETz*_rd>)pWF~U^R0CF0HxWX*jNl}LZ|4&*G*Mw?f&"
    b"%`mZ6@j34?U=Xs?sactx;BSy<!Pal&)#m7u`WhXu!bcG^<+82HCdvFt<a!|2U(#tT$V9Yw!0NenW1YYcN*O-K2yW(<0|>PG~8d"
    b"(rjQiOl>&c)$#D1$E@QHkkE~86i$)c?T6)fF;tr3PUx5Z71<4>(Ey0DGDclu@d(`lsC5Y%RFJ5A5Y@OTOI3LE^O>xjh-OVwT)_"
    b"q_`*$_`e8s<2<1bW!cA1^r);J|Hlc5AT0XWVesvR44)Y!=cbShL}1hO!pgT)!SpfSR6GaqS>$gS#ZOc{_q{YXF7F`pm$LW`$s*"
    b"JJk3aF7+&WlB<6vq+WkS;Q*--;;z`O9J+>(W|M_Dx@Zm(s;B6QWdGS(P67$r%HvlpQksNPd1>Tx2GX+)crs@mrop|yTcwZ2z^G"
    b"Mqz$dG77A+Bq*;s1`e|7_^;miSdtRA02aW&MH0ry>wp(DM=mHuYT-89zw+fN&7ldN329qkkf+)tz=f8o^Pq!un3tpM=_We~}lq"
    b"ODD|VbW40ZU`MJ7}K`*Zz^3zTq-4_3lewHBvGUGWMFhXqhQ_(HI0HIg5oU#V@79dqenZ!^-mSXYdM)J9E58Zs_{eFYsZ8<hNe+"
    b"d?aj$8DDGsi_c=oLJLS&Sjv`&;_ej@j9bI)&;3zUZQc~)ZUPw=>j^+H~%<@f|#6y_}S)ZA-3<v_fC#N}|zOA|?;~rj%jjVwlZ="
    b"id5tEplvIUJJ8mVv{v1g}YKY$ydlxu?$QY1yc=TW+ypx2$E6kC#zH`my5N!!?+iU;%v>w{7Y(NWWY-GFdD%E>!)K=w~~Ux7BUD"
    b"8Yml&cNC)<6ZQ!O(H_Y;a<xgOF8QS;UB2q;yKbM*Bl|#jm?uhN+DeDZoO`Msf}bX^Mu1Bb1!zZjMQt&7B#crU_2?mes#Nr*1>0"
    b"CKVcC~93B_~K1{hKhj^^q#rV@dv<|KS~SrlMFe~>KpUguS`TtG`Riw{HxJZ_<SHFY?%^%AEKk3j#xl=9uv)Rihga$9Xl7d%m?R"
    b"WW9~qs0dTttd(+Xxv+n9B+f4T<2@1LCRpGkPZQ9VH;E!HQ=3X(Ny%F<(_s@B3hx?l2%)PfuEeDfjU(YOacEzy&_@QPA99n9dZh"
    b"R2y<hXZH2Z4hxqxIuYn^tY5fW*Qes_`3<iCDYlx_!A;{um$xtwDLy$KZ-0>F~e-X`u0jMORhA(^SN2QyZ=ZQa;8K|n<RPQF3Ij"
    b"8iarMF`>QvPjGC5SJ~c(#sXY!uh<{x^!ofm;lT_qKCGyi7>8=P*ICe)pvGiUSGlsU&K_@uKfxKb5mW5xk}v=eX?H+$M8L5p%|q"
    b"I!Nk@X7%5T48P{P;jTRG8b^#^;6y~nPwG>3^fKtnO*4awGlEZItvGS+?Nylmwo>5Vp`^dWm#!%Rg8lTyFGQ7*G5(dBev<<c*8Q"
    b"VQq}<*MVzVVtr*QEKG*(AgDmn^PC_J<wkA>{g<AXvIL18o$V_&>^;0NZ0J5|6{2-(^Awo<8vU);|E%X(8$0yj~O|6VeUXD=LbM"
    b"mmNfjxfG>6T!w%W62p)uAOwp*V)qDAfwXO>B+*yYmhlbdB*Mcwivr8JzP0^X$DJUc8H#;1sPqTu^%i$JfMPo?lKy`51ygV*b3k"
    b"I*M8_LKriBs@8^m$N=!?Yp4&ArmS88Av~Aq$d!~>TgIArTm{bG9H@Z}=vg<4viJmASZu2gbxgD5Q(mb~qO3V6(GP0xCqS>8&yX"
    b"K3J|H~N&DaiDhRJC9;CzcFWKhDyba0k!K2q$4xi&J2Z-a3?xO7u#ZL<Vq#wmC?~&t|Awnc*Jwr538-NpIcs`iEZ3O-V?R5R6va"
    b"MtJ+fw)^IZsrJ8&sTvrYxRr~FWbEidd8lO}hU{yuoP!Drt*LnmdG_nLJyn>mhjI;e2J;SjL5-#W{r<m8ppPd!jr#7EC|oLNia2"
    b"uCKUmA&!}J}dL7@%C@c{32lBf;6J)j$WewzNQ)vPLJ#Jn5sh$7;YC(Z37_sYLLGW(gFkxx6^)2b`hmStRa1jEjecQ%5Ff+-X47"
    b"7ZGV7;L{(U2WBi^E_jMf{6eyH6+}vR!|hqa?hPgfjdqSOgi%4I4r@MV}r_2@{shBf0cvG4?fC$hKXM}N}IfwS_JH`Hd)Te(z^|"
    b"*4NT4)i93@yJx-ZL_85lUZpydU9o_W|UO9u5C#BP=#G{)p=FUoP+%xCh%9Qr+_f`~dG7CB`iN&vYj%!*m7?gW_@i3~w1B{1upe"
    b"S>bxAu^R@lFF~`CHvp22a(!x|;GXC&;<X6>fx#dm~?i?b&YrY)d239Fe9yQaifTbAwl5u`v<}-EO|@v7ILU0VPPczu9VTIYAhP"
    b"+Rp^=IVbQdngb2fPsx0Zdt?bZBy-t>JI2XTG!mk~`bUr0*)*?EQf)xRr)l`&IFO9#sja7e=!OtHmWSiEanV^@lb;!qY_gtoCAX"
    b"<ajy?2*Hqa_N0z2TM*hG5_r>~OuUPHEQ<6e$;p-E79$2lYt6Dqr0O5TPyYapAa;9UG``*MEK(06y3U^aXX<;jAm9GG@<!PQWiU"
    b"m?u@71TBt0MEr1I6`FcojsgeiQ>{wn$bJQHa+;v+FxS|7fn|6!tO$zYCn(SkpjHugFF%`-w6FI&}XM?WzGH<Kx%bmsCVsut2GN"
    b"33p82c6oWaEwzOam_2(U})ThWv<@(1~0;M%9R?TM=NMNpWC`no$z9wH-TxQ-8%XFcr))VU}ZyorBIOsC$A)s?7&`9lS5=fGy6F"
    b"4WLqVy~ZB}U2LAY9wP1b@}Gk!byOV$J~SpQ*U*F|kzJjvJ_E^*!^!-L~lKd|9A+&slYe2gOfk-@XpUdSe7J1{{_Tac17@@{~M@"
    b"Z(v%!R5cb0Yo25>;56{RYsR)k+|B-7rRg19GQq;haO0o9D>}<Fx7CL4$C*Mqz*GcFYuV~?G_0;Bpb{r~WGq<9&Bz1d7Sj>5J%m"
    b"!?05Jj6`f;C0^H!N@J%a|G{-^>7&x!Cw+95O(k@2JJV$FEUFVp2&kE~tu20~Aek|$r{_>M|PO4@XDhjW=4f4#+#MI^P}GNHZss"
    b"+|}=U@>+_Lx*KXWf(X1xDo<>dR$D9EBJr&*1h9cZbG^OTT`Ca7^Qk0KjG6|KQS;%%r<cUXtqW!KgU#(U3zO@>=wC;9M>6*1GOg"
    b"0y60OlTjPlEy}+(aXx<&S&ydYeImvx*LOqjhalTtDoMmow{yJrGUNPQ1gm|6$mCk^)GY?49tHU`)6Tgfzo%B6h+8#jdVr1yGBr"
    b"8<@GN=(0{7fRO65v=(U)CTEX=T(oQX4e8ZVX&)i&n^=e-oe@d;F{OM{=f=_iPXf8?1rSuMsT`xxaQLV!SoG1Mc{vvA5C(2w_lp"
    b"mw3$4T%wGbIpfDrZ(v{oOU#|(Gzj7E`&%0fo95ns;ZXA=?30HF+;}82IY*Fv>zr1HzX>;g1Q3Kw+YD40X1U0}A95=~!q#FLhPu"
    b"~J1*mU9zLa4pc<feVS`{@eMZ^j?u@&%5q;+Cr1TjJ7`F<=b>yjjjcRrIGBUwNc%xd!}FmH=aesmuh0!&H(;@xp~o>9U&V4F^_!"
    b"&kX$G>^c}Tz+@FbvD@cwG8pGr?<wX#F+%PPf~+1wF2`9c`KXLsAzy*iSQYepYPp%>bV8QovCJ6yCVGYBE0d%k7zFnU@i7I;MZK"
    b"7OSBixI?F^0yOWs_u97+J@*2unJts2dX!xrrx_{<KceMH}z<Uf%2KAfB<2wwEuqVEmv707`yPur_q4pZ-=x#N9ZlRrETZF&s3|"
    b"@k<B7M1Hb6y<9knc{d@<o0{Tdp+=`@q&{X0ulLIIm&@kKzffj4wV=+a(K+ts?IGSl_FXj{92C`UJ0=AoRP!JHg%CfWUD2$o1=b"
    b"GN-+hcM4rxONtc2{{5JKrTzKajYGXZ*juz=<T*83XMD%u>#uW3*$@?L{vDVoU#^9py1s0UNCXPkd;g0lI+4KjZ&TCl(f^JK8ud"
    b"G^V=Za}dPupb<qiwPO%_OmX2|wr9eGGbfYq#HOaIAO4#uSfckusG&RRfCsOTF)jDU3qEUIUIJ=15BJsXz7KZ_6i&sB2&mHx^HM"
    b"`P-9X9v2Cc3_y6_WVnn+2&t#CnnoZ;jU5;uN<&c?#%>Tj*u(Ab1>CK2ZXLav}xXQ28EL-U0HAjU}W{soN%|?{5@YGOouKU?X=J"
    b"62OBpvRm2k_(ni8;5ivMC+rL7=62utBX`F&5ff*h_ISr^yC?M}ko#qX>*#nR^uK4y8hU3;6c!N>9;9m0Oz+FS!hYq34zReZXFQ"
    b"Qu|Xi)P{{+cy~4`{IzK6*uFs2z<Zm~oX&JJTx=n+<w<OFl=nUzjPUt;M#HI;rtS$@LmtMPvA$Zq4fH(fxk*2C;TP=_reZ<}*1a"
    b"-j*6s+DKh#mN2^^WGJV(`VO9h7NY>y+qC2^%fQ>=K72XFRJJ{RPic{k$fQNmJFZe?TM4X%8RXR^tyQiXC8sO*ba#Sk<N|MsfwB"
    b"u6^|^6bf;c*qGgaH(V34U9N%XOtO8fBK1GigCg1w8_K1-m`<JTY4y`-uc{PJCR$XjmUIV=^+g4(h~1a3N8fIlZXM%zzwZJW1-J"
    b"YaWXM<UFmdb0k1kFog&BplZ$dDk7iz>G9HMynwcGwzH_drdR-v|8n&SqfTDsH?9m_&DjxQUL4TKRQc`+G&YY6rA-AN5kDzhGDt"
    b"6ZHY)Yq?fSSPp887%6_jV5QsI%h(kQE{==0PBHXp%)Lvfv8xRxBhs~2bxGh0A5hD-d@i(vy*GLU221cz}7rxjcPAtMrXBNMad}"
    b"*Yj@8VO<;0yk$W>QN_dRi0GIo?PT(B52NcT;K9DPZ@t2=6y0JHh4>4Ya8Sl1%Z|+n>EMU{5o+Bl~$YUF9Z~NOo00Z(@<KXtq*s"
    b"nKr-E{Jjf>H!i4&a<zS*%$u1JCe)_0;>=`+KjtT3sd0iGzPsvsdxrzm>bI|o5?DT&7I4=Hc3NjDw9*iL`o7CNw5`Z!f2lh-7*W"
    b"0KdT!;Yu4K(qXf3OHI%|VVCy$TkVSCc^Y%{4$%BK2GZuxIu)JwFRcz;JCPcmP5V|WQ<af#ZQ*i@HP2^Ahm^i1=%*<fOY`B}M<F"
    b"UQIm8vEV<ra*6snBbE4K#uajVuTA=KIh%@u@DV-W>d7E!BL3Wl+TV5<XVZSYf4AO(q#;1J(#9^A7+t#e#9fRPUjD`$5kP`mm+P"
    b"TwZw1-?CVtNBVk|CSGJDw(V;<+K!Ii5S}C=i4CSX-<UB$31(uEvh+q~PSi_Bvn~2@lcbo7<q4NkACi8BEQ5Fo##nAL08ufh}IC"
    b"$P#Hp&=(hnr+CYn!a>dM4kT21M6CSpnYC%Sdzo%XUJI3j<^;QsMrdwL`6ZjNz;u6V!OZ-el`*mVGeIWLe)wee`Ggk%|pQN?VRp"
    b"Ms*$vX$rHi2!_wvJcpi4U2?tTwoIY}8l3%00i$wwX#^P5@3_v(gb!|2eb<m%T$lSO7=#QZ#qrD<g7QG`3AoSXBX^mRzi=;04v4"
    b"K!?FJSw%Y^ugI!3O&7c~5pmW4a2?%trtsUV2c{IXlQ2D%WJ7iciC<8vpMarf3kZ=)Nx46r}5wY<vrDH+9<)>!LmzpW2x!h^D4@"
    b"uN|=3k-@hYi*}^riVO3p{y?Ngt#0B{r3A?EGv;;aqGRzo+Do#TpeNWljXyzkKT_@Rw<9#V>`Uf`gSisZ=X1ecK8w7jJ35ulyBu"
    b"GvBRv5OG{-pURIgk@dnV;g`#UBVwaY=`f@7hMY!zjbW3zZT>lHJKxcZ2Dc3bB<$E1~r)VGxbNhY^_fi2{1n(-mrU@hmg%-c*ru"
    b"JTDWc70`wCN0$jUx^;v5h))RIJ;R>e~!M`L0uuDg0caspAt<`tIt1j?Y&X7Ptp{vzp|F{ldn{kju=p*>&(0h_R{1k;TifXolRR"
    b"5n<~Lsqj4*Yc!)C4Jwvf_yjE&bTmxFzY&eNoyJ#Z07V*1^YIq;Zt8RdkJ<9{<dpi#>QIhmrpyzEwdo$TtS6(U`*u50pO?cC>$U"
    b";8KE%aU_xa4kTB#o1v7L#vgJEZystkL*<HH!hH^EE=iZBu-RAdMo%lE{=Zuy;wGM6MNEZrQp{&R^%oDolO?tRh;53lFuU$cZ_`"
    b"7*JgqzH)NdRHU+$>wo4SbDd4z7a-B0D4w);mc+DE)ybw1AB$H%*|66d=|8F&e!-HUfZ|6<f3`TP7e10$QY@${1MrT#~7@?r}1H"
    b"~9~roltkeQrN@fU4Dl+4N4le1~oQ@?U?A?!#-_dhHAUmFufJLE7K{%=I5lAHGwUvf;RC|rbEBnpWi<9-XAUVb4S4{yeNWM8ndY"
    b"!brc;OnvC;EozT<{n}MXSUsQ0msL7wDMk$2Vq@7!C4Az>Z;R<k+V<yAG?<@7r~=py#707@paj;0z|an`X_oVd6bm-`_i<j~4?k"
    b"(Ev(=rM#e}0#zv@SW}n+mf+Q9Yz85uQ=F1#_!1{E-g#w(?%VqwlIJnpLuz*9Yt@*yIu(SO@mCF{SP!_QK4WNAP$}F9O07EiJk9"
    b"REQWKBgUc3zlq{TTv;3Uje6VAmgU}ch|RU?iJps{Fl@6G5A`o|?}GWnxB^C&tB5;3R?_ns5F?Q$o&ddzi|i5^k^=#gEpwET4XQ"
    b"ZGK8n&MeZgx6sX+^%%`L$dVCcwiY{vsuuR^vkTuAWYW470rGF;exCRCyst_MT~mdk<{0l);t9kdaKVu?}XI=(=j#fO}^cT78uv"
    b"WW^tnI@^0EOKY@gOnRdDOyaj<8`Q9xApv;S!Bp){XvyPlTPd^E_X(?_v=VNaT^+JeVl9VRP*6pk}*v0_htWb!Sj&tm}hKFe39a"
    b"L=<$8*LjYIp|h5H*4wNZk#R;@PknkVO>}iWmoH{LU;}JwKMOHeaBEQGQu{pO%BBu+#r#?aX2r(=nuA9WT@*?TI=A`xQI8CBc>k"
    b"lqz|po;_!#{5Ip#SsIJMHGQYXFMFd$|Cs7M@wG&u>=M=v&TWxH@sV>TKzS=S(TkCgJ#22Zns2p|MS@wU-^np{7b9BUKy_I^Yl0"
    b"$>TF2tk=}EPK=tRER$#xyl$=Kq?hIWKUx$_l}38aZT*YUI24cLFVdF*SBf>3+<R4{M(Eon)49PAZb>XlDhe-i5wwCobJ;d`6u*"
    b"rTwz;n$4Y78TwP%jt#IfB3q*6F8{HKyEE0&hdYHUy=xl_bGmx>Im!nZq$CS_0$FKz#$h;sdy|{p;+B0Eh;L&DbR$O8CZCHkDs2"
    b"_^LVxGhYbc~j}U0FY(v<Dr2%?t(3d5wj)$fA=n+M)^WE6))@=V1ziTKMbfzW2I>vgU-meuCU{24Y25LY~{uOv%+W1>4JJr4)&)"
    b"j+{siXW@>$!0=6>d-t$D0|qIN6q|`^a;pxNW1^AGN2=PO}`_A|`#k2gMM$0i;;&fT%Prt%Bg4g{jP)hq%FM3*t@o+}Zy#%5;k)"
    b"tlwilZqbts-8qm(t6t6vX7l%;wBR8*Dg0K*sA0bJ8XS(j+(-4L>*)<P;N21z4zB!6qYO=v;!HSewqM0gz*DeW_cx?fqm&ukc<Z"
    b"m<Ey0&7sw&UdCV$VQiaR*@&>Eif2p5m0V>j>Zx{9&i)lY5yb4M(tf9gK5eipkv6{?-<k{uD;4-}$DE~HLaN-7S`6IP-N5KE+?T"
    b")C}b4Al?c6MT;BCiVMs=0}6MNxIJchh63IHcp`K90`@<5%~m^hmD9jDtH770ZH!n*t7L0Yi0mVM+78Q+Dfs{1D@x-Fl}tM--CP"
    b"&<v@Sscsqw`@9Pp?MNq{XFPa5%o_Nu^0`rhVO_ssjBO-VFpo0NuO)uoAwiOaYeZz(0WrJ$E6NvsJF7)?26ClP3q+T*C8|~KjDX"
    b"|<rXGj`M)a5LRUT05la>a$J{WBjbE;!}z+eAl`ea5Nx?hMu^xaey_-QtuQbT86xEse{jx@nvl@|K@fH{{qgHcKP_CLvz?A@|W9"
    b"D+$*E&{(pc0PuTMr@O@Ny-~iyehUeNtFg2!jj$GGO7Y|waXRfyv#F;|TGlAEPg>+P&|89b1Net(Xw5asJw&CG6>2U|0!EKIkhi"
    b"B^V=uKJ!p?-da6j0ynPEt{xE(1hE|cO)AmG5zAerMrpr7PFGI1=m)=9>;qw~M@+GMje%xbefO6RSs<xLDplQ==9mU_IIQ=ocrh"
    b"<66`van}`mbzM18!1W&4y5Odfi^7IOeRHKj_?Dxaj6gXJ)VY01|P^C08^uW(4R^tVoFkzYQqY>x{6^Zy(5(~`84DjZ$g{Cjo*K"
    b"ytly_$RD)tvfz$@bY@cfZtbK_q=?YZ=y|Pk)aE}Sv5MVbm2x}?#AuWC<qNS1W%6rPnJiF&vij5c3yzS2vzYY87tqwD02McDnGG"
    b"DdU&szI^3~HYCECK6^^jk1;&5><iU6vkB%Gk$=62sLS=<%{vzao?o!yD^e;~}NXI?o*7Z|Mj3{bzHa(h))DE;|Cl|EwutZib{`"
    b"rZ;mk`c|Q9_P@apyzMlSXMJ@!;qS!y(y~2e6#k?-@}<9TENq#E)Y+mp7^!?<VVR(tQSy#!1Z<09)rn5kfiz@zT(m9|TcM&BHrn"
    b"GY&09!uM@?$8){(UG`t)alaj2IWI1b1(XsGL+*3v;<>V*B5-cR1M<3~dFHZxZ|ji&^I?weP+cog{;*CH3^FGBv2JL)b5-OvJ9>"
    b"<q01#(X!wY*)+1Vtd3O@jJ5Rx-GYTQnYx7eeGN4EUU3tdkt7~kMBQ(&e4eflk06EBu1N-IGm4F{!_%NdB#mQphCj3)Z7pCS~0H"
    b"_R1KI&?#ZN8eF<~(wCeG!Q_V6;2@fzq5W4n+z18+Q3LCD{0C8qHuBae6AK!AJzkic)Fw%p8+b<j&bQH6L3IlS-i^J<7Enz%O=)"
    b"EEi&no~`);2lKZ-?z~bV)c3l3u>Q;te~*!}LSY-V5#!A!T)(`|g_V9|DJ#E#(*Dg`t;0ng&Lh@O7!Zm@kM>0$Vz^>cBnSDuKG@"
    b"=a}p64HiJl`g74*1dFID1Ho!lGdQ?56kAgO3Ck0DN?W5-en*O>F<$#t^v*IrLuOz>J+UWImVU+Ic*ta?G&=K-NR-|lz+kt89ff"
    b"QP3a}LCq7ul#{$3xLJ%I_qD(@V7fAF89XdkzpNBBlZXP$KLY)#&1e5hTBA`KeRsC2ii<@L*(37W-3aZnyODpuaKUneZV<M|hAq"
    b"F({2^hW1U!zr2ZfM&us_e?^ZpvZ>`ae_A$a9GfRQ{Daft0ZImwMO5k^D=jyr4+7zXXd{ttI5t~=Ol-`%CNLqT#KOljwgV{IKN}"
    b"jVD6Va1%iBK<)!5O$xpNh`3{Gl5AJCNS50Z{zYFFv;RlhKR4RC!H`HOIYdG}p-upgM%OqLL^RS!uU1n4puPoCyE04F3AKRiy-6"
    b"sRNBUn~COKrLH>b|#d<iGaSk_=iZ>MbQ0<*bT4T3caM{$N16GGKlYZ|?I?(JJ80T1hrx+sCbG0VXOZecrCMr-2}HX=`W5<jA?5"
    b"<vaTkb=WTtbQ;tgi-8K<?+7vQE>DI}qgkYcqLjHJ>`+2%74`;Ix5%P1T7A_hG}P=h;@$UOqFF1KBiRAp;IpJbHqEwG4jn^HP{Q"
    b"{+^!@6{v&y*MUe*0ILtC-I79--g%0WkY`c=t7M*yv9^jK|rT#mf%ZWdM~8|I?hCp|v1wq@~_{I99s)jvzyy~P;L1N-Q9e;nsTJ"
    b"49l<VtIq!crw4Ek$J8mDT&F#-X;+-W<-~airhJ4hf!kW!v?gIO8zNKX06qdj*fbh;n}LU7^oxWxgi0N_mgC{ydp>@vg3xO6bSc"
    b"xbW33r_mrEZ*N{441)FYtCEiQlN_Rx^O>!`~PKzhbu|Ey5FkZ=FWSWZ&ezV^EjTUYGyt_|ETwF`?*8_37y7aJWk+oc$sC3#hk7"
    b"X_`^-rj+wDY9<C*SoA5)CeN7be!2$CB;IRr+(qm{&X6O#HsD(p>RQ;I(y=KkMz}3QTfXi}>aEHGM4GIIvA!!%1urEY^@Ei3lPi"
    b"5h#404@3Qo#=fU{xb5^ChqD+g>MF5GDB)ggltt}#h@8c<SlP3hTtze*mdKc8$kv2sLJK2`fw_Ym;%COIK+xF2m6<=I@}yW9444"
    b"dnC9XD;NaVGx#H)%R*14;BMGKFnbz8edvN$wJ(Z=6hnC<vo{|xpre3yipAt+jUWe>BfVDY2c{Dl!5miJOD49C47i2Pcpvm6&ek"
    b"dJ9A-3_9dw1D*b;=JzJoGgtB%JtlPMC!oP!9u2JY@n1`N|c3r+*!M(C0M39Xp4`>i-|bpiaApH0$V_XwIEwY+%cy4?=@3lK)_z"
    b"9=E)U(XB+UJdeJD6&}fft8#edVxjmUGA_?P#83Jr0+*~-S3gB@KEeUaqL=BSPr>Gp(C_Z(IH;XlgM`<qyMd4FQiz<Ar!*x>|%D"
    b"b5|Eygpf$}xhq%FSh@Ycw9c|G&RLGC$r79X8Y8wb#rVClL?+_D&K_GxNr%_m?hN6mdq%5pkN>Eq$M;n>%sHF*-maPrJh)phtJB"
    b"VP4Ar3S*B}o*v}Un9c@DWN19%WP;65uw|BKow2eVvOjW*n4LAG#iv@t%x;hNGAgU@BsWnWP?1bK_OIAC;2@NEk7oReIqqdy^0b"
    b"G%QUa2cPv{vS0z0nxy?HK$7>lrqB=wlbad;Aj;5TXSTK4$Xjk7^*<jXxufeD#J$RUBlT*gi_ex-#Q&=F4u_n=Lq!DK*<@J&8!k"
    b"rq1<6;Nnaamaj^Zmx?X7lox;g|ZmEg+u0jlO5oWEoFNX6#934|3Uqk{o;4}O??Ss9G*H9jbBlO3vf)-&%Hd-a4g%XDerR}{zj_"
    b"f#sAe6sRT*B8sb_8WEDSuPa}Y(eC%I+iyei<#ok~}`W@io$Ye`>Zc&$LSS_Uk%UNPDrq`Kt2HhXPK5^i$2xLv|8@=x#v0%4JJ2"
    b"MG+1}t*QzH{c4hwzH__-_wuB!(>UtR0T?QX$Y3uSd;!rG5xWg|JBm8REuF>}D>436*&0RTjP%Zo!e&%%)c~*U6R92x-B8XK%YE"
    b"n)r%9X%rG!JcQfGjo#^ZI0#z@Un7k&tzphI?kXTxsU2FeyqJF}s;TndWgrDbf*NI9Z7Mkt)L&jU7`S4vi1hBhmLfagW1eF|s<)"
    b"zbBqKLyF9KkVhEF`kQb&hrm$Uo?zCkJKv2=dW(bU04TomG48H^XSwSP*D2T;JLuhy~vG41w9@-qNnPZG$PW8Qd)h}T!DIQl+2<"
    b"6WJFAhY9_Jom_qa=5hhWl(eX`=@Msk2I<o%D>NFEpbNO-;%F7?!!W@{J2aoS5s)DZoiv@a4+{~OEGYxy4yxMG+xyydTYtCV*^K"
    b"OG<nj5q!P6Yssz%VBhGyf2oI~394*@x6!1MVfD%8A2_|t|ix2kLE72aZzK5AklFX(sWzQ?<B@6ezE5|{5fh{lOUR~h_(Xe@;mn"
    b"LvhCa<9neLn>Kq=C`h?cTApxnb0jb{X3;{0u`kv&ADarHY9C@h;g$pPT)GfY}A1m@57^6gSn2K8+4r9+ihQUHeRtxd0Y=jy37C"
    b"Cu%FE+&!rU1>_MyII^;1--;ESIKLw}FCx=Buimgyd|-5mLQ0hNtRl_$09Q*@r~8cH{rw<Wi1&<M%}#`dU&+*sS?-cKubQ<vq$V"
    b">3`$&tw;LhhAr?kHqbKfE#u9+ad83`boN&^6mXfgqRx|pXJa&E2Xa!{D^Ay%k&qnu&G#qmwD?SnTefu>(Z<w~I!{Oc;sM4v?yY"
    b"(Pw?Kt*$16A1mboUbEYyL-T9iH7)ysC{t<t^#05b@Vilr?QN;G;Fb$xIg20WexHm`s?U8CQvL|9K9-g`%)q3OAOnD(n)A1{<&$"
    b"vItXUFg<nP`@dRm4_CKf!AN>San|HG<w}_JL2>x;g*BNsv<-dcV%ikWZ)Oa1_o4q{A;?+i$Q1Em~5)A%ICv|v*0LcZObT|{`2*"
    b"^DbM?0PRH7*~f5RNp_<xdpff)cac1);PKuTBaazBTIpH@Vi%H+ldNl==V#S-2qfTaVf`oZatzH@#;?TK-c+9!20C;mNBWmvS%>"
    b"P`PxtfQCJLrt2qZJ0{tUy-Snd+^d^6ihCBFdsf6J#Z~%Xw~uPt5RqxETo%KFuE;x}RN+~7?kHyNE0^gW7*oOyA+Jlh7!_7ql*E"
    b"#4ol}wYscWuzGxE@>QrBTjKJ8(zIve>eL`vU-3X`(bOXDXw9m+0#`XQIJA+k@=b;uZ88lu?lJbkw`A|g&x9-V$1a8JXcIV)Rcu"
    b"UEbz#Py7Bk>j@v)75#hV6#)Be>AGwyF-n7&wPKa+KUET!<zK?=2-atGjLqMaKDy5Y9ASzK|{Qm^PCNwHCVPvV-O2+DvLMlR9Ic"
    b"ZH2;;Yk@b%gx{Rlgl1ZM+BR6UCd`C{Kd??l06qwQ!r}84oD)i1QIoiS%#c{o6)Bb8*-cm9q%(UezZ4u%m8s#wo$jWs!ymeyM#j"
    b"7avXAt%jiW;kCoj{x{_AD)~{?ZWbo6_<a>fI!Q6^aBEDWZ~*Q;YfQloD<k%@b$w6U5G7b$8K#OmMF)?KiKYxy}9M>{u86zN?;5"
    b"B!q8o1^*OB9MhGyTpdCJw@mbW&w-#2fY=~;ZQ$~GM14F9D=rque?#ca|D=O0J`bVS<^~>f;VaL8ly>1zVNJ=7Uk{NoJlqKlLLb"
    b"^qK)B?={JyS9p-Vy;qPCb<OPPj{eu)8RE)?A)KId@m2z6UP$D%Q`CNc>w;<$Y>zjmEEyJ<Z*S?+qGB7eX4aQ#cw%f5R|eD0R%q"
    b"i6xL4_;mfG&qljGcKD4s?<8)w#vu02YPGu&EBMuy$eWZ{kX8rVXYL|XVtSIZYr90@>}8*R%TJ;EG-!8(Hcc?hCcsw66Sph)pe$"
    b";^e+#r?YU=RuBD=r9tJ#^G+*tR&N!_L@Ag=TWazC)Rkf_#*=r(>?>_o9g<r$Te_ylW?ryj<;Tv?9l=AzipDiu+uG9&hH>vOjd5"
    b"OiuVVh9np&plnRhQDy{zM%;W;6w@N4tof#w;X!22EKQgqOE>oPfyM*hoa>MVU$CVwj*W{OVy#U~&?bEL~C6+@F*zv;bDlWIlRG"
    b"0-GEd2}g-t?E<&;&rfW@rA7JWDR(VN4N115HG@5ABPqEC^!A**kX5wE@lKmZgI8qbEI(O%?5&(|zml$x*<3k3h$KtlO>~JRSq7"
    b"RJgU66W_AP!Hfy#_V_xH1f#(l6UHmK>%VFRls&X0T)rMWFFLNVY>jtRYYrYc?WM04AhIL=viQ2J4G#PHm6x~U6^Xd5V)X9@S6="
    b"!r%2`<7v@U7#!nlw1;Fy^2CAjH{7mEm3rWaGj7zWnP(FKBamKeg7^Qapqy|S&`L}4>n7LBQz1jt(;pC(-}~HEiSiqHkK?_8wnK"
    b"B#uG{PStRrTl(r}n)BMl4zN#cZKcVCm#>j(a;HAoIvaBvwIhPc<<|CkhBZ$av4?^7C^u3gKU@%*j<Xt&wVMHdyTor8c)ctK*{J"
    b"3_~`0hnPoQ4O!2aVe@4q3~vuWvk)9g~egMkVk0LH^l^+oh4gnynqvS%YrLdTuvZ6w`S(=sJVVoXXa;><Er`Utdk!pBqq!DrxyW"
    b"syP8v-}m2F&HT4V4&Af*;?W?OEh&Ct=&uY>Ya|gz*ww8Q9q$%IUvsq!1yi)hBK$tS#<+{udM#MOM1Cn_JjIV3ULD!n3Ok>qAiP"
    b"=C1~W5==r_&MiAng5A+9R{;-kHw>a!rmA8ZlpCJ$R2tP-i|YYO%$?IZQ=KO_$Da76E4=A{eceaIg=&s7lWQs57<RjV?)SpvcD5"
    b"e%RLHS}OpA?6^75gIG7SY*`4*n(E}B{00BU__2FH&-9VxS-APhTtQe1#ytX*;rInSS3uTX_0*8P!nL4aX|6})-V)A({3&JHaxa"
    b"9WC`VE-?EvWW%ymb3yI#nlrTLD>QItRPu%@ESPPm<4$<JLHz5&;`PMDRuf)mAuW8Nn4)gBGpg_azggKgplBR6Gt9TByk+V3}w;"
    b";5lPgTmh><jJ|^9wA!%116C?vW=pqr8`~emfZSO8fKQlV%R>>u8`N{53mo#~{G4r1XbVxNrh~Q|{=#<2@B~IJPq`l*|uD9v28J"
    b"1qG7zuomaEmf6A)&_0~b?j?*l^p4KgaI-m0!*dUi%~!|a_vu)=;jW%8ELFEOFoSl>Bu>vOG`3L^XA#{58V$b`W!ZPkKe6rIadv"
    b"+hx{na#-kq(u;*QBYx`r!5cI*69JGs@n`+4u^p6;zM8{$Ns8@?hC+-saJb_f)b0WBILKCNGymK=Erga(B)liCO483(Qj``JJtu"
    b"Z_-ovg9}UA6A)8t23AK(HJ;b`P#k(mBNlosVI8(MKVOoNypliy&qMU)(O$>n_C?ddWPD&x70M%5?{q*&G77FUdO#<U~k@JJdm3"
    b"o!OM1u$pCY19dR}|7B&#w-hhj*A{a~-wgfq|v!*EOY=iuFeV^2_+zCcKa;8;6TH|{!eRRpVcD8iljJ79n2U`P~wGcxmk=+JyYp"
    b"pIA*6DlbTNSUA9K%!v4~4GCW~n<8_bck$tqsj9hmWoGM+BwWqK{e)*3Gd@@Y$iM-I_`2{xO$bEXOuou&iFwu2)k-+d~1OG10`x"
    b"6&0c9QN)NuC@{-pdDv&Ia?eC?wOtbrw^VzRwY!v`n#eaCu=V2+P5MqV`;HmZ9{Kkd_*E<$7{Ye}kq{V)8@JwN3iDwrbV#!o<6c"
    b"q}o|!v8S?PbjGdi;%;XWmv6d%<rKf)Awbn>a~v0~GE`S>ZnmAtT{D)r@!pkC!{t*IN(t%<uJ|4((?!{grL*Sr5LqpsfL4|^jpx"
    b")^U|dDoFf(VXz8LnRw}p}yA1|5yufMr!;y)XTi2#ao94qPTPJV%)WuwDi1(RtQkZMzc-eq8WgLLQ<r$A<aHUyU*~kusMrtpUf^"
    b"_%vs`mGsOyTS#*<l91EKBUrk$Fz2zPdD$}U0%dvC^2b3vE?if^x0ocvrATjn*zdfe*D-9)SC`^(S%{6WT`-ZA<;Cebx+eKAv&<"
    b"e#&kiU>Y%>kJ8@l<Qzl&fYiYL-F|O2qkpQWE>6te5()>q^zRR8n;f8^AeI60YmR&G+nxZby#3{%3zD6JYC(rP;(wH1EUhFeC`H"
    b"z@ZDT2<1Uj-XzF~nzksUEU%n{lVZsMXpZuB65rsz)Dp(ue&uBh#A~R&ySXcFgSj+yupld`Ob(v83=Idizf@e8z*C2}N8@qYnA{"
    b"wHnCwz_rZlPd+<OddyVG<(BHbmfowe<_bylh0)%n|#Cb%|5;?Qw_KSl63|DiJtR69^vuHh}B6agNz5(M<5n1G>vb*w*JP4~2NJ"
    b"p6a@dDfok-#Vf6Vf~#wt`Xw7`we-07AfmHHY@NDEm`9VNmEzv9S3c$T!$oTG*3`4*e!CIaYd&m6G?pNLdYqpo3&B2CHaMD9JLC"
    b"=qg8e>tCVxhhH~!7qS>+puD>Y@!Ubf~y@tT^G<2|uWv4QRW(-;K%rWDI%qVV^ih4)%tY{?3^U~n%X2sBmKrFNMs;9p$Nl1x>=<"
    b"iDT^i<`Rkzkm_*0?HZ6UtkhShtz>6&9(RHWwuEEA;M?1V@^4OvO&?h#7s9{k0eNxnWQy&ld{sl}9!DzM5-d2p`bpV&8}hk5Fr8"
    b"DIZH*8&d+&fZy3@j*myNu0^C;q?`P&J!d&N^xDcfV9dLjKUs{ET)n$x&bYd3i<AFXw4v=8U3=mS>M8+tXM^~XAW-7`mGCsBqQz"
    b"C%0%lVO%fx0Ugppl~pZ{KSBv<<rL$qbdT&<T#r?2WB2=dDfbj{B9`--=O^4TKJfMvy`CaQ!f(<s}_vfw<T^gP(V8uT^WcEDg=t"
    b"kdx)C_r|-8$}f$iApayv7n52el7X4YY`sMc5O{Ge%XP>K&C8ru2D(<j81gO7;E+~lvJh;%(DKR30r%gS@JTM8??_9%@`b4#M;q"
    b"^ZBozU5y)%}n_S$=ub4q3K10Y~$v{VOKVX#48i{~W<*Xp%X@cL5)9wL&(nq(k@?=O+JX7`|D;;L(1!UTbJLAZxJ>_Tl8$oG`^p"
    b"K8m?9s_F^h8|kS%0)lt~_NNQ0=}9-#1%N1nO-Zoi<EnAQS2SlrpBCjxnmLU$n?qS~YVyuj5Z-4Y`kx;zyV5M|_JyJFBVgrrah;"
    b"imtu#`Ny2cYIXMWdRM&#QR~b-QJ-JkqSovyuc{53-uoFFO9Jy9CF+>>2xHe&d%$Bdu0`)$VX>>x5|3g*8=U|;pnLQo=mpJW&XR"
    b"JEOwlkk*YQ8R=1H;"
)
FIXP0 = (
    b"c-l1G3z8%`j3dyi#0APs?k@S~{ugUJD0^qtrmHG5!aov4f&lpMJjOTg@f_DX#`FCCo!9#v<G!!wdG70XJnI|BeLu(h{{CIpyIz"
    b"0wUiWbiKmFvl-|O>R-|ydXozK1AHP^GQ=lGq+bH3lY&iqY&=J@@a?^^l&b6n^B<u}fEyx;qL@4TPi@#gQI^`7gU=lRZj<M++?o"
    b"%5X||CJv<^1Hc+Cx89r<BoH!=l#y}S^2O0UVdes<GIgotYeIspSkiw=Y9Cq`_2!{`y2Ux=Xbx)apazlxvu>5vGTRgb^X?Jf4QZ"
    b"3j9f-9YMtkI<ZEA-e2nXR-s8?Kz3;kz_dTxXI_5F&l_!=baOdK#HLqOp@vZN9@<G>oo>y)lm$cl_zP**ZIA;F1@;meQUFVhi9d"
    b"|A!SDuHQZ~WGqzs&C*-<eB2-eW!I`kn8U%RciZ&->((en)QRIlp;a&z-mWyK>F9J6d<%M6T^P&i6g@ySdbS)t!fZov$}^=SAlU"
    b"<ePG(>&a8Q?(-a9?(tl?@;jfl^3l&cJ*73zysRVdHBUbOdz~{kKF7UA9`<?8yu$aFTgZ~ig38sOdv&Zll_URr=Aq{HEQ^&-$@9"
    b"z`%HLeM+}!k?C;8+By5;x2uKSw#q;cj~a%b0C`OTHv^h}O-teHoBoq6)dZ(Va{!LH|67F3o&KK@wqv3~LaS-82Tyo2k`OZ@%w%"
    b"I`C)_<rv^<E*V~K6z|;=DD7H;_;sIy^obgxBAM)_>L=E#MeG~a{rb$>NWTxzm#`2@^Sf|Je--o`SQ!z5Ls8*Ew>f)W_RV5uRO4"
    b"I{_?1gZ+=-g`TH!-^OrApvWLDbqWgJs=lOg$e%@oO)3UN+$MfYgzI@Ct&-TlE&YH+-unqExW}fvia|Ks!{K+<Xu5pcQ;H;)Bmy"
    b"t(5v#ifGj^CSm$}-OzTzSL4JmK7Pc5GJtXW3raQ+e+1lXsqXGVPjN<j69~8_tT!R~}i1c{(fqyJk1aJH3=Fhx}UJ@12j$C1mO4"
    b"R!82|m-mz3xt_H~?kNx6y338{6+L$rVOHSCOU!C`@@Nxt?!=z_bDr0gZ~U?cb06QB*L8WF`L2B5bNaqFm+$qAyxDA>yxF{_Zuk"
    b"4nD##7JSsQn@#`w;W9eDa>i|X{?67!Bc-8c99TgS{TtOSzhn)iFUw<C{#j=b5t1(E4JUavjd{rqKFAGs=*zw)NDmGe@T-JI2zN"
    b"b$>e<rec068x^wWtq2UXXG7b$0zJqbNSF*mMxKQ$m`3h8u`sDk0Wn1`#f)OWp5n$A<^W#^TM-PM&5GnV`iPLtlot71evU%yg@J"
    b"d%$gpaO&(JAN}k@x<NmT`^E#%@nbo_VU$#xwPZr>p|DQ#cd&?~eSy@Blms_~ckr0;O|N89T?EY-uMD0Z3Uv8&Yl!u#uC|KtqUs"
    b"iCUUEcTod_E`f;juIAnZ%!LqFj8!VP4F2eO`Y8%*dlokjm=F13$8Cv+70D-2L&qS%R;F;ddrVByQ!KuDtC$*e45Gz{|EhyoaMJ"
    b"Cl57GKZj6XWp<wpnPu(R@>o`ag_WE*b1bVrFXhSyc;Jl!r?;0dJ@ZT1<G&ns`THSCBuMAn%i;0aD*01ZXJ6izce!%b-q+#EM{e"
    b"$2c{QGj^^<#l-t4<OOYoezf_#@(leL(y%nQoHc&F>ga=mPhH*5b&z&o=Xvf!6LX0hbRN!0nQ0}DCN!_&X=YVvFnvW_eok@N9j6"
    b"K2movuv*{UjMxka|KVaG!Z3__w7zfymKPvxqkV`zQEi@t{@BGI1)*I*~U3m&cugo$kn};jhj92<>DTP=bO_d&+^EMP7<)3kNNL"
    b"B$V8^(9L|6{Kat2fJX05xmzrIXV=pf-3x6L2Ig)J0Lqy8c&4c>xtcyFB@_5bJ+F4rJ`ghL8{6#i<-eP_#=VyXnE+fk{?;~qA$E"
    b"}aZ+LI#Wz2$}c9Aeoo39h-$9(FT}_DD>~T1k%Zj;x<7g2dz}PxCyILFIKmS^h`UnoEL`m@KF#K6Km9mA9QIm1v!{lcY=bln=kI"
    b"MBgikQ{L_RCCd_8^SW~Xr=%(8<&tJ)Yuam0(wWQ4Cd%GePQg5%tb%#xda^T4OV&zq4kypaV_m1WonIFjtQHG1>m-3K$%pOd!6o"
    b"wKVPxGkv&t*Y(@H9sh%FO*ErTluttXsil(+Wel*?Tv2M}#$;%uIIUU%|=e4=#b9*H2i_oD$KYic}_xz~HMAoE%h&K<7eO?Fi-$"
    b"R^E0%Q2THlAv=m9n1leugeAI)#N@Cm2<_p?PLadb4^ilgovz1(^VfVtxcFYoehZ%<B|1TPPx%toFmJ9Ebl#=F3Ts`O`f@Uns0r"
    b"iZn^!OQ#miQ{jyzNVIfC`i_7Vj4@eI6Ibp5+L;Czl?vB%b&4HKn;B*4qQ+l?n+;unZh~y51T;b!jp3;>Bqr`^%pe>)3pRjm1re"
    b"3S*dv>1i%W}8X6F-wLCe&tW=bX>BOJ*e56R`4bEf8sZR&MShhew{-%C#j+$hn>UoSZbzDTk*>mdJ3raoO%6t;v?kTF6^T7|zml"
    b"Zf9{PIi6W%2_=c&x!L?e53d~0`J|jBc~)7(33j$v9@8(koQyohK-PzFDHY6$%sG~9<P<0p?;L@-swAY(F9&>%pdpEpP$y30NhI"
    b";fo6V&pa^!Kpf|qTb94RX!n>D#>VtalexrJQeNI1$9y}I_2wseDMedgWeRJ;4_IT2?w99uVWC1EqK>Gz0eiJ!@25_u9Y4%yu8@"
    b"#oDXn5JIIpYuEu^RhR6!1N9zHwlFfY{$FjI_*WraUMukQWEH#fKI1F*^p=HM0J3xFC_3Y_v8a)d#|vN*Ogs0c9t<8Z|}H$P~Kz"
    b"$azc_2@ihm_%FYu^QQ))k>R%O}Rh6wL7aiG`39s44BTGKH+vBmMNJ)~DGd*cf!b-j|yEZA7)7Up=H6{OavN=azC#QSO2P8z^4o"
    b"?p}$3uQ1X~QMwN(juV$&cirXIp0hCC2`8QFlHh8HmN2Iv|C~Xx#mrIKSj8w|AFn;!||y$>fDP>hb}}g}ZukerJnMiGeCB$NFg}"
    b"rPj#LB@O+30)|sGXTp`kOD>nVlN9afKFxK$GX7*-S^Qbrza;#9xaa>7E|GTiJk1|pNngIpm9Lo)pPlEd${ptNQ=vH0vZQ}m64{"
    b"Z-9kPs;BquL2p;unqbt&6O@X9hxeUha*8)+q(Pg2X|j0p^?>jdTOg_J1sm%})ZGEX5}=WKG2!+P{AOaTA(+8Yk66p~Z)&rRfCR"
    b"N?}DQ~j*=Jd8&|&@_2|wqL#_+b+97ew4q;>E=BPR?AY&(oz!SF7nb+?B|*1dtRlcTg-0HL%rn3Bd4RSvAQQm*REBOHP;pOOTZs"
    b")InO*h?w4!Hxsv2K3$?(2ot?FoJTG@E>AIDU-i~VVCrU1vM2;!T^_P+(znQR~J(@U@Q*#K=*@4*zIgu43m!v<T`c-WR0a+wgR{"
    b"p%2YsmAwsr+J|xRNx-U+z&>m)Cr%4N^ZODSl+G-q!2MI##m-lFaAXNOQA1rzG*Q8gq@g%7o9XjbsqJ@O6;LXPSB?ZAzJt%1dmM"
    b"4YsOrGs{sTBuqO#A@#|^JftyGp7ykk&W+|1a#M!@pR6m<_7nfS(i~&i(^*Ut=m7tKbmX(7(<wlk<>z=k9V?&ZBS*Nz_-XF}ZBp"
    b"SUXx!>Hdp!4gCu}4>p70vc^ArwqtT-}Mw28f0T{&y>CHak|9GAFT{&}nboLs^LxhyL>ODT!w2R0JuhOK)m2(Mi^HmS{u%g_6YJ"
    b"a?~6#-6xxwV+K+vW9KmLn)t~gQPnzCy>wh#EmQi2c!IV$rznzk~Sw!;?d)Va%v6*jH|tz0r`!rW-BIVTwZ*V#_YK~XRyrW-V+9"
    b"7D~^{O59$@6ciM3YbqeZ4|2*zgw~4(;A}@EDXON@IM)G)CLgyMK%SyeX5nf$ZdQO5YNeB7N8cqQt3(v)8S&OuJaS#xn>RR(VSs"
    b"X`8<dk}9<=oqJw)9!%spKMZhImj%FD#J&Z15&3f;{pa_MwyQQVZp=K@Q%Hu%w*JX3DKtyK0m?%Phylyr*A~4@j+>hm!}NPlO)$"
    b"e`>1yTvp^z=A_6Nv!V7DlV$WO`%CWR&`zjL>UT&W*H0mm4VF`PNPFJKun%I9XPr|sNlvntTyai-+)Pdx-{kbpf#mJvMjpqfBVj"
    b"i1-ePf{2A~j5IKW@>3W!w?bvTZ)Pzfw2fedBw0S~6*Ik&5#eVaYG^TVpm;=Y=u4Tbz`(cVhlJdtE=Qx%dN;Q0eE^R=mU<aINjc"
    b"6SjJUV2pVz=MBEsb#I^bF<YQ%0M&#WTM;nCAwcZvlE6^tDyoBspAq9z&DomTi`C6D9bCEW3E#gpOrB@xH}=?DQf7T$r4JW%HGd"
    b"z5k8$Sz^3e!MC_yhS%TSBNgnfZTrkw)fsIUA>OaS!6DNx-$7<51Pu-h{R^V1<mS28l--oA|4GUXIb?x#JOY&34^*Nw`1^Wk{Ty"
    b"x?}(xlmPCy`~G&H%AGg{KoUn<L+uWJJ~f${LdMCXaraNY7^LNf|FdQQ|k8%<9Yr$tNh66*xDfDlat`4^V8*GsVUPet%(sC(*l_"
    b"+bHJx+Oy_nQ$vTLH2NvVspwZ)=Ee3fN=~2E4Qp5`Hc5XLqjWkE=kcbpnH6z433Ii+D#vlsntYFwKgVqjz&!p!JqnUsRep9ld5#"
    b"~ns2OP<m<K7>$=7AUi8e`>vZaew`r4c`PLmvRx$B|6%)&a9`r=L2Xad;}j{5k{Tueh`w%X;$Rzj$I^3t<RAB#pIlxKT-k$LO+r"
    b"lR_JbzXqw^(rkBp%g@p*UPys<hMG8mjm==qj}{?8}cy;;Mq`8Xdyk()l$tH&5KXfk>`}SF{Eyg@Uv-k0)|^xTz_COt2WUSbfwH"
    b"L+&Z9Sx#=6)`BQ~JY|j*v-sS>AB?WpV0jCssB$_15<ZpJmIYuLNs^dKN1NM^#B~6jS&Su>?;&YrFpvOdtEHtGQZ2xQ}nl17Idn"
    b"Icy{>$^oI&zS~hO?X@U)KMn(w2&eSU;gbLn9w>N<4n4E<Sjb)jAuo6E<~8h7==#b4pIWq<fkjISI0c^Dw#!avix{HAvn>e&Hy_"
    b"unIw*7ECf~=iv|7b=n6x*IUX!+H&8yuw3TO{}RLQLcl!~a&F}1bk8={CTYnd&3nu>iR(Gp-gcPe1(!oJKYkbE&lYra`$*3x|9U"
    b"FKa)xEi=4B82Py0w&`GY|SHhCR|?{e%Xo~kr&FDE~&N0gP*dRt1@(gTK<r)8!8-?Wfv=YM2FzV?yw$%p{BN$m6E>bDK<Il~X|%"
    b"1=g96t!E=>bShI9IFlqn`JnV+gZvZw6$gJau)54eCE<90^nx7Ca+SK-_2ihbO4N`&zE<W3u~E}wdlECN{F9!O;U`hivyN<T}{5"
    b"NNTmi#kCq`1_EKeh!xqd#X%pwM)*+2vlWO%+#@`_4+|?^dvH*WMJoDt_JFkXBwnH+A2dMK2pdNQV`jY}#Ag^*b+b}sw6EL-MPM"
    b"}k<-A-BV#Tt21Qs%#Q^>DQ%;~J7+I&<zutD^y4T5YfRi@f`Jw^n|-MLrQb5h;7U8_s$A+3r`HAvtAr9J7W8wCybHYMp>ZY{7*6"
    b"%l9T5`TFx82w4nl6BNpmH`)eemdN9*&Mmla-A<b!0V`EUvd}!F+^N``L^<bcHoM&I(h*6@)UM;upM)YN9^@cTuKwN4wGJUImz-"
    b"3?OHU}&*s>7{N$lhzQOTk1ba&2YW#_Y6UaDp;djUq6aJe=h0$J13UE+W!@K`}P8BV}SgO|2Z!kPAFc7S$(l+#YmigQ>h9r7H`*"
    b")ulf;Dqpf5aa|anXIxg?<tp)_jz=2=PAiw-{g%)JIHd=f?Yj3;p<s>P8LVt1AO%?C1YB);Ba|%QhJ@_M_=LVF_c{`fVRz)=x-^"
    b"4ZkJ1(EjjaZ`nM+t(+2f(OU#AYHcN#UtRv4fpLyGPkBT)vdjGlyG-Y)~e-9iWFKJpkM{(n<h5Sm6+?+X@7aA%O!j$Z{*4AvR5_"
    b"S%}%hF7imA^=e0EI7Nk?^VD$)eFjnJ|&BKq?F<Tgjq>s3@g#CxAVb+)q+#M<yIxnm!VV<md~sIez*Spy;IUuoP&uGbv}mlx*F)"
    b"BKeve$2wSdf#KCfnM_xE>Q|I^flRHw;#l&7q|s8q14NXVIA4wVOM#IEUL1A(-?P=Jd@W)ysSG-0u|xO~4{cQ0LD4f+m<w}kw1b"
    b"zIyg+)^K|Y|h<pg$kafz$qw-f^<VYXIGUTNoP#^mMXfu#tL)?QXw`xlQVuU(m=BI_h8ea@Yf<llPe$YkZBS<6C#QfBu=vVWk-_"
    b"tBjF2lLk+Yp<_~#NkYNpsTyP(Rw&RCjt0v;jPw&1!?Q5^K-x5EH9k&L^yE29$?uE`9C*=UcdU+lzNTb)6+OkTu;q)DD;-DQS!_"
    b"@HsRoGT0Fj<>{G#_>6jxdS%Qv$E@<9zcHod!exTT)%6?$``EAIOyt9R>AN{<w?ED<o*>^cmrFyWX=0}q4S1%N_D+sFw#lwF~8I"
    b"!99tvI%ZK$8^sx(d31I7UjiCerd7-(j(@vN;m>UXcqNf9Q4Q@Ll$D-jG16ne3vH7HU4PJdV8XX2MRDycvJg6*w9~6nNQRE8AHJ"
    b"eDF6Qeq#dtQ+ehMp5Ad`iW_)-Y5MJUX`(XZ9j@l|Rv5w@)r+^I9%w9gO9H8<vO_P3TWk73GkJguUpu<5Dq-~gfxn3WcUwz(o{5"
    b"(7#m7TS@SOm(Zt+wUx3u_HB$gPW>g(~EY{N!xwG89Z9V{}Tx|yJk3&a6`Qh+(p)gf6lOG0~{l46T+TCxx(#hq_@G+R_a`A5jI>"
    b"=;)C>W>JN=cRuFPG3;2v#q^6${WO*`^>w|cQ|gB4VM*%sBoj*+_R}pvRxFPY<IowrNF`vy7Z0&g-eE(gQXdw;vgRb`;*|EB_C*"
    b"}9Z!3&Cjv}19k{O?B)J``Maq)94>k{Nw$<N;?17GuH<rvqinW0E?HfumCLV~l_5;Et)FrljPP^A4l_}lMfn@0xI@(Bg5Qb0!)v"
    b"ZqldpJFSr(G_6>`jSi*Yup_JAE+u**1_(@xskhJLWjdUOC%HOa#b13J$x?-JWfpNKQMgO-%@aKUbA4BXQE?RKuR#$GRsi{<7J9"
    b"?+3ZhmxCdXa<fw5>omB7r)-0-k3Gl6Yg=R?JZ(27_}*GuIkfCzt=v`GmDb@ZM3#gscZHXdy^xh@+oqtE=-yg~3K)rNvf)Q9@wH"
    b"6IIixa1QOY6rGy_fD_bG9PEI75-p{c&s*A_J#0f=_A;qHY(%$8-PSM|r;LLkt*$-X-girV3TNJzS~7fzK)t{$@oI+fE)OB$N59"
    b"L|D0MQHbs1W6XF&vL`_nmIs-ubhxMm0WcD?7ro)w@_(ri}l^8%5IG3wSr4>5FHx4H*i;qu0>a*arb;Ab8pXz9NH?^Txiag*;^Z"
    b"kDzn)BZpms^oWhJ2dUi?)Vb0-4Z>I+cIs*76e*wr?OW|bGB@&4<tB=aFXanOwz00qv=5>iNVbqydsvb;+c7dL=V5rdhs=_Z^kW"
    b"??Ti|5j$m!5uk%IHegw-)z-z%<I5d3O%4H!9`I=Q|tn^m7*pM|mtd=w9w4<pTme&crY0X+r<6Xoai?Ur}g&6pc54ZxgjVN(7#4"
    b"UJR?ePee2g9SI}E1?Z4_d_Yd^+SmY&M9?9??g4Wl{C(E@p>#t&NM2-xCMr)G6vCNksmr8Ka@pJ3zeqLtt^;6#S(G!>IhKHvg`h"
    b"*3*YwLTrZ${5^B+>{T_sTd^vV{lpC$7og6Ga|r%{fM&w@>*poI(j7&w5J$}-!_qru6v(~h&Gn`4!T=RmMwa<?DS80O*m)6jl3i"
    b"FK@ga)&IItOs%8XR&JR=KXH6+>mkOK<vW&EU`x$=-jAVwgaZm;j~!I8ZPlZfl^`oVyd8+D0A$aYiz_jC*$J;gbF^I;@<db;|G9"
    b"pw+7Rse*~=jpBEnymMrw+eBgv=&w-4WdPh>3U-^(99eO%VM;jj4IRl3(hvAJ>n3`~+LujbN@{|2JjWqc3k{-oxo7Vpns5j<e>-"
    b"=mXaUHzu)adQ#NQ(>h&Ob1|dtTzh@7cN8*A_jd!)ukn0#(2Y)4pmH(cFjrO5u~TJ5T`px)+}3JcO4r4P<=_A?wu8%f@)rTvutH"
    b"vff{=RzV6(NS0NW!0XT1qj}q}MU)kYnQ6;f+B#y=l&p+dLd~s25%jESJtQ!iMljGvrE-0x)g?Q~MQZ<zpLpxwftdS85FXYKvM+"
    b"{RJ64x2CWb^Z)rnL#WXqt#uf(<w%B5i~xkjxM8|+q#-(hRNew$`!3A)D{65Fam+*?q>cYrcVe$^WorT^eE<|1dI+fA7P;o~xvZ"
    b"=sLA#zy~F7m3bcTg>O%gFA285>x5SGLM_iC4&UTm5ca6(sD;0)Q4e%poN~CYx};kJXcGp^V%@>zqbUYZ1Tnq46&oAw8vTw5B3`"
    b"5Ca<XH;oaQzxMhiY2g0rF0n=rcrmO9h3&lxxMwjur8VxWqpt^@$pr_{Lix{&F9lK??ALy6$Q|cFPmSFs0`2bMc+J)QX;pP>>pf"
    b"PmxUH=H$*kLKu)TMYIS%Tn|tHo=U<4_y{;*a8_s)|ov@GF#=RgHo%HYcmkE?*<(lFk)v(05EMYdMCq3Ooc6_wG)SaKGTknQ=lg"
    b"9;f`(XzxsK(;~}7qwN%U&xC<I#Kbyu-BBh`Nx&ez6MIYB0J4^-D+GJNC-|#$!54W6L$#gryscGi>+2=@x?CUz>a(2cD5Qe7T;t"
    b"h!<$BtBkm}=r<j+dVccTwq6F{}xU8E|>2(CGTdK1w{H=t|y#^sp~_xuK`1kP3xOHe_Jgt4$*@x8UJKN!paDGSzTi!@95$x2rl+"
    b"pk~Cl1u$Du{O`MG=Lw3;;^A0xz5w8JiAS^?>fzHD$nl%$?I_1<?u@z7@B>dgdEyRf>t&W%q+XbJ>}6IrQZWclExMMDSSIiMngC"
    b"UuBVK`HNhf*dL0E}4#_b#^eDC^4}866WJ6I>rK%Qdq{)+eOTAdfCXrmnU+3C|W-Vlq_@9a4o_CX9MVgv->sO$w8mrmn=RRat5?"
    b"NcI1$lO#PUcfa@4cZGR1Wu<Z8^&A^*OSAe-9<U%c{!9LzdOf!d{*}R-ATFyU7<iBl0H1PW%x#5;j{t$bb%14NbB9Vz%Og1O)r="
    b"ViJ>Eta_4(7rnN;T%0IyBc^XV$d`s|1Au14+v1~SLF8ocLH4#pKS4?Apr!Jb!gH4Pn0@3qTNa9^$Is=lLVHnzZY#0ir4@e3(9V"
    b"qq=6yNe@3H}_JW(=%c95S?{Z_f4w<H={6NUnbL&y55dt8g7DtW+Y^IuI_#w$MBD8J#X{GlN4DGLEjz0!w&+J}kJ+IBfa&f;dMj"
    b"T2Wm`>0#{_3)GLs{~!cGxZ;@avV=j7%m}E_Yff`1C^gRW9foRL!o3?q{(M4u%$kI7SHv2OR^Jm^Q5!x_4IHH##N~E)qcpj%Syx"
    b"MC<6nUg`@9@0BUZv1t3itq-r_TYF0&ijku9_k<=R!qOmvtZ`h#Xj>C3Ail}N5)!t?yJpgD%u9mk7zp`DOFX&9#{V8lUGP0Lv*$"
    b"h7=hj8r3F40YUFp;*8_|jm;s<%ZEjPm&tEq<bMY-Xi2T2{5ZGpBhXO13U26EWLfAyrW+W`h*#Q<<YoC-F*U1X;(Nf0~Y8zj9VV"
    b"0oZmLXg@1Zy{K2&gx~<<y~wDV=ax_*<17ihfybedC-Rl@0QfFn@4AYvf0&9e6Mg>&9}r^n{xte=JX*c|%ZhmvyQj8uyC^gk!`9"
    b"oZ^5Z-AgVff3@o)yp<cm#2dGLEnO|@z<W#`W+g=bu%R;v#kxx5b>@B8J}E^V&+lk1h=lAA}hNla;qt3Xp~qaA`2hc4;FN}(hAy"
    b"%@~apcdLwPFFs-?YC@+%AE2K0I;1TY9tRZuHMyAARM&5AO0*s|F8%&UR1v4-M6pY)AIk6?*rWfq=KHLR@3dD+6pLHp0V^ohfok"
    b"6AaNx%GRM<A-G3!_uPmt@Uu-_PQK@<s>_3bHi7={sPVPK7%==HVOI}3DKyY)l?_~WX6*)26{l2$&{HkU7zj-6R{nT(C{VAfi)*"
    b"hIjFbD(~$HiGfs7g$1x*%ZrhNgOmU?98RY-y01qy#cRdF^EcstZ8|r3-|Xg^HbMMYS!dCq4z$>^cp*SFWX3`9R_&4PHTx-r_}2"
    b"7%ikcGgS#L;n;-oqeaQrG9=-p`6;v%)rq8xw&iyM*0H}<o4QwNj#V!}WAD5b)R<OlSl%ee`3J4p@&hD$Cy*9GewDMRZTA-Y%G;"
    b"4o=VS&b5861nyFMEFuI2k{)vfD~w3av21oVM{W#L?H1Aml<KK?CU(bCf1d)mZ5C5HNs$I(v3t3mxjvNWWB*odD(d?9@AH-wEr;"
    b"8Q$RH~GYf&=bmb`hHTBhXiWko>Y2>Jm_{_oox*l)%8<ah6ivu?blJAWF8GI8`)55vrkt$hnPqG?`>N`4;7MZD?AD;M6M<+$po~"
    b"CbhPvwTeO$Fyb8ngj8oixzp4uKtn_~`x$~wzY`*-_23^ijL0cU@E5x`94#4}+Z1TVoJrVrSf$p;Qt;{?LB*(iNySz;LlTmig+X"
    b"gT)(w$sV?8|9;!W~9QAEbFr)XIg*I@84{bMbC>(X+s&^bYi^^RU;atGCIzIoxCu>e~-?zwl0{h9p#Yjb;G<W@&!2Jo)S=3aH1S"
    b"SBcmxzD(<r&s8_WXOSTXLX-Pb#X(m7=pn-@&$)g=193$}hoNF_4^HsUz0cy+P8DdIPaAz$sM@MTX}ErflU;0)3wwrGl!J0pPKZ"
    b"}3SC;y`1=`=)nnULM^R84AdbCxIA+y4+Ro<U}zRI<bRNj_3j&SY<4{vN82ted>wB2tz4+xQnQu?#KT?h_5)bnf)ZndUE3;zM<1"
    b"(udO5-A*5WOvO0FU6u!T4B?w9bU?vPu~N32Z&3xky@M}r>mEc(Z3^C0Z<ogleh<<kFkb_qj!VGl8=@#<_}udePFt|nknF1WB{_"
    b"jmT#yzn(R%KRWMDA=`!e6iVNjD{bePW^Si*ZusUG56Xj9uzq_nez9<fhLBEApFB(L>A?=BSI#aJMu|9D&b*dr}Z;R9u{B-Zubx"
    b"B}Jpf#f{ywU;D5+3<jTglZWo-HQN(Kgv2ppgVU!s1y4$}i7MkAKNv&YyKKwO?+D?+=F*YMc;$^;{kWut7!5cICLX0P*rg6@W#3"
    b"DO+hVlqqMsC(1b-phq}(8oF>d2)x>CAS!!E%&DizpkRnut2)pBlFERp^2*epgcp@dewbj=S#ivfQz*`#2Z*+1?^XVJ-gF~OIW!"
    b"ZFccQancOckbn6@~0mvhF-l36FlLb0S#qqRwr5vWc{Kso<G1#odC;nO|>id`H2rKp3J1O_#<z9a6(QP7NDGr_zX=(~(OZzjKlC"
    b"Q2)DR(GZ?>&MH82V5OxFOYp}4r)yds`BK5HqqX7c5bo(knD%CO#x;ffA>}+(h(kSLEF6iJj8)+?3|R0CmwFCW2MY$*aABe`X#U"
    b"U?k!vMc9yh2yZ@)quI4zEUPDV$q|`)-4!^q+2C^JnXv)p~E%eN9Rh($GyF)jJj0b0}_c=>zT!gW98g~0pQjud~Rn287Z206v|D"
    b"rx>G{nVqTtfZT(ilubKd@rp`zg-5S;-&3`zF|3<>_cNle=ns_*5*Z-3D<UDh^&^n;&5!jw@2d(Wbm$Pylk*-T0Q2mavXPJXK<l"
    b"1As1wuwIW;3Yf^}&1kWf>!BEFE%X#1ps4(MXnwZ)4-fpQ2ZFdlg|IvkB9#Z4;P^!58<6^sEd$=dhfj|bRJzVv4lb6*hhB#Sa>+"
    b"N6oQdT5*{s^D1YEb}TO?{=<fr|+tOWatNTsK-bx0N3p5%{j!B_kOiCvyYdx+qAmIP0m{Z%A;?w#w~nmtQsBsRCEnd4-Dt8mqlN"
    b"7Fw{JGoN08*ZxBlLuuPfr$kC{#lNWpHht~B;ujSyDM`Z9upjiNy3K*^Q)d;CZuiJ!y4xtISTC512%axwnS1gH{^6h_5)h1&3wG"
    b"uwX}z^G<5Mc5=^LR6(*j&x{x|-ct%_2EuBt|H!ygK(zADHFXUp|K;m}d1AUN536gbNHBN1q@^6}_Q=^j#ZC=$s1kc1>iDvdHtf"
    b"mAkhyWt&R~F1oDlsIYSCNXw!-=MXCG=0{9mV|nE4j3}S7ZN_L$<h~el2`nGQGwELa168uvoW)(^IE7QD>*t+1QXON*gXO232EK"
    b"k3xs1%_nUvB9{e=TqI@J$uGsREKDy<4w@%0Tc`VOji_qOHN%DH?wKv;=1D>O)mrb8QIm94?X5q6Q?K(N^y3>8jhmJK%$!nZ1%*"
    b"R-y{dt^bZ*&r_-lN6oY?)%4FNKVb3d~Z5-%B>gG6#kOO7q-0AmX=kZrNSa7>87-_mE7w)W@zlo7NDMmSRGsaOha+cDcYWvg*jQ"
    b"Lar*yBq5+{l@vLAXxG4byDWb_Z*kt1;l|z+i4Jt`F3q79RaEKr{`OLh7(Puv_sr;Jw%NV>F>f)qA*2qMlDM6f)aP_Hnk!Kou8("
    b"+05)wtij^?@^$J$Ye$0K(UnPp1|EXgq^5^6d0Pg-!gz}(;)G7_G8Z)R)bcL`gK@qBvZ1h^C5HkBshf0=USpikSm&P@!^(d2;z{"
    b")9l!@d}&93Ie#0YJy3j=}f(m977fp-d4DmP=*%6*kAPy)Ab9npbAzM^UE>>5aD<V=|+)w<6M1e&gLmu>=ohWNkn?O142ydN)t~"
    b"YjWDYCsg9L$<Qcg)1|W=?6;lX6x8iaDJF${kosj`r-b;*sBGc$eOpTm4-ofX(HYn6#=;}woz)y_=I}X@VSrsUS#^+~$_Q(TfLl"
    b"PkAT0VPdakLZSunxt1@$P-Du#vyoU?dt<$a@l3Stj=Ns&Ex(JZ=wJfM?L%EAW+`jr1tyUKkI%k8e#@|HKDAl*))qi=gvaV;yOU"
    b"P0naNo9|Wl7P;uJ#DrcTU=J2u9L&A&qJ>K=G_?T-M+)!UQ8YYyk>np__gm4L2DAwI-(XSFpMO3Elkh0x@J@SyK2C@z6$8e(A?S"
    b"UpJlF>S=0k&?t5)2r$vKsM>tP^_);keIF_+A6R+YWi1NBBZob-IzTvdO{AMM)x&lnu(faDOdBP*cvV*t@Wtz`Qw})2-h8tzIsu"
    b"&9iw;b<Kw??tFpX5>eRNJ^jtWkR9Tip)4A%_T91&fH>973ZQFN9yJ@B&RfXVC<@B#(sW!O%PLUDVkschSn5In-=?UfMLz5v2=6"
    b"gL3Z8oClGmNo$qQy?=exbSf-;M!R0kunOaGP}1u>+h$^)gDv(Uju!=#2rKHEdQy&(#;fL#6)Gh{lidXM4@imT_-7)5g)57MA{}"
    b")uAky_ZOQF>Kps77%epZ%dYuyS;q6O7m3RwFP$^R-01E)EUEvsHN>>$#5N>+GWb#eqv<nIqp<Ck)RcR?CNpu+4!eA7ZdRe?6`Q"
    b"8Je9|H|I}Dx+buF;VICQMg%r`GOXq%ssNWRWqokmf{w?Ye{04NCn2Z4Z`|Sr#=W^zPSgZ2*{E(Q|U2dF(wT<fc3(tek}VpXXi="
    b"jn<WT6!G46}3Dgb&iuJV#?6ac0ss2hVq3JxUKGbk4z@%TAFeBxB+E*qI=PdND>Ja;W6Ni@$6(vbsU(V`d5!2fsK^;^i&K-3dLv"
    b"IZqK0=&4vOf!>h+!I!ZJiYP=d1+BIl)Du$R&+v5x8`keUTbeqVNESMP|itS@uK4nSJHWmhizYtd0qv7o!PNZftqoqx}<wg_Bvv"
    b"#j2`yHrX#ge2R4f6;Sc9`DxS-)JQr~XwLaLM1yv7MP;SC=&(j@ONbd;fzX#@8JBZ)h>jZmN0FAQ^Rt|AW*lF{-(TeuA|eSQfx7"
    b"Aq385We85KFpkA|gJFP8tdVH-yzCA!5Ui@aMyRQ&M)<RN?C78KDYQcOyJ9TaHziRoKigpn`kV6U!C9s4st@_6AOPE8QeZ*BjMN"
    b"xF7zK}Ji1ufAPJkz&QrkjwnjW1wyX(av7Adj%4gi$C{a4}HsHR<j?QV1kQRy%o|KB72IaX2uAwvYS-tW%<JXm5((W$Qh^*lJFL"
    b"<N1T7EB}roWmP~yyo1x2l+Rb^Yz{7<bv_IdffLl`;?AZTClqVgQ=6s_TWj_3E0M$)RF!WS-A`o@GMGf$-B{f1tTaTjpRrQ<~0H"
    b"~-uN`1pW2(nbX28bY|tA2KU=hmuLf9N*L_FcLdm(t{EBho#;nsA7GJ>asp6$NfNm6;Q2Q~=4t4O3GJS<iy(5jEAtL5A;y3ma?O"
    b"sSxPD!jSg;PPl7Y$ntAc)z6FIMZT1oYAqp7Qf?jyGU}l7sY?oWmnS0UeJd)<u6T+$fxNsPdS_G!WQ{h!^2zLvxRdF<lcR7v`v*"
    b"mXj7ut-0pBGD*x{9LfPb;opaK;+zqDMsB1O$uII*B&O5vxoCcn*@vwk@TvXOv*ulj+>0avBSKSF~+uyZ_Z9H^y^(s%8iEypYYL"
    b"~-|(9ii6^h~FY_2=80*8E*Mcjbl^iOTl(>yc#CF#8R&>|H@swDttY+if6E*nogUy%b$M6`6|glRn3-Cr883C8~BuoTT#nhuGzX"
    b"vl$B>FGD@aBN{}b^QQy`Wu}TY6nX5!<MWS3uvaOAv%s?c#lz%<5G`0(B3>+T;p{+IKNw!0DMt{6Hb@S}`^Qs;+Zx71btO1P$nB"
    b"{{xU8yHFi8^1Vn?HXjWf#EW+Ew7BTfSDs8OM)M#wO-W=6q(yBR#PZB|dBhkyG!wSMikO`BMGBW^X}l@tS|Qj}K9|UMuE;9yN!O"
    b"50Bx4{Hm2yd~KKFjEO4w5=0UxFaeV+fJ2o3CC-$FP~GPe5nZ3!=6q5r6=>6@+EC^k;GOoX`Nvb1$-(dFApCXOB53{us`{Rwi?<"
    b"@V&ZhCqY2baj;V=)?z#o05uM7gC+LyreAxWuW7(|K%OQuq^N6}3j0NcSI1DSq^D?K<KiGt=~&3P1UIs~swZ6*88(t2B;4Q@jcJ"
    b"9sF}>nccA55Bw4=qM&U>ag%Wm>D&RaYVO35!5WW`;*HT?4&-kZL%tG5Lt@&1ilAUze-N=-?3r~Eu1(y&L3+R4T{5_Z-ad?`G7z"
    b"k^;rS+QjNYxsi!ApC22#wLL^zbM}P8k-5E;>QuN@*-ZfaGlh5~#Uu7NS(<kdLRjB>wX0YdL9D>BIi@h9SAICo=x>dbn_1X2qNc"
    b"?J<o?ERYEvwNsdGjYJC9Rl-y!A0LRv~G#9O)V>l<x<Vvy`wX&kCEG6_HTl4ylQcx~Nr5)(Cgir{QY>K7W;N`Uq`ayF|manL@TU"
    b"+rd@4Efp>hp(?S1zztU;$0g8eY9DVB9P;r~icf=-Mm5`9ZVMFWbqcLcU4Hhofp8R7<7=P-sv=h^&3SX7QkCy_A2p2ieQrV{r_3"
    b"Wh7P=jHn}Z&3y-iD)LvflS>H@gC>`wqXr3JSGU~~)CTt>jYnTJRXe)=(#eTYok?W112gLv>Pi=Ey@qH))T@LydHk0!ZULA#K}8"
    b"PQkx__H!6dpI&~25Ylt7vqlfPQeCW<q{8ns$5>a5E4P4mSdZjl0c#5>{LItwo6xOd#`?qvt%qkCGfk&@dDNlR~vt(Y@?qSc@;H"
    b">0~O&|Tsg^J&SD%|2?#BB4H})>_v~%(L-<!q2MsZ;iAomawEP}K=c5d1>0%oZ+~nR$Blq@fy`j3S*X2>~Qnexu{V~VxUgJsd;b"
    b"gYq<9WjZ6l+0(q$1FMb?<2dgq^@>OZ(jN87G)Rq%L+11-0)4)bKg}2c%$|!Kv6cV(Sg17s^^0$=VJ0EviJEiM}4b2z_~MN07}Q"
    b"Ed#PvijZ%2Yl`(rcAQY_&%Df&lcD0UL$Flf@;}6sCPS5D>R9QFI6Z5p#@X)E(;|K+N#4rGSqAiyo>+ssL_0R4N}$!=sSpn|P#|"
    b"D#Swb?g9I+R3yx%5h3&w50{&`G$7k6o0K0wUinXBy#;4Iv*q?u2PUaXo!fyKl!C*<E*EB@}{{!_&AdORzXmf0XI>F_zZshqfAB"
    b"MfAVP#-marVBWVJlXROQD(dnBWM~({GcUZfP)DHJwHVoKt&!_MK5O$qMhMm+|ma(i`UbsOzkVf@E=!H)@cuitJK{eJQ3@TZwWF"
    b"7$FZRhZDNTiO_i{Fj*y#gR0F8~1|8RE`9x4*uZ)m(S65W+oF-SUW6S@cPH%gkKO7#~Fi?Q}cFJHTAnIc}@=s6ZuK!uqI9&UiyM"
    b"K?%FpqN9xk@cukwGvF-&y-5fTGC7K$DHNgXxF<!Mi&{kX!1xl|+V0$3Lz=FGuzdXS=gi4@gB}0W6h&6H=r!;mIhBleH4nIKz_<"
    b"P#(YoysPV1)7zzPtFTa_i&F@sk~Rx`SLH^t9Z{K-)BUVp3eEnZIjSi8@k>N0sG0cd6eFZ|$o<4e&DgWeDLjrEqg+jxyg=*qmhM"
    b"~|3Ol#~Rpl_7FmniS=InL#mehl610k4jUSt?xT>(i>q0g!!zfJntYJ#C48iFK$)quNXJ*HCx3R@sdEPPz$Ts_RaaC9$#>Hv@?d"
    b"Q9{&nJVWi2=cF#ABF2xYTCQitb{$hD*j1v(4(<fvY~Q><AQK8Ox_2VJxCS><exKCiw{v-%!T5y&(&Vm#DxtaDc71^zIa#Iz~EU"
    b"AebnZqP`zhZ5SG7MRoYInVh|NfSXtF<6)a@Hv%$t5;h(mF6S@M!yPX!N4ZE6S)VfDvwb$)gl<<a^mQ1_&GS|(!OyHtXc!Z}ikK"
    b"RMqk8S8xIe*n}+Z0+ua!CAXX-AQG+lQiwUB_GFAkDqXXfDol1dIz3UV{rVJiecNMaytg`4HRE3BO+dcGUom6*wh$Md`yZn&roy"
    b"m6+A{BM+Qg09rDfyxjD=ROkE80gPy35uDVCqu$9Fb}Z9Nr~PX3QHzPAH4Sf@Yy73zb*Fx7o!iud76?=C8#ST=vxyOmDt>D_Li6"
    b"Z5c4o#!ZIv4UHg|UZ>FBsFAUjvcKZ_G0FQWP(Jn~+*d>M+@G;$QO*sw7o6}}rRMl+zTvN9}G+zz0d(*8qgw{uwmNcgLgu0fwru"
    b"=tf)GZ^b6x}e>XgsYi_<&eg0BY3e3PrOU5=9FjQ8R?xd4B1-kM*c-Pm7~7OKdRG*&l$e@(@F~W^W&sIcgYEW)6!E)5O)!Ej)r+"
    b"LXZ<poG{zp>6c>D+jk>mZZeyq~@SVSEwvYNxRmTOUu2B-UCF?r6>-rYZKd;@5;N+tL4K^G#Hv;!<^?EgAvOaCltGx*>aHQ@fZe"
    b"nXA%5Y`*%1Ki^DX@5PwL3K-*o$wUNRVT26VZr;fe0VUUJ1{l{$#8FH7p$D<zMZ){_$$T_uzN6*6;2h3=wwi2JX#941xx9;jRUI"
    b"ZQg|aNbSa5vnH^7@>J8r3qp0SUchMzjMv8J1Prmq6TA|*L4saP)1HB?+=U%=3sAZ-4q8M{8Us|__Xjm@PDV+vsb~HjpZVMl#t!"
    b"RGM{jVZLMEPN?s&8{5jm=Lke9h8Z29>orQyR|n@dbs4a9*&a@L`XI#MK{<hb^jhLTolIl28ztFJ#*S-%>jt;&T;xMZ7u^4H{E%"
    b"%6_gSWWy2202;pIslt=aQyYERSRN1y!X`E+*~`y$X9>2Dn+CiTs!#|C%XT@^nxAjaht;>U=kJG<r=zRJOJYOuOytSjJUcj*}(R"
    b";MDWsMI`nL;C<N?P?5|Eld%6On{aQb20!RuAS#Imz_S&nwhD4~CH4d!Q%FpnC+N*sr@1Bi2JZ%Bobz<OqRF?!uD~yry%9?t1OR"
    b"tVP?6EC(6m=vJ4d+jFSz|zAIJqR5a91g$#YU!tI4YW&A~6)XJB11YjTWCtP5bm5ZtR{2o>aJ+&so2)*0Vz8otsTgDz^?o!i~0r"
    b"j=nbFy&Ie!smP(ugN7U0a92|FD>_goRSLJY?{afSg~L_GxQ{+|UW8<@D&%M8n?nb{e^yBT5A;6kDO!^wFKfybw_20Tr*4v3zSa"
    b"?m?{?BZVL14+49;{H%EL@(g2mVyXg519kV;&=dXDGydZ31qq!Fml*~tzn0Mm_iB>9SQ77bU)@5RF*7DuowE=o>}%udW<npQg4S"
    b"Dz^-=GqPvdTeDLR|&~oV;UjR9*Ow8ka>_)It@a-=wm<DJXxM#*AgtsB<*AYLffy=$Ds(5DKs>CMYA15G$c-<6+5?~1fS8$x0bd"
    b"HNayZ{aIE71c+?Mt4>mnGnuWrW5f`gP2M<VL7I^vh)+!zyMu6s-S0O`<4fyC&uHC%=8n|j8Hpq0eBZ9Mb)PuY|R6X;OAd1&LMJ"
    b"zsPC+1l8T5IhlQLN?#o#WU^o4UGsCLve|BF|{RKc8)}TgN=yR1w^l?GSVq0^xwVdHR#&%QEciTqV9giI>GKF3!$tmBvL+sF|>+"
    b"(Dece{Z^e1O+#joJ^T#ZplfzQ^*}G1AbG)PqZY%clu4!=?LeBWa2@4)YAWTJ>lylIp+K7R5M;FvgU^UCQi+is%BnJZmD%&Jmg-"
    b"DR^x_aYddz=v7{mgxt~O&2o|b%p8xhKF?@3ej-Y$E6bS6lB1?PDCYm+MvrM1Nb>mqs7UVN)k+}+%g_`CfSy;s_FCIMxbow92|{"
    b"AootO|OtQ(PY<^1?9byd+w^^RxR2&NuQ<09GHwG3y_vQ5^7!@$H0uBCQ6lsv*o>ZgAG?vvyI{omPF<-tLc*LA{ioC-L>QeA^+p"
    b"Zj^WJHkj)m#1_c1((Xk!W)nk+4tvOk|+@7|gWJ#Eq`lf9jaZbeH>*9a8Ei>j*as3Q-0FPBQ*gB`<PsG=WDyFrATUV>f``5rFcG"
    b"?)-61qFLb+an_q&g;wL6RITj6P1b#Bf(l{kfBZF|d}WnME4@(q+S#noUazlB7WlKRu?-yE1lx6_Re+FiZ;GP}&jG2}cTP!_|=x"
    b"HN1Z-qN~}GS6y)|74_A}qGdz(clQz)CBW9<;atyKG<Yt|J+HcqQXCuHQa0#Q=LY^S99up!ZUD1Q+*1I*MO5*yaZL*jf8E_JtR3"
    b"VJR`J-LP}sywS0#-(=Mj4*8CcUm7#i!H3d?87*)0N?HdYXI)nDVOqD*aC{~+!^vr?r}nW`44!|B;qN7&%0P-2fVFFTuvezXLcP"
    b"2j;r^0K}*UPh_ZtH8OoRde7~vlX=LviO+|WyirAImJ-0kF7GQ_7&l^Sw4-<Q!m=521BdW#FC+Rz2Nl8fNoL>kOv=WW>H7&P$lm"
    b"h=e=J8rm`+rl>D_j^g`S-no_o|rr>NrQQgMB_Q9AH8x2!uCvuCYOoH*}g8FSOP^0EFYeAX@Xl}Iwn)J{y4J!fvG<%hFOgbUd%2"
    b"s+5kwBBlap}SC-lFbAU04<Nw=PV{OJ@sUyyqtRB$#b3x4K58UfZ=*IH2UL9#OikDW#y>`2;#1CK<S?kArC|+rWI&k7WZs0*{l@"
    b"4YWsyoB%4{Mye!vwI^-@k}ZNEg&%pBi|Zkn93l^Z@E;ZI4L&9{i&nGZ5Q`h9YIc-Fi4X1L5j^D4t7uw|oJs?T*zRURD#}rM-P?"
    b"{7mB9}%V&P>?b46U=28i!n`kGB~+)YRo=Td^rLtji8(GDbDsW4c4V(_ZDYI-<2$1uzB?st$?-pr(%`ND76PVBZ1)2jw9Xcz(Ih"
    b"3cS3#A~L$ln0%VAw|IWYnO}8Mf|U4JC5Ni-gPCtYSA%ucCmhObYFv_s+7D|ZJm$ZeCJGZmN`r*tgj%@;x-hmtQw;<mAV&mWxB8"
    b"ypcz+3mehS;^v2@UG_TC0K5V)vqp+Cz>Gx>Ho%KGra}aZ87m(^w!GrH9DOO?h<M{Q}^B=Z&S2r#uB3dKAV7_BPmHtlJd{>W>d<"
    b"^lUF4ra?7}N-lfix6X#_gq*<6hfB6l0~+1ImB2ZQt#S3B4}C*`fS9>yTOg5{T6{A=sokziaHms)KPy$5YY3jPl)qpK|3gl;*Wv"
    b"{_0XieWoP4>MyUA^_BC3!d+yw`*U{69@_wP%j{|6M!2hgTlFQ{-!;8Mqve>~purmFESX$ej|axB$+(S4f5=h@CFG;)2XwsZntg"
    b"7^6}-dI3Z>hQ2%ti-J%Z;fVI<px${(Lc^sqSUr&4)*2eV*36g?}NcD3(J+|uDnPlKi5eVqw{Z2F^mSHQ9FEKEVl^3>OFww%Sds"
    b"NmH=g*|6LmmIL60m!=pMj$ihKqCG)iiYVo@F=G<9&e3!w}wv)I69f7<Z2Dd%K?b<^W&_B`dI7c-z>4k=D%7?Lp49-p1UJBAjEP"
    b"72)APyH?zE)t0)-Ies%n)3anyj2Pw#b6s}}Lz^Jlz%#BUb$~jiNV!D^5bWZrV+L}fQ(4%7nugP@QI+Sl}u?3-BK}ab|kUq<sdS"
    b"t7N4+$*}D&;<tqxLvAdn33TvKZL$?CgYU5-a<>p`y6HsL&l@QdWLP;hbAJan<pep*I2yhy<s57B{ymH76*1^*5!-Sd2yaCD7<8"
    b"W*lI4P?@i~64Y`QPl9fm_LTmXVsueB2(UHMs2K8+X4Z$ZGB9*zVEkE_>aObrn6G&IU3@?c9uP-%uNW#O1J!Eg*>~D^LH{Ec?~Y"
    b"v*rAmAQhc?KCzvcayP63SIxA&Du@>}H=lx_VtkM!1j8alPji)wl5*h<v7w^UUc`LBHkEzP&ShNg(Iky#}cPKll-Dg!(KzUDwZB"
    b"szAFu|TCLq_H*T!{Tjco6*H+yIkI~NzURTkh_+#!WKr?wG(z7BL)y8x-~H^7XcuAZ@?V)y)<SAyin)GZ{&Zo)T<}%OW}yMDl;+"
    b"5my@H(1be@TsE_FDK#~;Mu8vI=9D2(j#9=&Ci-b-fQEb$^o1pkL&E<C$sxYRsO)TSoj^?>_5U8zYt>K*kdoTu)&g_^Xo4n#db2"
    b"Zp6Jhg9QhdzaUltjZhu6AX_ht0|(J%4KPcs*6^Vhiv&7k5UnaMmfSmgGG!(2c4_$pQE)!5xm*&JSAa4Q(?ui%SnKw)S$Jxmm!&"
    b"ArPXr;HBMuCm0eGo<9Dj(VTh9W${Spw#nC~HK;XfXN?TSK0fIZW}Y%c4f1rsQ}14TW|Q=w5_Cev^*@cYZkHv0VHR0odLl=?Z#_"
    b"<qh}Fh%{BvA%&a!U7fkpP>|7!G6=dImL==*)z!r&KRbS)P+jz*f;DE*djt9FJuY!$&}#?SGqV>miW>bW{8=xAZVze$P2zJSxc1"
    b"7Q;Z7>7Lip*1F!^{twU@auP9bwvL<sKDXHk{Q#MKI&uNXzgN6>VmfoTFRssLhxTaR9#=UimT%l*l$)?%eb(XGe_Bx#Mr0F$Y$E"
    b"<O=*hVMT(!T3r2(_L#rP*i%bmatwS*V=F*S*D!g0eqiN9*hm_md*2L_{02vnR=uI*c?(4p?ZD#>m+*z<@@@OT)J+D#HN9!*)+5"
    b"0$V$7<6JsE;k)Q7$@k<m0u&LgshZD3RSwJuFwvAyzG7{&Fs$d#7bcQCD#+^2gnU<P~x>cU<+fLw+em*uVsSiSM7ZjkOvkz`Hu3"
    b"oDe|!)@)28!Jax%Y0?tyonQNQTg~%!<SY_1l+1xcQ(K1z{EyX1b5B`LMDq@c9rzp`i0~~1zRG{uAeNId>Yng)UUW8Ah4DE39n^"
    b"{BBAxzz%plgDv^Hy|T$A>%6Wn;83gXhSzgesY<lfv=#zLAxH{k?(kL`+T#F)xRb@^^r)PgOX`mU<WOfZm+sD@A2guvdh*k^|g0"
    b"^}LA?3Oeh)fPK2j^x|RGV5vc_6IMwVgbfyx&6wvuU>ZJYrdw1MslKCXc|)WJ*XV(ETei>StYN~P^DfX$TR3h#lO|t#>KYu(8lT"
    b"%0)QPmqaXH~2`mnmN5DAi_@z&0S4i~?98$BD*$nTxDmuMtowU|&Y&|{sj;%XqOjVXA=3>?#6h<G<adpWzRX<N9R1QeJkJ=aPab"
    b"ib7xC0+UV}Xsj8ZG;7o4x+awbq5K#t4caRJ%=$#dhzs#bZ_qI*rX4zq(6P0GD@?S8tY`caKe80*oZOV?;XY7VCGgzicq2`21CF"
    b"q2)h1uSK9`Ly6W-1O?;NS*yd;Zl-lG_E)***YwR_a37o8zAi%!Y}&Vj?BAwav%~93<GFVy{xDEPCL+4d_UH7at}2NDcna39GqC"
    b"=3u<+LrNcW#%@7dA1T3N<@9c3vRzCCx<2;F*Xhe2RjtKHS~mR$ha%AV;th|B<lI_?kWURpc}#Qpran4R_7(Hr@B1bp;sg1yJ+j"
    b"?P73KFuHa*RvJMNb_zZwiENI!tY+CY7EN*86ZDzm=QiJi^UoM9h+NnRnl6h9%BeXLm;8NhPc{_HIUzoBq+qJ8OIMR4BM1*Rg+K"
    b"2nnUicS&V+-W2k*@7S-P2s~X?#(Cwv}oq;^=U8qS)CawexY*wpAvGsS2o%lJcd#T*TOJSzz>j;&mpKJG^XFa%~b>AMYRzF(isa"
    b"Tq0YsF!$?KuO+&Kl2gn8@a(`mSwhX?`BF20gIu*GWi>$m-dWfY<4>9Z*=62T}mPn7O?gj#~QzlSHDz1y0yXVJda1Z(-l2r-vwq"
    b"?>6S<@Uphon1V>#UC3!{32S5Mi%WHE*U5}Z0P5iI$msLITmIUh>KRgCT6N2T*sPz~e#+f8w*gtYAR5Q_P7kQhESDl?cTX#RfMt"
    b"evij6ThSKVK^k?)2Qvb<HZ`O2+B9A%}Mxth0a8>$8%llI$cJFA!XIu}9bPe=3|)%@v>i?>IQYqQ3-*(3u2^Eqn_d$;C&hpF3*x"
    b"UAenLK~q+9V!gD(;h*<q#>KJeyJ#dC#}xalI`v=+_GUS#_z2%*8!$^(Y5PK^y?7g?Y!KA3QSdH)xS=pkhG4PIlk1g3tf`)wUdo"
    b"Q=gachOoP&+`KFk7{ua~Mj>P3@jrO8I@M@t+`rY^To>XJ}1X|~^u`xHFK-@iS(oVXThBp~5g!9yD?reV;g#9bY1d8CaJ?jUH%i"
    b"BpLQk2=LXq`rm$cCqJH|K5_cN9LKMGy-kV1;duD4fO*@^I8P_}=5S>eThttP;onYiY7a3_8PZE{eYnZK<2`S!WhgU?e42&$WQA"
    b"Pv=v~<+g;@2cDfYCP{vkG+YO}9w}L16zkbD1`rHQt6MeX)#U=!b!vD;Q&67{D?Q3kszRfl=Kso0n&nOq1MEpPvyuvhkpu@VU1N"
    b"<#64TF>b061NV#aV^b;c@xQ5SmE0D!ohLiXDux;j@|z#uUbAe*T^_21I{y}G`xvRzx!&ys|ZHIZ=c`a%9`M}>mfaa4Jvq~#hdc"
    b"TMzps@!#A=oF~CUh}k4qcdMN4T&Bt#mrll_SG<5SINuK^{6m9>dW8{8D8g;6+v><oz+J9d37|yD2dWKsVBfHMa*+Cder$-oRCg"
    b"ZPx9)nu5*_~F)0Rl;Aoq#qq7Z^2v=QeuK8>W#GWTgnHr)VWfRn$5^*huAw}-{H-4V1v$Hg*;g1sDw3%suSfl<+7_bwx1M8Bo-J"
    b"RsnGy@j;>QuWD5Dc~#?iGdEROs3;mmCh&=<91%FM%+{C#q@_cU@1*r=yGI?jVKV(=k#!E1QJdeqR|Gcc+9j`84#wXTD5q@z7{8"
    b"kkY?4+6eu&^9Q9s%RFaKr{XG~ocO1YJ?fIrT93Vo=DyY8Y`SY}^SV2IWE|p+V4Stn1V4AOa_0wdJ{5K;_GS%&D_ndwHYL~CgYj"
    b"x$IV$ThR(N$#2Z^lgrt@XZ6b6w|jY7#T<)Y!E1%ECsxwP}wxor}*HKPG>t3Yu_mKZ0}n8b_2F{xB`7+DAUKN>zg0a$?TVfLgLN"
    b"8!jGO2uq{((u`luOxADNUT3BsG~)HC$c+JbiUj6KaVXdrNJiWvfu9-|8x`<w|p&1L|XEMPF?6Y?pwdfq5pQg$}B#0lpfB@KsTh"
    b"EbxF#5bTpH*m5l*)-l~zE5zI$*C9*ADrQ%G33aRc7+&!y@FU;0V?rE`gwcVwD>!>DU!y7w!obw$iJSIljn>vL@J5D;1Y&MSaWy"
    b"@Is7a!#rRE@z41h9PzLf>}S)|RV_);BvM>}<9t&Tja2w7V}()cv+&0W@k#sV6Q{x)}$&r##of=v3)4m+o=NP92bXTG7`Z>yHVc"
    b"XYIw`XD5$u2Pj;KB648U!_)yzAEsN}Z#h+km5nLCJH(gir<@mQV*X5F8&x=AE$2MOx9*IujjPkr)<JbOS%3E!b>1@ssK`U@x@{"
    b"nLZRf>rFF)2s);7pOZ6N+q5(s+d-(+4Dj7X8Aoy9tM7QlO(cZ$MM%jKhj)zxl?!Aqq(O||r_@mj5hs!FE-zpB)0ws@%;s<M2pj"
    b">|&_{FrK#<6*inUjg=`#~vTX<c-VxtkMzVOBONBH{IMRBYrhY)%ECMT1|>_i~}v#)+WVP>^Nvh2WKGAb{u5WY=wawkzKzAL}zG"
    b"dum7Xd^0JU%&hbCGZL+56J70wa3;-$tC<^Z{Iz~&^PQv0KIk!}RsYpG;G+Dm-jN$OgU^K;~qu5%tvw<5mt<ZJagL6x`F{qXnmK"
    b"0ZBF*`%*{_z@>{Snl{Wmp>UlTT8VW3$aW(~>)dVyhrGuzVV!jEsqwdhD^kWo*~%TC(%axh3rwT4&uf*{4@xSN+H+PRE~;qX|>s"
    b"nn&C<u_AS$=I1SeM2o3-c22UYoGAFKU}rnl=|OK_{5>T|TL5tz>b_mNH2Z|fdVNYH9H|{Q)4Y-E*Rc&P`vQsT)?cp*gR9mmZ-*"
    b"N!ER#Avw)ht*v_^4k3or1-t+UdsV{`{X;SV!2&}@+&w0DEtii3(CzRgS?EVr|mc-di`V80p~Z}QPoJ=9kqqh<uIL^$2H4P90pm"
    b"(+=@u2RX`6S@8J+KOnRubna6GQ;Zh9&PozBy5I<SB1aFp5Xq~w&O<-gl}?gqr1+-tiSmDDk=DBrVwTuL?d8{0;9=`p(=z?0<sb"
    b"4W#~XwOZ1p)t8Gc@ocU*!)*icq&skKd_1WQ6uovz=`hrAu#oX@MZG??f;}7P6JxAX^e!x)==A&-7IRf@vVin5fPU0&(uw=2UIo"
    b"rYC?W{{Ks+-Et>^Ob9%Gw8h_CeYCZA%2Iu+GUWW{&V@G7&KRcWp%2U+l@{64CiLS`MiB{E_93c17sCN^1S;He1r#OW@C|6BDl;"
    b"q?Tr~&il`hM}b(cq|Rr%ND981hIamk{Z~W9&Z5^l>s(1Glom~`H%thq$=!?j*Pis$3a2%?Th>)^m=`H)mgT*yNu}fv59e2^6(l"
    b"k9@6=gLAw4(E1}VzihHSSIbd$4bF**)hQnGCnv8lw$?ezXup(o8hjfH9_t<AE{%r=ejt?6Z!MUEW(FC3uK<Y@Uxzz}Rl+Y@bc3"
    b"y?n=C_RO{hKv@CX`2KyGPyDoz(DmRzITkM-#bj?+D3Qf2bFDLe$^z{bPk&Tn$U4QrR=YgPy}ej$=cpT1}KslAsaqz?A=XE#QEM"
    b"fcg&XpLONi)n0ytn3<<n2?yT?O9<|Uz^OU}u`1<rHq2&5HJC_0;W@+^L=2~B!+?GK1D|98TeOWueSs6Z-Tqmo*n1HH6nDK~>R@"
    b"ERjK&t<WQzF2b?kFii@nEI|4-)|yw)@#e(7VHPTfmeC^Nc;b<*n%T?buBqbH`(Dv)IQJsUddIR$RIb_|P5SWE35{nNmeZ&prM+"
    b"?dY_@G5{(feAy;Xo#`N8C6J891AYom8)9ULSAE%9R2Pe6X8Cm%&`|>L{Z(F438<k{8VvRmPLYGsP(X$%4u#HmCt&D)-xFPcqE3"
    b"Rx|21APMaNNc8^C}mNXw>={UG4M3ol#+HbbC?W&djEGaP<&;s40AsjZc77)>g5N_?b?dGCfD^5b{c{=K0^NdXx|P#DcWvVKa9v"
    b"k=?g{r==5<%8Vs7C)A8uNn7lo0OVPB5}js&Xz6|@I0RO^z*kC2(rCdb9VC!T4kPf^&l2d`^#SHuBi?>b^?xRf+PqksSvf<FG5h"
    b"Ko}mCCT&+g_4m(FxU|DH8<jaWQZfnvIZmjM{FnD;eqV=5mH9gnq`A|5(Aai^9YN?``x1n*i6OR5)rFqrc;M+4z+E(i{9945cB#"
    b"BHBxT-^j{6$pNoBXalO$hL1D(BS>bcu_%;GL&=>jrtjRsUgqn}p&O8sn$oTTu08fo3|>!sSuJ8yr14U%KzNq~NC%P%(Zqo&3a9"
    b"gR_fj+Pc;&jP7n9%mbznaQe50vcT9K1x}7uL3kBHx)tx{ReJx11MqKWq*2v}r1&)R0*e+p_3A`XbAv5L-Os=#Ks_o|1osXP=YI"
    b"ax$UKRk14AGOt>v=a>)&iL@&EkcTvXPYzhyzuL5Ejgbm`<2HZaIP^TW<A#mi^P^%nfQ8gfRx@9WT@L^ZVgEgc_WOG*ThY(~cnq"
    b"*Jp;H4fNk9sbM>z<yx=e(wH&l9?z_Ux@6bs(ea~dK^*R8u*S~phYX(K5M(GJDyk|5#&8Jjl#wGW(}R{OVV?Su0CJ$w6TvSt7G%"
    b"k{!$gfinC;R%@XX6NpZI4vv8@=?p)l@UtOyj>x>o~q7%Kq+o5Z#V?c1TF;c-!k_Rkd0%P8MC4{cFvz&0yO%np`Of|Y;Dp#%2jl"
    b"iq-x~3Mbo8#cDWo8@PJRGEN?3|Un1TuJ`&rkW-X@R_*+C<wkxTW)5N90V#rVs1?XB%rlc8r_~1Y-+U`c`vqUWw6bbp%A21*#b("
    b"^KDZQmkkdoo3rQwXjT*3@I^d+U@8^yuTI?fSRfZ%Sjv->Z9K2)!Kd$gqebC*Jil_D32Q%ty4H4zDr5QHh)vOy?qEm*ksXUGiHV"
    b"ts6_+S`-$GNGz14Q)(?Ni<%`4hynu}+TSa?Q#sG(!O61SZET`gGEd!*)|vFb=P(DCXN@WP&K)TDxW&Uyep0|bsT7iz*#ql|iNF"
    b"`Cu8xT@eYBOAMp?_JgI*dB(9;`w57L80Cnl(X^uV|>;a!7vg9D&9edw5&Ge%>?1`TMTEb<i5AgYUZPp1JxZA3mMBGyR8#%I(T7"
    b"~j&{~53v;%MLF2q50m~u3N-8yJiEo{A`TXq@SL`!Lk0JpfT!nAkS5DHaObW`5tAq+W%t2-__EBfo!Cs?e>W7>`0PVP~4i<Yix1"
    b"nZRng}X7U6a+?4h%Uu6j{;II<btW&X8ifF?cKKN~Q3WV&T4a>a<5=vinP_Xf(1J*ITCZ(M0?lg_I;%hEKZ-hypj}Wz~j`aCRED"
    b"S7#PtGRUKbF(fU&b^EyY*FF!}SJzO!+OJgg#ony1Ls9)%o)$*v)8xsE&Wn&NKihYQwWTQPAm(t(aS<uuc-kdxb$*xX4SSRG7zf"
    b"aC7;lH!4F)0n;+`EL>sotv3M@~$CB49~eoJfv@N@Pt1#xtSFuznC=h-<5dq9NzespJAERwX!b!P|CUe$%K8u<fF*UsEIxnaStx"
    b"~?HAHO&z*2gxo?4>mEodM<_v@xAu3CQvW5G&csuYp!PKP|%ioHdE;h+Z^RJ5K)QZW!6_)`>8Vgj^8NL7ZlILrPI;hHos)H^}I4"
    b"@r)x{Mhofe-@QB3)cXgkMER=1Yj`=~5J{&)qVv%HYI#=g|nN?!x6CZXe`zBDIwVq`1jdJ*BD2rMObkOhR+%N8GrRiY-hMF2mkZ"
    b"qn$IlfB6#(h(0|5Q!H73bQlX1zA(Z^L(e>sAFiOmONnqxATCitwlEtn5`kSd*xJ)l_%-08p=itpL}kTZtobY)GGD)VpW6zjcTf"
    b"*mus@AwAk^ThX{y-9JrSS=;p!!UXB>I_tUG7k<_E4^LEJQfDyrcTiuR!CT*gArH=5xa&=gk!M_>*+inNin~5T0DVMw`Qj^RSy!"
    b"W)9*2%^#q0Vu1$I<?jt#<{<f{LZ!6e(^_|<wk+C3rlYn4|#%y#+OD8$dKGb`4=M$C;%rfuA5x~`lWe1Y$p7G3X#S0H$^9)$gPT"
    b"IbD7IJbDlT!c#a)TZ{2d0;SU6qP+z^{X1{+5{<?QrkDG*t01+B4*8`$2k6m@92G*QKCs;?n(z;*u^>4{d7kq=py~@LU3zqL+AG"
    b"P09so(4t~cm!zC6w*mE*TKnMJ9i*se`Vg}~Ev%;B1EM2<}4L;fuLb1+1rNo0}I*hi3PG`^7(#wdY?eo;(Z9RE9-}0!x7%6=Ri="
    b"mcEo}C9B;lqn=ZcQWb$M_zyC{rKD=JyZ_Hn?@d;Zbv4O&Sdq<+0}JSM&DlJj+=;E8?LYTheY8e1#mwp5bVpR!C(A>eZSy*GHlu"
    b"nLDAq%S!PvHR|bJVZJKyHi@<DL(*-%xwozh24OQ*sRcxHYEnDra;K5Kl`b0Cyay^WM3v9&VTNb@U}{odS_@wc(EryFNl0-eOB_"
    b"`}f+o>4kX75i;WNNX;q9!;<LsO{=jK_OwlRRFpJ6nahW6E`&WI*T9Rw4O{jW*Eox!ZdbyQu4AM@2UI@@jcrk`zc^iNJ%__kBD="
    b"nq$CT9Ueu+@QO$R9c-?iHHtvK$Qb=!IVr11n96SR7$TNM19mpIn9dmB8^^N)gYa3^uxxgTk<=5qIB~B9(CZkCLNt(ZxmupJFe;"
    b"~KHdz27ljEN4@T}RIMgwAini6Mxh5s4kIp(}&Q3vSZqSHO@3^_!Y@Kabg3`MOd$U!kSz7%qp%P4gDzNI>Lyat!G;8eBqp`-aXq"
    b"G>2l(Rb%j8+umGl%1;Eka2Td^q$fEFvUsNu02$9D+G&%^iDWCn92Ja*cDF2WL4H{@Mmby2`WG&b#J(D}`pUsFE?~ilYk<k#Pl5"
    b"o-;$)#BF4h0xPp^7Yl@nC{-y*;cp4hjX><8XR#RUEn#nTIE+Gjb5$OP;M`oetNt0x>%U)}<2J_gH$Arv+0lht)u}SFh$E$~F0*"
    b"bI@cJmqFyvZtb+Wj7)sxUWH)$xz;?=>ba}VyT^DRm4o}IvWL`y-N|5xg!oa}GRLIn(Zj~5eM!9=&D2A9~3Z-)(3vvX{0-i2-}m"
    b"szEUmb_-=52|<8hPAd^H4=a8?%h)o26A+8M{<)ATd%fxjU40A0D+c(zQ64;_-)K{lXsaCN~vl8Yx;+tRtE~k9Q9dI!c=NBYY@J"
    b"Lw*HJ{x8A1|C|ca_tUG=u(>_jHrQhbFj_R#3!#7M0>7p>!J{5hkoJ$k$LRxAm6JBOh{Idw4xu1&O-`x(AQj3Gc?r&Hb2Q{|^K?"
    b"ZZNW85A@=)KDIqDQkXw|8wNt(d#$8P+AAs=o$3-<u(GgQLt&m%#dRyc<7yR4uypgaXq9%c0f{1Qe8R{%tR9vlZ(|aMk&n8h34D"
    b"=eo*hbKFh3j;b|V=*yX}ZMZc%Pemg5P;Yb_)YRZtv=0ouEnm)h+$lZ{QE4v^uO3BagHu@iGzwORsz>6Sn!Mw1ulDvh8&|box=~"
    b"Hz@A2)Ca06spCVqz}7%&PKT=!<Gj4JU7?pg$@v}zHxhxqampXIP$9n{B<X%A-Tlq6{p`0;7GmDs^nc&l|ohkWazS!U%?GiC6Sv"
    b"0*<U>)hs2ubuqvu_7q9RsK=h31bhR@?X1vwYk{}DCYiFz^Erz-O&t1Y1jVy-wF@ITaSGAKly=mG|L{v^Vd7r9gtag6hKR$Q%@G"
    b"HXhdV`UkuI{d2?(B9bkQD!q%?r=;U&CxkporOB!{xQ*i8BbQ?qLIf|W!`n)Z&D|RBKDcO|kf9n#q>-V1SieGqeF)5u!a;aLXp5"
    b"Ni{cJS<LsO$avo{rZm-;;FYJlmoqt2KD1Y`$^VJG(*>t+Haj;7XL8e2aRMQzEyM8v$vKs<E|$P81;t{11Vp?g(~gBOo0VRm{_E"
    b"^(i=I7*9vHocBi0I?nPf4F|QjQSmFTb?e3Q67pcoI$&cDNv8a@>dHdhv<#C(I`5Qv_<9O!8$cjdjajkws*&=xL!32Tb5==Pbg@"
    b"kNo$crwh&j$J|DA32g1MhP_azs@@o^6gcYz(seSF)VRDu9W71CraXR~2kHo!GfCrfs12(WLx+iE96WT}Z|aMrtPHB#=YBm1@(V"
    b"e(%>sT^$v!H7AjF&<+4mjn+KU}?Uk*&(78sO^NjEZd{*;<AQ^cS4cm<J<^8_!pI#nS&_{=7utMsrRhPh4@DEd281RML@y^lAOQ"
    b"JO$1j-8Gdg|r=`^jiu-kJB7C3yRj0ZdC4~L-Z5MRa&IHG_;&kp2O_K;_C%v@Hw)`VQe?bTBdINHqT6zB+Oo2A_R0(&G2~=u?t*"
    b"R<0x$931dKOFPH#woooIr4o&niuMmA(zBROU(;Jb|<NoXX6oSrDK|#?L**_-jk%>=HOSmAFf))Au_3?5@vLQasW}3ftO_&u#aN"
    b"SIYkcWfN#j`y^JD(PP7s<=bhqrjQK0Fw~?1=8u8*AL6X>)M%AwpzvXxo9)Q<ww!AWGK?iz)5o^2Df?3s%36a%lWP<CRKj{zkuK"
    b"rqiLNiQKUCwQnC&8?Fx`TKnyx}wj=(MpRuk44s=-*d3C7D;$INT?*M6FTE%sO*0Wv_9><=BE<`@g;wf)7Q^Q0;0=*QTjBTcJ8a"
    b"NNcVMg)|J`HkJ7xU13p==$3Y-%?rHP_)iH^7^VGN!6kA#bKqrG!pkVIKeFF15e9LKvM^;U0Uk{*t7GV5=P6Pu7$mm%eWP)z^nd"
    b"ZP9~J?ItC76Lgq(DwP<L8p!%c281vAzat#7MI+FCNXx^)lSe<)3ikslr#4?PB50&qIZc(0*M>M;XkV%7bg#%JS%09NGRa@3=c="
    b"KLU7V{5Zs}?AZBLz7>taHy`KI>yVFe8tOw~w-q#waAFtk4dr*1fI8caLD<(tWp*@v81kBkLF{78t0Vh@L8&*?OIPh+{eC78znP"
    b"u#(4Ex8p9;x6&3Vf4R#%&}I13=<|Quv|?m(i9L4>to|@bqT}|-XV2xU8n0}ar*Zc^JAJoCRgh~`FF@pH4tUeL4t*1|wknS$Phm"
    b"HJIx&yF?A^hJKl#44n6}l?n!xLzl*WvQGR`i6hf}JIgd2^yP+$E3ItruHrP<3X)onyKK+?&J&Kh}p>WVWewD;FnKDG~zhBSg8J"
    b"Ld}&&RhP|ReDMvZjdP>3%mHObr7St&X=B7rx!fNEf+`s_tamoh|Swfa<+Ryfd`MFRQNiY`yoT`B*M8VVzZ)#v05sZC-QbMr;ef"
    b"%Pc4r-*iPVET8k8;R9-;fRgUWQYfo{&N4U2E1lj*(xxn-~%vUDf$(X#{JSENcN_Nma?dr!<<IAE?ApO3!=k>F7AQccY#>ws_9U"
    b"3(P^E4e@-KUU6eWvzqY8hGwJVs(~4gZ*{IS%h)IQ)~w7U;DZDeA3ehI^<6vSeMtD7^vEvyz9BTduYmmXiXj3xkV|a(gqT2bVDH"
    b"#7SlcX?1QxmNr`t+xG0Z({p>(tX5ptvD-b8`#M2aBh=xntHZAEk{sWTgtN@vR)(Fi$lvH!ds%DuUA1L47t7?^yG=Xu2z7oDhH4"
    b"OHgmkTlI(LFQ9v`ryceRH~`&l+#Jn$qz9qT85Dg}8^4m%3`dezirbEAk8-ypu9roThqL`?arhS~2=gnf7R3LJ_9_1w;{Z9c5_X"
    b";4cjvupDS34n7T^MM>;?!Ve!NZ(h3``MxE+f~i`$8rI0ULEY79atDW*Zb5-6OReCqi>Yqv5vn)rlUk{I7#xiZGg#OsBypUZL7U"
    b"O{n$hJRzd$xgWDjKetkU@e@(mIEu3UqFepVXi(_tzF*m&S8@;v~YMB?cI-X7|^ucVKga_=lNL7>+vybC_yN|%t<{ar`=-J~aCF"
    b"5hTSz|+Q?5g{^k!9X$(rQ#Ka#h5{udTpZ%37bq9p)xx=ND$MumrvR+G}8k0xw(QMx<h|zVBB@6}Du1I7#7kodEOY`^ieT&TXa<"
    b"vXF0VX+DX(;}LUrE2zY&HmTYgD^*f=y*8spGxMi7tN$U6tZmqh;a)dM?!p^~@ocst_r)e+BX*XXP{9i@dv(Ij-G;CziaE>Ain-"
    b"KRZxikv{C2$qY24_v8wK-6=RBKe>muWG{0vuf`W0e)u$1{>J8Wl1rLhky&ERPNciSWoqj%oaYL7rtbaYxKaAMXKOzyPCPR^;=$"
    b"do+G`llRMDVOy_?-U2;vpGcCE5EjV&XQ(GgBi$bNP|Z1rZeUn$<TR_b+!V6!>Vc(AHAb;zi*GIu%+M5mj;dhh)z)~-;yyp+s%@"
    b")OZlTA-c$-9^FEC=zB<E9Q>)(BcPZ4L@eMpVJ(#aeq=8w98O}OTgTI0TV@~v)W$D}1XRR&;2(fH@`z9X@-0I@V=mB}UiokZ&n6"
    b"PSM|G8WkAjyiSX9O#}l7B(@n-FdjVehb6>`yQ<Icu|_q0)rYn%r=y3K8+IqwI$6u-c=ejyL@o*LI4d1?bD{J^pt*QzNyx)P8!W"
    b"VCYQie=<+u4MX^WxXpL)w|A!Z{){~hPlpg!^gFlhGE!@klCx1w{^s05LntfuZV~-)fx`=P36A_emv5gDbmp4ee|i`)h*jtDIt("
    b"BL3X3w$Yp0q|M>f9-g<l<@&}vAoIV#t&n10~A8?eiOW938>vt?wUWQ<~#l{KU;;esj$U?9F$%*PGl>#(e&uH7;dWDf#=<^0?nA"
    b"?21_#X*+!H=BIxMxDFb*S?#Ta&#nKDPDz%?$N427o7B}2F{nEJ7?F0b`W-4mcUQ5ykiqq*Q9?m>zwI<-1+DbUJVgNoAH5oXu!3"
    b"b(}r*2{C0J)d1qPI!%^Y7zN!O>i4oRBmJgrG0c!%P{FNtQwKCuKbJ(PVQ<DcxwNOCYm}d!xoiRmg@RTr8=c`%YaI=d#ak6%qrm"
    b"fU<>}p?%vT}3;ZdF_3+%>?J@Yk_L^bn;bin0)X0#<^!8j)&|)^(Rz<hvy=$Hp@^C+W{sx5nQbN!#kTUu$Nj<ZZ54x;?snlQ6E4"
    b"R|ky|sMlh=6NP?;)k-7&?EY=Bv#K@LSE%y(BWH=JMs0s|s2BlV;ue3$PqxIqw5rj+zkbxLK~6^yuBt4r-SbBIx=V#+oBq}ygOy"
    b";#w)KFQ|6E(KdewJ8C64^$jT}XasGOauhNNN0AuSJ6INm1i`H>&8E=fQKsJ36n_-m9H(8N;QdOHH9<)sQ-ss3-zpoQE^Z(FG-j"
    b"~Wk()Du_jp5HcbL}M%2P9w+ZN`H2C5U#$kcmG{mO|;3DfQPfbbSUM+DKhp%4`407!14Vr0&GX%yWc%HaMrbfO<eI7IV{(Ojz{A"
    b"KdbXCVE4{-*gW>7R!o}#Y2_dkRHLe01tcvy6x^{YC4N{1~6|tTL3|)!7Wr7u8C`GLfl*7a0F0azE0(zN_fi^+RdR|4Ykmk|yyB"
    b"D73@f1}o@9w{u*ZQ`GIhKysf1I7XhiKGEbml<qfky~%r1|uGP^4!c$Af5723=p?{*$t$9R$5|g8>JuQZi^@SXpEb|2#(jpz!)*"
    b"&ed#G2R6y?YLl4#++Ab_>ynV;Eer*B;3Dx9G?LzOQ^9jYIiPh=kLOzHERLR(uTCQ-oJ75r@KcxapZ*qNwub%vCp%i&?|abB=#V"
    b"kCaz_PZwRM%@!d}g#X9<LY|I;bwl`yM)@5r@s2xrF@)@)P@5O3@s03O8;DJ2(S7gAObzj)nQJklb4b&xFH{c81P5OP;GH>0m(j"
    b"u~t~bMNh!->Gwke_8eXkZdO8_?^ci6tX(2r}WwrqD-c;XVeD_J_w6y<%pZsAi(8c16jIQ=4O6Vq6dnbKgBevmhbviWdD@omH_)"
    b"J_6B!Cj?%hA+u}uI2=`YXWb{qr8oruDnH4rG&CBsq#yhOztz4pO>H2}k_%+MNp1Zv3$@J_hx1*DKm>iG;82(~b#Jwq~r}mh9+k"
    b"NefyMurC%J|o>Q5m(W0jil;tz4|h9M4lA!0x^L>v3z+4OWcKfmvM7)|$1<I-27gN(^F(uO8T227DIW0oN*@*>AI7Z%^iGgPjZF"
    b"sPQpTovxHLTg#M3V$r%i@(We%=|1|K68}|Vk+-S)!i1y}XQzf(`gNqm_#^$jwS5;ewI3B4Oj-`G$*<DJ2V>~IYTtuWh5F>LzE0"
    b"BsbR1o9RboJ9%@_Q3A5i?T_K2n1XDAo1vw1q`UAqm<4GWRg*QMEpcVm-+N(G|4<D;BKf`YFTV6M_JaB!i4wN5(UJ<fG@6xCV8l"
    b"fD~2h6x%kF?{i?3Z(^n4B4KNdPv3aq<cMxPUb+NKqAKz&JbY#usu#&kU9vS=m;=l_h`LZrm8Y>n4rb<2m#i!?sPDkq|UmKbUuF"
    b"u(6-8576ggd--sFVFzgv-_rpBVfj{*=HKV6lq-`aU{NoX8MD(PZ9pVl5zgB19;$Yi}^<{%-OMO}G)Wj09rR-savh)*on@m;ln)"
    b"xz1=0uzTDZLv8*tThQZzuWD190eFr3n?=pPj(HZ8<uRg%cTQN*hZ}$o>UYt@dUwuK8<NS~F_%5x^zQDk@ULntFSb>;idf(T{rV"
    b"m8`;ngDs-FTWwT)olU%YND$4?T-pCyXf{mUTkVcN+l#Mrs-))p68|}5$=Y>AO^jiAr|7NY0fKr5Q+M{}gD8oJCZ2Slj4lAp+n%"
    b"J_S&ydkt?fu^6KIU<aCc6WlAhTT(xuS*nWG6U{`9Td%2lj<wbbg=sK$<~1KJ%qeZ~kYoh{HF4870eAhd~JhAe04ri3_0J%is}w"
    b"soEZ6Pr=rKkR`E9Z*f6yuaDEd>u2gStLiT_DDD0h7Xp83c<5%yj5p-O3ACX(t~RJ66T>T9qY)i$mm<Tu=VQ*tr{1zbE-5*<8QV"
    b"_QNpMJ5V|5NFE@oIE!ki{kMVcZjESnCV@~b*g3I^qRA!|jMs?&-!;V=S7Zpeglr6(01(}^5S<^`QEW06nnCI6SG^h{=Kdb;SBn"
    b"^yCN@(9=077COq!VUUT-4vfw(s3mO{WIz5yYfP#~w0mJd~Vf?7<wXzK-|YQwba$6cI-i0qCF|IGQ^!QmnQ<Ps84xw$)}DwLiX7"
    b"me0YW41FCxXyd1Remd|oPZ3LeY(Yg4a^~uJfqKurtHv#@OTKMj?h&8co8qeVD7tQaN%ZP*%@omQlHYAEp3+QCY8`@A!vi1JirH"
    b"|_&d`*sJiGY}ideAaxfy%<?39~m5(mrnw^q}0Pb#gfhcclKcG?t_W5y(^PwukI-lKzY+Mv0KfG1d|gIG0v-wsdq!aBo}vD_XD4"
    b"T7LSMLmB_^~3u1mj_9!&N4mHBa$M~X)EHQ<J8H}j+zl0XHu~^H$!dcVXj<D@wYQ^AQi`+41SV_V4SvjED_oM7+Ywj3`UaJRB8g"
    b"^w-X6~3B;3}n~sjmqUFcmy=STXx*TVr;kQjO506{c-0l?wU3D=YyMz*%Yh8Fhe_bu!kX)rk$NXYdv?fC!aDH@r9X|M?MaND3>R"
    b"ZEsqnECIrTu!>>Iw|b9Es?o#UKh1bhI?dvp#-xfSLP%WDnUq`mX<<+LSdIX4BWlN_SCC%v+L9Esw{soe!8v%pQGcDpJu|wx-p;"
    b"er*KSga6&8dqv%WecQUynrD!IQK4_Y3Se}eF4~M~#L{7@+VAZ)>!D|nV^@=~B0|)G{Aow%C(}_P(r&;kuI)DjGSlF{wT&_Nd$g"
    b"LM_m<qeYP5!Nbl2;HtnDn>k;6s@h)o<EEM=|7qvElr6LmXB4~1jYl?F&9$>g8N66+u6tIDU{x`x)Cs2Qucy(!-&Ygp0>#f8MdC"
    b"SmuQG@q|MoAPN?g8c1v5IcCq4?Sfq12A(Ga2?o)ovj)2X^0z6%GtXz*~xhLPs5c>WbB7iz<PM4JBs=QZLYV;g>VosZNJh4X_7m"
    b"cU5^MwxiguwKDO@<7O$0h)p?`pW{NVk(>8CN9sWBFsXz93(1$vSDcog{JIgyw{kFUAS}dF9d}ADLzs}Wm2lUq+VX^;ewQAC|>2"
    b"cNnwJW)J{1!jjKsTjJr?u(9d=-XvFi8UjqQ}^6c%$VYdX-EZ-=6QceX0pyC?EJ|X#hV}pSU)aHVrSBRYg_vF*uq$^zG<Ec)nit"
    b")2~&gicJ3F_f;t%um2lY4fq^Y2DYxzB&2)mq}^V>Z1HK*Ki^I~-A)ko4AFAeA6c7<%0~Ms{srxX^?Tm+ZBbp2_TBXHPm{`1RO|"
    b"pAW2ZWvy@rhrcZx@Ti%#Ynn?P_^<Df8s%}B=JArcrQ2wrSNL7m3J5V<oNxt!Hv`FZ!)+*}r<vrCBjtaD}Px~xQ;!<}?+12F;WJ"
    b"-3m+F-*zzjs_FwfRm$y)1&LQW1*XqbeetLs%z!g4xm7?e#LxwX{`DxTpI#yc}3AY<PdN5n!gU*;G&>8{;SadbXyfm8#Fs=?Dzw"
    b"1kxVJg*u^O_t90uX@eZnYE2CEi1YBf}0w|@Ru#GS{st1Uf!oQAAz*pa3a7pg$LUaMuySyM4^ZsY2DRS>Ut4f1IqS8`Iud+Q?(8"
    b"a)V5Jx}1jMC%iddl}zqBz{)8lXJgt+Q??M?IB0BhuTXDk)t^?727A^*ZPbp~{87^@AJ$F#NCCfsN)qa0D53fY9=-6Q9v&=$YG<"
    b"R+2hK$-r1J3XH9BI`~yRvtF|kela@cZfxr~{B89UhpZhzYZuD^#P0nYhK&34Yd8HyrapQ-hUE&|Z{OOp-R6ti*C)e?yw&>NGk|"
    b"I89(P6-#B{SEkfv%(a&28B<s0i^Y~iPlwVh_VM?kRTlxG*aI|Tlg2`oN&Ev{|iV|jDAfQ2Hxy%i;#CSP22(YWSjx0?94iXBxQM"
    b"yuH2bWihjZ2`@#r@%c!GRD|toX>aD3i5G-{9nv!@%EN7C_Y|WhDoaa6c4lWzGlTgOfVE*UKrT>q?e@5hYd7p+JXpPb|9Awbfhh"
    b"KWcf^3Mga2buv`90#nU^3d20>;2N=F)vw!b?S9KrO#WEgiZP-xHUME3NqJcNDrX5$tY-Kl<3wArI`r<S+=`srTa^|Zbh@h2duJ"
    b"a9@E=Ok>0_?Pg5TT{wwL@6?!H6T<)SNII4rCr=t@kA#^(sY+HPnMS+ICJ|{%AhA*HS%i#TIqAzKa$d5V|4XBb7D#TR%(rRz846"
    b"c!x(bSZZQM5!Y$IK!BrF;;Jvw>a?)_9Ch6k!;yw0-K@>_fUDa0il6OxLb^c><%E|Da~H@Ie=tAV8SQ8vzCg)(5H%TytnH8HIK3"
    b"QMxODd(Sogr6p{TRnk0IHBKG})p+CzntcyWz!V01~Y${eI0Ty*Bw^y=MsMfL-!b2%g=n#$NwK)v9X$0jFOJ73beQI%Ifh|J_q0"
    b"u8mARxe7+y$!_~u{=FNI_nr~LldtDD(Hl#%iHgSMv#OH_-z_=W}}3BG+S~)R8`$lT%JVBW%4P}(7l<0)+xU3&1AnpG?^(qM2AT"
    b"~II7gj->-D)=J}okQR7+YwQXWUJv#<^>;Za5hZEEe9Vv}TDsiJ{g)05=JgVs*AIblEy0armk|ao?s00E<<oAI;V&jiBdwzCzw!"
    b"5n`BizmO5MeoIV)%}U&?X!2`F)C1vtw?f6#4BtJ4y0+A}2%|{Fn-<nvOW|O-#B>Hw(wgTNq%_>+J^g9%pAZ+ogm_#%d2>9EPYe"
    b"t~$H}Q)0T_ckD{xo`u0LWlg#R?M%+SeRXL_Tk$p|4`<d!QJ-+nzcWG9t+0C2UFWesiM4jpWxsA6e+s!h|FaODS(&~(fy?lsuO5"
    b"kT&V<w|efX_wQV5_j1)cP~+|ja85kmdH>b$?{nhci6n5c01h!6zX!mcCNh+@sa4Ci3b>+WOJlxbH`szAfsuVmV9i6J;tad{?LX"
    b"PtzrKse5bVvR^EsD%~3R}4iMfG5?)k9_ly_ylrMW8OlgbBeqbVCOrR3Q9N4A<DW-?;Dx7yIhQn!^hp$a6bhKmFm;2r{UbU|6G>"
    b"Z4>DS7)!&^E`7Om%?#y0DsD_SZAjZoaK5LdGXkE<-{T%ni6JaT<@?^0T|H!FtHbj`ItbNj=iYNI;k!ub?lJOmhdl6A3>l!mq`5"
    b"#I0^af^86qRr3TCd7f{HG)CX^Em-z##^Dd*cU5L;8-6f{!hV!f*&{g(Ion@z7t9j+gwI$k*OJ{;<*&3~%EOOq!L4PZ>5JIyKUY"
    b"#!m6luuOe!?rZ9E^7KGUTC&>*ZbNf2*5j>X(!Gi&GP<KM7)Q}jG#~2Bkx}UqyLmEhv=!on3nfQbvCwlYld^^%gq`r05`R52Oqr"
    b"lcGRt>b$yCTp&=NrBuQa!|J^YK-O{Ef&u~b^WgG%b@+}R6480ndt$(F16wFYNx)ub}Uv393N_j^)~2%{y|%4groBz^LTJ+zYM%"
    b"XbTn+H1=O<G7!tvdgogobG!eA`NSORB=9~SQuRu0}C}pScP~+PoKP<9~{QUmL=6^P+&oM4Xy0A(R6LyT%0y8doaS*@eC$QcQdo"
    b"qdj$ku+g50v8PD`Q`{bFujR`34Opn-NpK>MfIeu}V)o~rLB(Y^KvV&3(NnqsMDH^X~nW?+|g=qx8<Jy~ZjxJMN^RNA2xt;~dS@"
    b"8NwsUW2rUW4FaSJymg@7HFxeq8Cx@0iCmk#_~(JHuP-d<R=RdYYz1B+U5ol`{0yTgiqLwQD2peN6f`pN_5GmS@sT6G<QiBr!W;"
    b"fm<i2{+@1KwUA>3A2#5yQsxQINQ_L*X!U+gxZ#qXEm6%^E6pU%5UTkug!7rOXcXbk46KJdYd%uK{W8%Tqj`STOpqwO>`wCDIUC"
    b"lZeKNyr{Olah>(pS4AGdxQ`x!;E?hZ;rrGLGDMhiBx$pP%#c9keECl+rjk#y&9Gbmrt$82000FrU{1iecM6V6ST#B_a?KBykBz"
    b"TB*;)<S6u#*4_}O3*y#C()RkJr?FXa$pnug&Q@WybB5QT2PlS<gccC<lRL&Y<ZmL!1~2Beu^+PSMj=Nd9_-JvENCRe1h@4gP@f"
    b";v8HUhRUz$Bw-V&;E4RkDn`Fw+)EjANEbJ*LD(-$wpKbx%ML|l``u+&y=o82#gzGZ~Y<KTnA_hh>a8swErt=t$fDyTOETMB<J0"
    b"g^VOklQ&dv%=0K19j)v|mw!?XZ8D^d;|}^F42^4U=1xrDBwQO@~fqwv>YDvMML|DaPsj%d}r>=k3>xAfDQ{>cqWN2tGBf;hpR9"
    b"F#XeXDObsh(=_D~6I$`>ic3S|g&F!3<+y7`rwxN_{PWBkyEcjBXFA{f8uXrP`3}%%bUk~dO=Fv<Vb9jgIahW!PmXH4o;?I{VHt"
    b"#BPeg2Y@mAQ*6QMqcxyE9VDGW<$+(`{oWLd%-*{17T<k)vet!?hU3uar>e(CIqQ<+3t4w?zFW!UZ+<KWj?_2lihd~Cch(U)zW4"
    b"Q!w8%M;CEo2(Q5joiUy0++Xkv|<@n;&l^WDvp+d-x2*YwVm*xZ74`eBPNOGn4nj)J$piDuG{{J2j9S;BFfbMOh9$UMKBOpOAXL"
    b"vl#hFj)cI@+%rBK)%qwgM{?Z{Mf-zp{f{K2YPW2TaB>yQv-9dK7e*HcW(D+Nwhp_bI!Yj>nC+ordO)RERerBb@^|g;$52;+w@;"
    b"-TNEAcga?S=}oBN8mN&$~?yz%|tvM8=;EkgC?{zStINPwS<aF|W~0AB|STCtrU`G)1h8zky>RHc<4X-Idf0gl!*--o6BVA}OTS"
    b"_N2`o5Z19lv^c6I|GWgmysp|3kH*tMwmHCU<cVYHV#p-PC#&V&R@Xl&Mn&vaimtYu+-pN2{tCE~jpaG{WDoWnx_BuhYFqM`viP"
    b"1O|E-^mq-z_lr~X!bh)FJn<u9`}(N2rT9~m*E9xY-KWLtc{t;lVPn(Jv2R7~66{-8GRo>rX2LD{<e1}^?)O^>sovPail6J3@&h"
    b">Ilp<KOqS^JnD2O-^i-y#y2z3D$vSLbSEep^;Ya{OEb>ZoU&|z`zBmSUKH=G?_EcooltuY{G|w7s8AntHwAcQVO965b55rDCK1"
    b"kNJS=ZF|UlY)mm?lJh#Y25urJpl(`7K*8D#uDpOhMO3v+UDjso2MKkT@Xs!lI(>wBy=7ndPA~V#t7k#NL6mO+dg(_ew*v8KO#&"
    b"hZYG@G(_R3(2eg`puygQtMQ#IcPT>lY*<k!JR5iD9c|pGekFF1Z_^%rgru7VUGu4Nn5H?~rn$dd%7xc|<|O_Hu{+o9CCa+H9*x"
    b"L~b!o2jmJk1rn)a$eyayt21~+DqBov2QcqJ3h9Z`35Me*y2F@FLO@A-1q=?3b!}MU4-#grmCKR&(yj}B9yWe%2gtToz|L&+@8M"
    b"%>_dPe?Ieq7ejMi<PhE+hF-yp`9v?o<9s7W!rZ>i$^<OVsBe{x6V6uMIs_@Y4t+TV+TlE|S)mGhWnie7q#3t+re8F@9?{NCalQ"
    b"a&2t7BUQ;LIpFCeHVPw_m}>xB51?pD;n&8r9=Y)XrS>a_E)FJTq&pdxF+s~*M#&)Q8Z^H_r}t1HO4@Ksqc4Prl>zmQfbfS;TYd"
    b"?sTV-e2_gMB9GwFLc2OqTm1f{{CvzjrbZj!Ui(Lp9X@3&-<;+&2rzD*B(fXA<n|t|Z5;OyfP7srdlP<4tM;hB-qM0mq+hp{lN;"
    b"Q^aNcr_{eW&yoIm3)y5tqYrPV#aByJS(X80!lV%HYmiRUfte3EPNOOdawg{KUQ5bc#yuFy%sB6p8Vew}Q}eo|?)0h~Y2rx=3?T"
    b"2WFyb{Ix}gXk7n}ks2yBGmm;3HI$$t8tV%;BbOyQ(ReZ!aCHJ})J{CbbxBn(W59Oc{AD{apZR_|k#R*}yvxvuXyPB(>T7a|%e}"
    b"dwG`xi<WTk~B!4yxCaopl<55GW5;(c(B3m6|dzCFrbl}I1P)}kxEj=#H2oaY4R88vF;6%cK74TPUxClz2*2OtAUv{b9gwffZ1O"
    b"-j>42s1p9`SBe|M<UboTHXZS`%uHa1&9?#@=oPJy_j$Nh+V-{ifd-obH>QLiqP|%m{swv9nn8P5+e7CrL`c@R1&)rYy^HQ&*7Z"
    b"9O~5>hM+WMrit1b&2QPLiTLPG2fHxcC-}{wgoL}e8GeFJGeK@jIeqNcRYYZ>!9Z*$D#nysnKj+edz^@M7bm8Z%@1MTUlH#}rXW"
    b"+}W2PtjML%Zna(=mW*tMAuz=0A)~D`N!(B^JDczTsEcD4IQOb*hOjbbJ#Jac*#!v|||omXS5?2-}3QprZC&6RDoHQCvB67tOqx"
    b"1PGs9*lr68og%PGM0Y1#t*pK$^l0^+sow=4z4>>=!l8&_EP{RD$AR~1vTuEkP`>C6ZGg!^GyqCcRzo?X@+eF(@I|l0)^{75zc?"
    b"E%H{<qth$ehOkk?tMt>7@qce7S@>V^&99TkW1No&J)#%{4BeV8TAsm4@_MfOyNP<dGT|DfR^_4yg@h6=~fpMahV<ThrLt(#IKD"
    b"zmhW$_oOL@|Bm_p0GwOqiFg*t+(OjRczK7*g2jymt)4ey~qEIw>0eape*UAC@iUx*1yDVRUCofQ5x};9aC(DKI8V|(u~$^Q)nH"
    b"~eHwVfmFWZw+ns0gfZvf5nyLyBrqO-`FQ|IAnM$-g+9MD=aftl>MpG(kYO~?sd@sbl7H#&6?PZ>|?uA)JFOGwWG?mCf32KE^V4"
    b"^uYG>vWNSlm<#9=t#CkTl1$l3`J)o|%*iie2(^;|Mh=geNmz%+%`gK}1nYzHhO!XJeJ5f4njEJtXwkj6+tS_?Dt;>&<H3Gt1Q;"
    b"$nU!}6jl9PB%6Ctx91qLB=H!@OsF|wzC+?wQ)oLHH~H_#ug(H#5n}3_cya)Ms59?kBMi?uFr?}(EvXIEi6w%eT=gi~uM2|NOSI"
    b"lP*3UP_nqSJ>P@p$vcn;b&W}(n~sz*0-mj)=4R*k-mQ3$iqju7>Rz^u{AQ9$%1!o^ns;q!~YN@Z9gu=DJte!I6B=AKRBBSmr_T"
    b"59po{Hh$is(W{#5yahQ|A<f^BE+cZFOG^u$$A2m9zeh+9MGdZf-K8r3_AuS8l688)D^j)rOg^KnY*)G+j1`->Blh15r{~hOtv<"
    b"<lBJ<anU_EQI>)e`0HfasS~<HzaOV@*%ERFyu!Zod0W$cqde`mU3lI9|1vG0|A_+B>EzGQuNp}m>&{5!HVYRyZEfC817i|}5Da"
    b"ZiT2L{X+qRw7iyG!u<Do9#j<D^;;PoMP=r88OxI=7DuUXeU>eA3DyyUIj0K<A=Ts|t{ob;E9^mvk5T^0;kG|EwGc#_SwY%EqB@"
    b"q9Nb)>f*YGs-wIr2I8q&GMc9k!4^~=?I~%WI}-273-%q;<Jt#wW%3Js{(Z1-1~|O@CGT~6A3_wb_{NNOpOc5Pb~GDUMTX|j{H|"
    b"5=<ZN7tpA35h^d<jn6lwDr{ei@aW<Xxlo1222{4ALApQuvlJo0-~h5?=FUGphNZ|V6@nj^D=MV>Z^aw}-}&v=NQn7K{w#s-F$a"
    b"wW6eMl$-g(I*T)dw<rgh-YT_&>khC?ZKP3XLz{-0Oboc=vYhVQ*Lezc+@a!2Bv1ZrhA%24H&E4faa>E$U($k^Fxl_4q-><_WD~"
    b"bYqz4I*VMQA8D6CXvx(}m*f5ure`U<03T-@ymXoWoXFrEBUi412^plgjvat}?ZBYA&0V|!^GTEDVS;S4QEi8;6?nzp<XIW;UoU"
    b"Yr;KH^|Oy!5+XdaDz0Y_*^jP`g>v_nM}-ev)}ZxI2s39nH-^Iv?xqr`V^ZL)jA|J{o3_8zkYe@q?dbGUz3Qms0{t#?6DZIhi1("
    b"+)^R*y%mXO$*`mgVjIb>mM*S3J5v-<(w)BIEcx}Y>EN6J<BGoziPmt6l09)?a)DrKX7X)%*mwa}twGdAj(r{gXSqqoTKYKkT8U"
    b"dfMuImKo+g{9#D#4Rsc|f!>3f^^grj&XCAjh7cs%s5d6MXQNKbAf1w*hcK*>E1CH>860V8gtTSc0(k={-~6W)n(hurz=(o_nxK"
    b";NflDr0qdI<9^uKt~&F7%nA%CW>d#WY~z!Ana`3c)tlV><_l`sqR7MTVH}x>9TP?w(6u{0#`dFR&p#Df968>NG5)ZhJZ{!L}Q~"
    b"ECx4uya@4|+u5AY7cK)oam|--j^}up)^>4t{v68RUp$?^{0#}8rBL3{(uY*6bMx}|Ynl%0(P1EiMH0%=fXI6WXxs&}F4fSYWLC"
    b"?aF#8GObW()2_KAYzYcy`Rptl{;+DZ0AbfT&<9lHRo4^*AZ6?wKgah$0;(hiWpOFpJfZXpGrz>5WSTi<xa#y~X;Qrr7veyv$y%"
    b"3p4IDX^_SnTh^~Z-@-!S5H*iJlhgQFBH%QQ*+D9qa$@!nTIFb2pvVor7NRryEkHp`Pp9f@Tf0UG_OBb8{M1t?EBo8~YX+w9yGm"
    b"+vpYEEiugAmx(@K|#$uC9+X@{?<)^L|1jSc!tz3ZMDM2^F#3)J$axM;4pOh42tNE9f39j}}(FH`q~mn>M942!a{TaVMJXjhyA="
    b"_nDZ2uIpfZZQ~X1=c@247$T$aG&-RL%p*IOO!Y%AE^SCh}r*=wMdes3n6sOrk)z1InS?F;cR|p8e*9K;8mHFJQIS_pD(cd<vai"
    b"FRZV8`HnHodC9-E(U;0lhNMIbs|L#ZFO{dxl4<|JogUReZHG#Qw?uVWi+UhO6HC~ho6cb?R9$ERkBrT-w85)g2*Q~jv*;?{oQ+"
    b"mVJEmbl^3CE#eBvle-pJAkoLVId;?pIQ6^uv4{=jb`@rkIv-Io4_Ngc^3(k(ZUhu%d&vDQJ50i_@=PiN0?MZ^d#`F+7vUxRx)$"
    b"beWrCDNe)r&-H>Usl<Qz>mxXyg}2!KOiSYvQauDKSX1(zBasfGq^4z*zlT51U*`Ke=Cuzj-1VltmCU$w_Zj4omr$)VMs1I4!uF"
    b"Je;-|X0lV?cYa%8WdG8-hs-A72jPr`|QSvt9)^-<iwWED`en#CF_T0=C^Xmfu3f{W|?_NHjoIIEEog7Xi}7zSjAqt#$MWo~BP&"
    b"dS$NU~doLqHX{o$qG*qMc&*3Pr9!Iou|wf^C%3E00-Uxt6p~Qw<c@bO5mhA(x7ZT;H399^+~VOV+ZNDbL7AfzE3<_+EQ}2E0(j"
    b"LE4vs<lj>CjEp)N$2Xh%MMasL3k*)|ObxV0rt0x!hTQY`0-!@%*1Vhb+5fH}^HY-kb3C|{!gbB5b_5lQLTZoGQd~YUV&gSbkvB"
    b"W0v`~0dXGTM7;mE{>oxMc?C{{Bort(PQ!-<;8&K9tvLj)o^x{%>JK0au3+s!M)Af6K^vtffR?5hu5p10Oho@vAh_TNR9DA42Ux"
    b"i0x8uFFHv9T2&{&?<f$_iXp%fW@GrawL+x5rEk#xhW?=YjBAb}*(%fzNBWZUMu@_h{uY52w|yTNh+l;CZopiBQ{NKdnR}~=_M("
    b"Ak^{&Rw&Y>%}H`z_w-5k|Nv{07>_X<kP_2$%3#9v<81^d9TW<q?fp0ij?R;y8zpE7Dg=KRI}F2Kl*t#W;s2CT8@$7krjV<>0_X"
    b"b<G*=EG49jAw4;jChHKz4l1o2t*#>XMhr6vhtN|W7}{yna}%9NVc9PKDe=EK<)Vnt|9pq=E*V7e-cm@Fv(d+Tsj>6!c(gCmdWk"
    b"a1c&FtK(K-cl;Qnd{E1Js1wgh1`dm4JwS=;SZ}UnkkhQ}_Tomp32<JL$@g@_cl3A-%79h1&r`oio<i2K!`Iz5kMbX4@+up6Ca?"
    b"3`ZMk`pI*P<rYIP<ni-lE5zT^@Q9rZ+w(Rw&BE?fSJFvF0i#7${tskGF9~sE8YCX!NYv7^(l1IK)<EW!=nXgg~@yzAamcHVh}P"
    b"zq*l{D7K<}b*W+YpwaEFNEk&LE|EL4Ym2x~fhFr0-X<cPJnrwO+9Ho^sZwmF)?6=Z0vcU;K0K2cwewnvtZ6|DA!!r1eG4A)5yX"
    b"fz$IqgZA$H1QeNNDiUo@7@9H>|RlaOqIa-P7lBe(|xL_iZWr+qTl(DB+mL<4a>8~busYni+L*8*hEeCT&;3KMl|5MnDUV;$c!I"
    b"ym$!T%Gej&N1@HYjh7)0F*~g)g1P2FIx)dHPYUv(2cu6#znb8FI_ZF&)&v5`4XO$!YLRizaIT;vnZp7yA_qW$zcxZf9Q^vga(o"
    b"x>B=4ENKbYj(KWu;?JI7ql}@&o8KU~5+X#-Gm8>R@QXph>3`}lM<&}n0KVwjhnagUBWI#;8@dsm~<uj9|QC*MWk-cgDlD_ARq~"
    b"uK4wU7RaxRP>R%A;SRfZ(;T_h1iJ+}Md)?@%cL_gGR47`~&3qQ++SDkU1$|Adsp9^6VeSbOJH=BGdB$^+*NQjB@t%Etsdtb>mA"
    b"|9v`^9?q<@ZQL7fAyA0nE<R^9tV=iZU|9u@2Xrqi7mmecMi-00^f>@lJ+}q_KIx;c2j~0qH-K<IQbyR`o!U9u%qH-#!QozA%$9"
    b"w-$(r*6vRo>RL3NW&mGSr2PnB)?>!#;gPqib=#TTxFVHRNJU}JwLlr8}1)ii*AVO--1C{5RqNyFTgAK?2?=-Z(ojy~Ul#+0cP{"
    b"m66Dke=4vyYQTwe*D$(ax_rimqB}@Nh$B>z1)*Vk4}9z%pK?w!>UF>&Qj!B$@6kpneVoqbUHKwq1M93I+G<>xiW$q!k<mj!Wlg"
    b"=HlhC$7laa|MEH(UW8L^?{y8a*a4?}KJ5M{04CxjEKP1;X;$rU@tvhLO5=gi2n{a#^Qe~>oznjWj));*kr(y16dE!5~TFwvH>l"
    b"9XYc9-aVRkvMCp&Vc~)5c$wKxD8E6&=}-_P4*h3)+KRN|SQp@-otGLLcDI9*8vkm-blbBG;sy)j=u`Ls%R!<R9n9mV3+A1{ufK"
    b"`aPL9_m-8@m2regz&J19Ua&M1bsy;W(7YNBWZwZg;0Bs8gU#7(;riSxo?Fl?H^WZVO@Q;`zYu#9$K?D)t@{qrH*@#Dt0B2%&xE"
    b"2{rs@6HYyA_(5cd@>nj=GwMZ7z9Np5uG<nM&HCc@4kiD3;O+JeZCxk490A^6}8X#1m~NkU+7MZ$IY`GwvDmf41`J}i%=4c|R&{"
    b"e?D4&T{sVF&j{Wn}h|3yy7}9(L$u?ZMz6V*Yz?6k0z^Y;Ir=`1->Y49l9c)$99aJRJ!{cl}qEW3f4^P=DxUa3rs2u;Z%`IOFqC"
    b"xX(qzo?=L#q5pBvQ;>UCb*oQxD(byGRMyALVng-!t!371>HZ@`E_Wo&X(D<IBBV4J4@LC~FD3JEod7W&?=EUNly%;C4KrGLiJ&"
    b"^jYobmi%rOH$sbQKlFCq|OJkE4RYl@NF!PgfoB$z>fb1zo2X=xFM?Q{;T#LCG>s7RAY3IG%TX6!8nppkxN+9pp@FKY9ygFsq_@"
    b"5ESB7m0EE975x@bFB;&MPwmZO-%MiV{3+{<P9;YDcdgv>c4W7>Y!JQ|G$X?rznhh@kAQ5>jOF`CZerB3q^EGh%w8tuY8!#%L$K"
    b"G5fUT!C*h#Cj-`bw3)vQC}Cb!DP%5Jm+@m@AH3H&~!&s$t@R<Z=Ns18pqEyfZSghI66<<EW?7?kN9nU0GCgi=H{q5D>HL1ZPj2"
    b"T4$|><J0y_}S8f+NDKMTe{38^%j+ij*%Ex2?A#VI;RnK>{?)Z!&6*Y&(IThUuFx5Us@)ktRdmtGVKvC*%ByPnp2qQtVxQp9I9T"
    b"8e4aOHfg#d&|Ct3!vsouiB4=m#bk@J^&R6k{-k37uM%Zv}#2PP{#xEr9ZyC$eI#GwqCPU|<CI|(us81Bu>cLbyk;^}QU~x;vGv"
    b"bwq)vbw7lc`_K0$fv{d;zUkBtOP`)J^|o?Fh*XiSf>2V3@2PU<IP>KF^jqze-g@j%e`|o~|l-u#9u_ZzY0Mqw4)&gnxnj2-$30"
    b"+4zVKTIl>Mz8-Fx0#OzbEVd5j$$O~0K4Y8`5SUB(mA{wE-a(B;ZfAZl<MLdOu|GBlHChG(gnMvYPL@Cv?daj>-{@kT<!E99+Hs"
    b"Pt;=hV_I^^6he>8Pt-PN$&EV=m>B)Y8D)vy4gP&aJ}@7g4F1KM3HTFm8tBlP2G`dUK!eiiAK;HdSe9biiWW2BL(R8-$NtMHsnB"
    b"Pz~d+rQ6#{Bk}{aj1;$MYX|yz1FAVNFZyr@rBG@k@Vyl1%b)+HcF934QF9b4#os^Ah*6*>#%W@2t-yro6wir#YN<HC1*E6NjCh"
    b"Nc+rD6m(=lu<3qhZqF5_IY{8_~qg`du^DDT@3Kz@!RVL9e2~w^wjYC<s|5Hqcn95=L&!+*3pnK6Q9YOgCKU*=Bkz*j1qt<-DLP"
    b"7e-(}V4Fh6Dz7GCaRh9=38PSGZymAMOmAr?;QUq=er?R@Xy6FZ2>&SqiyBsRY(0Hsmc&YnTcCyFeKxq}PiLpWtn!Vo^#4yWxY="
    b"ITWm!5KO#|+&M<j;J{a06BkERjJf`(DcW|f^^s3g1|x2+Zr_SA#@dj2PxZ{zs*gwBn;4u4)UX&fG7@)Wg?ooNVe?gtt$mM9i{{"
    b"Rzo`E0ViJvmv30>WASbV}AO(h)=K8_}5SmjQ4!n!{U`q{3*E14)h<Fy>Lg*4>O+G-W`+skQ0fEZi-x+f<-5>$KNv;T@Q`d+v9n"
    b"mD9PCavqQ-V956a?9nYC-MW~3Eb3jYO2cUGmA`cropcY@d@8-BgHyng<8s^o7bpp#C2OUoHE8k9lL4`<bUzj48*VD^+aw6qE!e"
    b"ZVHk}`&R&JK3`Z}&fh$>;!Q)sD%v;|Q5tvG!Vs^#6h-#`nRDv#J<900eaJ>_NJI$m@L_+D73uV&AiH_-YD^|ZF*A^bldSnH69Q"
    b"UjQB$W(8xXD}bGH{}A;a)1fBYue;U?D~c-(#R9D3P;t#T*EOc6V^eGHroksi~4MI{y2@(!D74FqJU|oG?pV47~I`5wUdID)6h!"
    b"P{GJu=b_%uj1)fsNdXzxR-ciP+JA~waoqx8m2XYov;J9qi7qM6m`HvElj{8|y&Qj{+Z8AnV<l*V6EK705nEZ-sClHcAmxdHnGQ"
    b"Ao)Daf`DDetEr!(}4pcZ`k)OZxsd`>WA>V_l8{>?Y_l%7tQ|5!-NFZ7TRPBt$63SWHc5-}%sQc`F5h>Trkz0cfJd(~grd!Y<`B"
    b"`{M*{`sSJ=TRnK^``dR<r1*-7&;>W#tVR>YMo>}b)jLpMD2tfofIMOfOp?)bOneU<#?FRBTQb@kjM;otvX0zTVQ<)ZjT+*WF9C"
    b"*4a*Dp{2lGV3h@4(g`yeQL|r95kFVw?qg$u4T?+nv$N5v)mER&KRly<@$0I>M&cX4P&HIbIYtktC)%VLqrX<_)TbrU7t<oJ1Z^"
    b"6|0p2g(9XoN;*CBVbBYC3=nCaluoTzE|aBQYHLP427X&KgBX1@uv~I4G!mj5Vf4gBo@l2);gQsHe86?^o&iT`l_{`<0C5sN;$C"
    b"uV148J<6<X$N^{)jbE7S`N!ZIFbRR0N`3F5GUV6z?CraC5PphlPBY7U24Zmhrh)Dv7$8!RD`d`6AdmB$Urukgs`S#aE=^bKsh_"
    b"!O|8<EM2wjhKWUy(+U%zQpL&*K~v;7Tbq@o$M2pQ%^F@5H|I!Y}}QD%?@0%V(5sIffz@}G>9TsrVKetR=kfR|pR;|~dS&x+VCV"
    b"v-UzqZ2{^Ca^Vx#ThF6mtYI6;%K!_I#w7%T0tmX9n4=k;+zDPNWqxBTbmiXedc4ytXlo5c>ac~%#P+1qRpQ|9Dg)ymYUTc)YB6"
    b"23IoQhqog>voPTsR9&KMka3bKoHeo70+(eaE*V20r1#IpV4~9ydNE}<%4#xjD0$Ug&DuXcl0N6CDR~eFNE0$8*?6_zK%#%PlS6"
    b"M(n$>OL91F?R;cQ^swkLRu60^AQ09nN{Dt!xQ%<$Va=h%e=bXwY1noKI(|97u+D+haci%kNw07E6;sjGTCY(Id7rL|N$%-@{RC"
    b"H|f&jWZ=e19%$Elz7gK_^oA{=RhvXCg{Mq{G96HIRjMiL2lM__pGWh-BGMq36$4Ew=g*5Ae*JD7DQwF7DuKoQx@4YQ3K*_C?|s"
    b"~3<w?<SZpq_dHjZ{p?s^o(GEw15fFrw#TcBqTq0fL<eeDey$2qZG_|&!Y=Oi9oq#O-1V$vYrjt>7#yO}XJ(n!4WD%L$d>=}fL`"
    b"9@`UXI~V{?1#+Qd|W->cb)qxyi2`lGkBELVq8mz-Tw3_9^O@Ow9vA^xe{%856nN^oGBDfR_Xa=FDO(dR#U22G|#{h6zLYZ-jra"
    b"R^irm<Pd0$msYw8WV~B58M-_KumT?x!`>UmBTH6!l<x9yrmU^QA|NI&XCs<hea<+WJXH&whfl1Vd(*|HDdS(dX-%2hp0cGIW#z"
    b"*Y1aa4WJ9R}I!a^{kg`ll%I<VS5cq0ugrliThoxwHC`YT{}{8V1tiNzBkXX9xU%33#3;<_KOOPG$=LqTg#kygDF+4P(BnLyN=K"
    b"-+x}C2wrGfml<AB<+7?6)eaKg+r)GZLEnZz>0n3Mqjm^g++(gD)lrs~OQAtk5sZ0Js5}jh<3gy<VLU&{&Ri#@k(i7bgp8;u8$o"
    b"30?M&a{UALhN>b3!i$l6g}f=d;5?=>w8StQH*%+&bn^N>Nv&FFn_^NGeG#U%s&+yf8rR<UpPJY^fN4!=w_*BE&wbddOfTuCAa;"
    b"<H35?k@Gic-8D%1UZlSGo=X>ZgC0r%1>16l7ipiRBdGddM0Hp(j;gpmL{J~%S~$}%*jCbUeaHyLJxbBlm0EI+&K{Ec!4EP5$to"
    b"Ve>IF<;~t%grd;l~JFs?^f9`vk?*UA>uvzuLvy6m9i+>ft`!=Q0y(GaZ7s(}ibnt(#LdaP}vV*2h>I^EtQhGvy`Zg+iGhbh!Lc"
    b"v7*m}6d43Z<HXX7N~i&pEjz`NH=eDH{W{k_8S5p6%vNU=UBknA82A{(YTnf+cNqd~o_|g9Bw7uzKQ_GYpg8(Mp=?c#WLZ$kIT$"
    b"$c68(w?}j++W|j`7{tn*Pk(()v$%2^Obi=GHiwzLH^noRu%&$q92ND7ioH-!U_pj7CSc~M>=G`n&<FU^7HZ<uB@wcN3;WWn)CM"
    b"i2Ovfv-0-sc}IJ$e(Vn6^lCyQQG+$Gpl3HLwxJYs-tK-`+^@778{;a7p&7Lb6<8Im&~$T@BVNAa81IsG**mjqYe)?Beq9N;3oO"
    b"N6|}#L(qY7@aZV8^`n9hq7uQ?ikz0if@%@FUq<jaEzWi$Qy+Wh|CdhU+{q7m0Kw&AnBpK@5FQd+(?e9i+_Zf&h6!UrLvOw5)nm"
    b"ek4u|pQ)q&~)nJixn$14g&t>n-tN|>^A!_Vq8@4`;5%SGYl$?1o@^X6SmF=}S8-0l4m*th_fGc}nMtDKz*<0{T9_K=TqOB%7{|"
    b"9qZZT9qO+Z4Td3>MQ}GzwLRbN#53;3cI%C#_3RZ!$fT`P&iV9#zlXPlp3<XsNJ<H-}xpJsD&-D7FDiST8@rxlHQmSxf4D^oY`g"
    b"`c`sz-6hUvLo2<6bHz>mEL}<()AgN*TKyF+nW+=mtHJ3~YgNFS+q>Yps_dsHU<S2F`0K0~pKjyR)ss9?<`(8B;m&uhf}t@H$uB"
    b"uNV1`+?2a+p-oGzf9e4n+#(sAsER%)1GE1{WM%oE;8NR<e|JF5u)iQl+VE*Q={1JkA>fZn%`T3d(;z;<7x&Wn9)cG5uE59W}0%"
    b"IxH6t+zYJ41YBDuT?R^1_{|GPRof!__Y4w?Y)T|ekm$nP>hmJ?pZ4rI&Y!4LL2V$l(9khp`gCjvb}tw-gwAGo0kbtU9+d5c<*r"
    b"}yjT;GjxytJ=lgLN&_O(<xZ%{eyco5Jq}hzP(p?_DqiY?6*%~YFY<nb0V4Ld&r<^T>UO)ht>`hXc=Nh_bNkwnbgR188(Vb+;&u"
    b"k7vQ?$23Beo5<0yew|8;EvAvB|aY-5lZ<u%?&d9nGWQp{*vU5e*TaphnlQaTJwr?v@np_6Cn|VLDl{!^f<`Tn*C6)hDT58_w_F"
    b"Wpv*u-YX9sM`~Xkgcg}9Rn^o%WvC9^WFr!xdCwQatg_`=%x@^wNvE_WSW|RMJu&3fp-V+O;ur9L@XPUODP!JLevUD@X`x-d_sg"
    b"aDlnOfE2z{tfr@MB6^9-`FlwJ{8rft5%qbTgR05~|i`2<K*0WfXUQ6F4^g)Xa9SVq`DQgfXnlrZ+CfZP*=EE6kZQh9Rtw2_@W%"
    b"$uY|hE6RPrP#3yuQ>p;^kcI8s?sg@Sc!yR6Q&;W7g=8+h4NL{yVxl_*Hw|O`1Y)8rDwG2P$Lcl;?s~4t6#i7G+N{rHBE$YTkO)"
    b"D=)`t#;wIU3hAgR0MK5<e>$qNpuryGzv)HMnq*T8a;)xCk7|9eGeF_05E4;^^ETv>}3&Ww1YZH6QQo8l=mN0JbWDmw>#Qo1-C}"
    b"{?)@gMuhNtlaQ!Fw`(p}Mt+SWGVsNK5y5xV`QyF1HH!$ZqGhUdN21<VeqLaRw<Cmf|iBc)$9<4&w=jq&?Q1O7Le%do+Mi>bZrF"
    b"h*^8fK?q!Sfks}5DvL>Oo5%Sr)VuVuM0`uZo`B|h>}b)GYWj+EGPT=&u}sz=C;nN2U9a2dCg25Z6O5;9%8Bn~(@lbLf$>YLnYu"
    b"hNvhuR&8WNi1j%7t6wo88T9r5;zB#!4iHsq}4@3@|s(rP6M%8Z6m&{!iM-vh9WZQ>V~i~yx8is6Iu&D8Ua<#HfaK+alpB`jY`+"
    b"KR25W(lMP&3FJh8Y*hGGnqj})5TIlm_TNrKD}c`n}JyzEMS%~Dcp0+j@Do{oebM=j3di?Qw2J6m7oWSnk4z0kdd`15e%=1y-41"
    b"(w=O%jI`^#Q7=beJ0uVQ!G#ti`AzdCfM57u19Q}Fd#EV5E+id{1bdneCfC)u|V0w9BP>l+XFfg6DtbXw?kRLp;Y8vq}oG;4SQj"
    b"|4K8ocEX-sltE3TBD&Zw}>c`6<sKV$27&*#|rs#?FQut9tz{u;x#A@_h`pMuHvW2N~;ehjkfxGi~x0>mmG0ESqJZOb@smOTzb!"
    b"lumbA&bXz^f*DoXK5=qe!6oMH7N`U<P_jTF{Q9>7q3!DrS1SqnHN*(Y4A_mVRL(BsE+H821ox0Y9&e0VMwG`$0|aCr=<O8-|6B"
    b"&_ay9YansafEaeGmo2@A9MlDGIBM!&a4KrRTx46rT}x7&PgOQTCt0bOr5ZXt=ai+eB?Z>+h%Q%MWDfnBcMtmk1x<d7}2Ks)7;^"
    b"~l657Z9`u*WxGg)Rlg1+4h^90H7>uHR~rq4sXIv<_MER2{KrwL<zDoeNQZV;LJQfeOC0~SDDJ{k%`JxUa$B`L`~c84hrY5FopM"
    b"2*$bKCr+PzMaFbCVZR1z&0X5)i;*zDny4zpbU8pD}U*FO+>Ih6jPR>qtQ8kU3^H)r6gD}4Ha2Y=C<)S@pg~>@<(vgEv=uX%zAr"
    b"mO>6DfMld=*lbm)AS0(6i*b66n_wH{_zmHeQpO3!g_71L-0*eNC>pW^E@aHwilaXyo8V^j*ja%b)B>W3IU!fdejDGO=Z8Gx)IQ"
    b"wnMw+&)D!4#ceQ-7iGF>rT!EP47$@CN-f11o>qubh}-2Vow#CYlGN2VR}DB>xHkFw3r7^z*wqwiFuYdBx9Mnhhc}S~{?VUsS$Y"
    b"|lV_nPIZe&S3^GX9^9zs66>IzMe4IaLC+z!)^OPaDR8Gx3~Lt+$?5eu`dsdu+n>XOX3_xq>jkA&UF`Kukiha6K1`=8!A!}j5{J"
    b"2l9y?U{Z+Qa}o$iP|m@Gr4w`VEL@GhtCZG3%_4}uG4bA$HG)?ljixJbEhRTWY`^f(72FpShw=?7TI6LbS~uFp6#MPT;3!t(v-N"
    b"HwjLZZSHlrwD1!C7TFoV%6jk2VTN!BfS{gh(+?6363wQA=-C4x`{lR`)@hJ)O6yLc4uJKP$RahtO%U{4kr{XSUk9P}20Q^u{^J"
    b"dxJv*ijh6y73=BC*|Xi1Hj)$Fa;le{a`-W_(A4+44Ae4j0mk@42R*NkwPiiK`L{zd-<5zToF$Vy8w$XKmipktEMt`iU=W{2m9("
    b"wPgeo42X@6*vp786b;ZNBPM--bb!*!3tVDIlY@CS@+<3wuTisjO}?B)dWn6e2{3Eod+m;d%0CPFm|a{|@7g4n*IOMOoV5h|m1!"
    b"0{ZyiV=!o{V8$2wO)N>&KE@IC*6`KX)Et=(9cMeUP_m>kYm`ZH^WGs`#?@>OZGI_O|ww%qv96<ds-IRM92F681(!`!Q{FN||Uk"
    b"7<CcHP#gU3ra{~F0BQskrN9laCD7MEv^!Ea-hmK73VWqsYp$tvgnivU4z48;3($1BK_kRs%1Gx7P+vk5Yf8w@8;zI4FWh6+_fA"
    b"AS%wD-Rg3l+Tu;C0W_|***^BvfI6T&ErU3-7p6)gPU{;+y?L=l8WMGz(B%a8m#miM-09*UMJSGyIYT`f<ZT1ZyaZiUu<6E(*y?"
    b"Ump2EJEw;#By##gk{20U}0ze;PNvIfG4BN0CT@Y9x6Lpq%+>U&fefYoRnT6!-T4p>YK`^4BD?XGtea8T7m{wb2`yww4hj#cQL("
    b"1)51-=X*9VHyOJq!g2n>dF?^h#Qzi<*5vH%C_U?xu?sQsy%XCw#VG;s^H1aUy`!W-hr3ar^p+9MI&Nkq@Br~b&LSrg)=pp>nZg"
    b"WVA2mpMsO65WTezEhc%Fc)iP2$m2OjCY{T@_fucK^2YZ9B(YYBotIq{vUCN)b+HzE`pe}xQDgXxRq{e2HhS-IHA(FV~S*Qk!II"
    b"sg(smm7mJ+$`dvWQuc6Z6XBg&2HEL#Q5G3hGC%YwkPQQ>cWPCuvXl2&+*L1a_m%gbTV3&$+Kw`w5EoS-eQ@6XG8JDtV&yE_@Cs"
    b"7duyGJ!rRH_9J)Ja7{8lHMhIXs60ioaL<OB_RyzjuFR&#CCdT3~Iyi!&s-8h!nR(>8S<4MRx}dbB<%^pE(S)YkB`c=rp_fi<N{"
    b";%L0{MdvC}+fKtyfW&l>M1d++R{O6(*s{uN_?<=%iNQn-hP=fL<X!m~U0azlgUu(8gXG0icCF9OKt0KznhNHM|d$kBb2$|NfEn"
    b"jng+h9k#By;f?<(5$gGsL*M`@n{qho{Ob4hr_7=ebWImKlT-H%8dH7I1#;?Y-zZKl(u3HVyGI+a@I&)`8YURDr9P7D<Rc~oL;("
    b"X!=9rjwuuXeWcuo>W5YQL}-Hprq(@`S%iwixP!owDyMe#gQS49$2^*Z#Da}b2QbGzm@b*d5VrB0&7lbflLrLrNdnnnPE0c1<dq"
    b"+PdmJ>ZcMaG&CNY(t$Cx!Rk(l6@Hu+o?d^!>pQr1h2ZMU00`jqr7&K$qQukvk}VrT$0im*>AzpX2gJd@zk81e`|l6AZa^S#*(E"
    b"pWE7*0q5kYM%sZb5w|dfr7imb0sEN+xGs&xBDp}HwZizZ!WtelyUVAK(9<edSnV2Qf0YKaNQI<RIV`&KfH0>|&UctUPR@37M0X"
    b"BKQ<Ov`Z$s&@&B@WE{^RZdPyyYtulM1e8;&QcjW=pE0TP!pY3C}4z*<{IT@;&!KV*wl~r43n#eniHWNCz~AX1r;nbd1K-rqvnF"
    b"NVix3#-LrSJRX|t@OVL`cCcM86N2<E$6z2S8ueNIuB=A;uiq@v7+J&)L_~-)4TtZ#k<_`(U+v3dwx|a#HwIzE?6FPCJ`vSerf("
    b"GG?_#qXvRzTs6!*#=)fwD1<Y97`u}DLuX_$S^9(NB2DcSFUNQUDav6f?>sZKcD3Db!*I2K(^z;A1O%$TKFATi}1iWc8@U#!Gvn"
    b"H4t9rW&__*!!T!)3*wZ1shosg)C?OrzgUttW;zCEvb<wYjRZ$yVr(@hgIR8a=m9(CP=cbNWo%*Ho7aa68~c2`#>kkVv=$Nr-S`"
    b"b-bZ~I;LSPN6&5Y>K`7{*nB1Yo;64EtGROPvt2{kK2`HZ|ISfl&owSMNH|u^ToIq#5J8oGsG-V9K@5zgjVC-jNrqoxGm}wB|S4"
    b";3wgg7Qjw_r~;HxqJ)HfIHyp0-JKU<nBj*)m6TqZNWyLdg`GnGHRchs)QyuBPyMc4XR@dP#yUnoJ#GxUTMgqPgxoFyJ#p;=|te"
    b"IAr1;hCN;b0$x3>G=+h4;9NL>9NBm1M&CRl-QS`*C{M)#8sS9(Zz<(Fv73=B@G}9RKaR|E<OH;t5Pi%z2(8&~`=%cDQgvBnOO>"
    b"@ri7Vsp`{KKjXvR7FuWC-aB$pN1PBf1z;JqKn;FJzB-jD%-Yhmr6WD@+(d(~4&^0T!Zi=Ak7ocm;(4J_`D0PbW?NL39y%c2FJK"
    b"C&dRSfalYG<eCs771hZ+Wvxrb!bx%y*e(JH<^tIs2-qvo)b#f3r5rd<ae8JFHaO7FTUDsR9!jEfmWlPCC+H@CEDPO=IxDn6So`"
    b"3v0@q}EWcA7W#Z^1YF4ZobMY4gT#&<F3|b8^4YWdv>R+SUvn{9DD&J-jhjJ|=3C7P%zc|;bZL<hDXm-_xY~VUwCdkRU(yYe3eE"
    b"svKW`O=bsXHhDf-4Pb<^+wSs!GVm!Ku#izUjxvZWQ8!KhSrx^E3jGV?`cgR6Wn_&It8RGP;^bi*<nJocF{Lw2xhjQQ6WHq;}Ex"
    b"R_gue@VYPJ?ngy-iM{hfYVxM_C5OicnU`susZd5vA4WBME}zPrEdnY1+(M?pai)1W%TfvnC-=p)aXH2_jTPx=ajFWIHD|6%^Ui"
    b"~K%9zrHEo~4<;oABszr;#tSMP#u)Y0+2tD9a87mkUI#Qo=}b6hECZ+sv>4dAz8U<>lEsM)M3PmQ=0<V@LG>iW3)UD7@pxa!bJo"
    b"l~_k1iAi|c}8P-*8XK{pv|+3o;-u4sA=}X9g=5H#oODBt7eo=ESyZ~dw)U;Sq(TwIo>>ID04^jYHNU}ZlT^wWoxfWKS6=iF$=k"
    b"Gw#5J)C8OAc#>*4sMhVA<==Jz_Fe%vyj^AZ1BNH-mD}nmx-dOiZnfd<0gUMtqr(Sp`nT`{h_2{O3CgQp+5bwNnCBNRrS4#lUzH"
    b"3ha-;aMTAL+{eMiUiYw$X{Cg|*DKBZmb@4(qV>B!CJ{PWi)mtjaDm*`a;4uRTJ~iA>H+Pp9DLXAEQ=IU}#A;zx=_)|<iO9?c0I"
    b"*HOFj{2@gRyhxT~Hg7e=-8@MIoXV1BeY6&k$WwDifddlkfQ2-uSIXuQx~q(l{MQ-T7lC_EpeOK+dh~k&a3$noZu=jXN6dr!PM+"
    b"m-DAtl9V{?>1%W#21Qm9DCL?eTT*%k$;Qn~`^I@^rSjz9OH^bmsxD-fd&dmpks!iFm>$XZsKLBxb*ynEp2{R#DQ2BSl5bsm?mh"
    b"f*^py(=&Uk>zBkxq<>8n7S$jlKq<4@tCGZunqciKB-3Ij6D5xNhg$LBg$k0`repm=wt}57B$n*C1Pv|v9$iDFeG1X2)GD{rw4V"
    b"%s=bG(9KZ8kB98seeqdrtENCh##NvyD_aCa!5w(B$l~@;1r?K5xAlWr&>lg4$M*CUmWh7#*9?;8O39m!gSYWWU?SzI`ntE&^$J"
    b"71nv%JZt`E?t232?IuoNU)KUUs_-ln5VI@JJqRpyf7^YjUq+xl?gVL8*WxJ_FV}2gpU3``iiPC(W7`yYvaNK>}2zEuM4615M(k"
    b"c3PnxetF>G$0sF=4q26x?eJ+#5rhAqPE29^J(A6-?-HL3+Z7NL1Iy6F%2nnL^`pr#f#>dGY}xn@>k}s?FnU2}k@Jif6y&a1g6^"
    b"Z#pC<v{GX*XMNE!Cohj8-ltmyAOb{KOzQ?~C7R&sPb-d9I1wbv<Vsnbf9GKEI3^Z6vB(Wtvl=^iR-*^<~G?kEV=<*|3mO;s?73"
    b"!|&Cyz(}C9+cN8ZF~v<TKx`6?W}bkge|5C($12%@pMbIN7Y$urA)mz)iEd{?WLrrDu`RAZ1r4|ZJb-LW`u$gZRiGE0=RC+DC59"
    b"Rc>}jWmC+Yk#w5^RsVqfZ=9>IU`WqlFiIIc$PGfY9uzmB)dbSrxg)N&5CQo-2wPBN(Ms%#@=ELhx&dn2X#<Gf>l!ohh{^Ipihx"
    b"|f!l#@Hv{oQc@NDDw)uFYDM%=U)waCu&d#g}uNfvKzY8GW6yuUNt5FV1v#P3i%kc;vF$_Bo}nG`0#R$#-!m$CQuAz%clv6bDhg"
    b"{>F8<BG~@Jk$q?%B`ZJ}Q>ozZHpRJ0dO1pvn2bzxq@|xQf<!K$($tAh|9mGqy-%TR(g2sW8KW<=)HNxMaSlQ3wpKaPK>sQ-y0V"
    b"D?0xdk7su-2bpMjVKRA9R;=iEH=2z2nb8geiA7n^+eNoRbdzOgc5;wE3YO?hOZ{^Lt>1rd^OZ^08sx_eF&3s2YWj}hWvzF=Q>l"
    b"e6fY@|=H0Wh)<z5@|jMQX^a~Is*5G;m8Ui>^ps`Pi~w?P_FA2yIAn5fAG{MPdoWjx*hoh@5n4}2kNc(s+txLJU#4H+g<YVuOww"
    b"Mg<o~_R(Brp^C?E^ZD+d&Yn76qgh?j1Hx8s=@MjiVxBjlu4F+z1R1e*I-hGe|`6&lpwzc!3nk@<bGN@9dhPo@*ijU{s#~7dO#c"
    b"?yplE=2NaHjV5U7T0ee?RDx6onIooRlm2RQrABm<xSzGPZTk7!qP-$&?7EV|GKfSqLM>{t-{JvV0GZx0I6W-{+%XL#7gD-ge8~"
    b"<HgKSY`wJ0nAQsk>2j-lod<r3BZc<r2R|Q@^LxKpVYlpRfAScB0s@k~ED&0nv_0tm_2TnLk3=i1a`tYEc}v4$&7DLMl19SI8yp"
    b"Ifq1bJ?h2dkQ7u|E0d*~Ry(r=W#y-HT~49HsaQz+H1da>^)hdc$y$B+XD?&vY1O{=km4my-ddvJb9T1HrysiG_c9`kx>Z4}{eM"
    b"0B{F=wz-~u5H_^@0(N~Xt|zYfxFI|iyLlyr-RMN5m4CowME7D*c67`P^u~7mfZu1)nolVlrFbxGSDz*P7A=Zh^Z|S3~%jP$_Cl"
    b"GEQzgP+ME)`E_Z!gGdRZ2*Ej+=xM{$-57@vurqtpmGm*Q>|Drl=0uun(7q}}z?Zr6zqhV%K&^9c4dZ<P3?<pcs@mvn={|Z9*mP"
    b"mO`WO9HSLvxNk!UZj?EZ1mBpvtUsW(L>rFFRcWLtj3e06r|q7Ir+-ZMrf?$roC4W(eeVPf|ieO}Dvs@G6^ZwRtM`iLEcd&CAbx"
    b"gjCYc&o?id&Rjsi=#_ceWg#=vgPlPs|L-4YJkb{+`xDAb{mV^`&to94|J8+CUitg)>}qnJlG6Q9Z12;EV=qC%5lG`xKzlgp(Qv"
    b"&_E61gKqR&$#s?mLN`rv~j<|!ZElX|u;JxiTmu`&rZa4KTvQuk-5+=~ZI^}B4d_}SxUuzqs=<yoXGNVSV&Sl~+pGo2h|;?H`?d"
    b"*-IV9e2X5Su!AuwmxUg|Mvl%#y|~ca+Mt%i*9ux5qsY3BE?9r^O3S=!5-#xr=$=zAFza_UJa@2op|A`Et>_PBKj&ql;X=Ma;!u"
    b"F)J3YO9L)$+fM>^X^NKUIcVh{*8y|hM4a5&hDtfzLsu9rW^$25qf^%~8`s>`Nrg`+>&E(B|)-bi@t!_j-u2gR(T8rXqFEc1d6$"
    b"Ze$l_+EsWssJ4KZ(X(lwybC8({(7&@;GHS^2P}i<DTX0L-j#RQ%*v;Q<=j`PH7@4e}lQ>fke)*w`o(i*E3I9gbWEcYFNfzqsHi"
    b"HA+b3Np~1-0QgW$YoCZziF@?779gmUP`+4Rw(3vvtbM4t>MJ<EJq3ELjaxT##9!jP4N|su?$j%+^Beu|ZL<Sg)M6{+n}y-w{1<"
    b"*)(d4qlxlHD9O_t}GLFCQq7_U>B1mQ=64+GM|WJ^=F`FZX!F?>ZbBbE2rO1Nx2vZt8u)TV+?{cHx8>pB(J1BCAA&Y`?_E<1IQ_"
    b"t)Zv)q(!M&Ix#UhR&yK(tKa|i15NCgC_bWrwoLIzn3OuUwih?eUxh<fC;cp-rb|KG}|GEf=IAC;4ssCaAnE8q`M|(q`4kTl=Uj"
    b"PVpw)HNL3FKT+W*~$6G3U#~N)g7Unwow^Z_~M?EJa*9h_Dk*o!U8SExyaLY*kC^e(4EG#*Z!H?O$Jca~=&2RylQkkBu-N`S^K$"
    b"ZbSI0(2K4HLcxlIZi5hM>0VX}Jq7r3K;A;RXYczKfoE-@hmPdnLv9{`LCS&FdZj(5Q}|k%Gv#E6t(wTw<MEnpru|<P_p`b!_V>"
    b"!m=haU>>Cv1RY|TTEvl=`B{I|+IphT3Q+gEcAWh9CyZrM5C|ofVoAq;8xBg=w>6kT`#<etE=&oxrAWaxjca?2c?liE`NmMh;dP"
    b"4R3jQq%VX|+WV!01Joi>L@x$5fvvt+O`B4_R`igzhrB#{ycwQAG+>Q^=L>@BnI*?<WXN?(9Vc7*Ju_RY&d$zAfv)5^x@_dQ;YE"
    b"6aRmW&S#h+SgA^WddoChlin2j8F;YKJhH3{xK-y{?x7YL*N)f{!B$?6J+qD6i6S_)wc{Ngh<wq$M@ClqDa&w)cRSg>peM|`d>u"
    b"8+*v>rOM?qO1x^HN-Az~-yI;~_)>0CHT>e`!Mt+Z3|5Fevy?qKzi6ku8X57{icPWhnjb&9+`Cc_W{J_UvFqV+}g1{EWpr>)V;o"
    b"VKc?ukEzWhxPv;eLg%90d&&>%ua6;`BC|x3k3zD$^>}psuG|&C6|<BbbVsS}tWT2Z_Cd*qr}Kq2p14{(&)2v3^fNznW~_@Vw|V"
    b"=o<>G4B_^%Y>G?z3q#sd-#}vIsljMic)tQdkn$lf=?+QAbY4I>OalLsVr;#)XAQUcy5^P@fSEU%j3e`Cpb@-lvC0=gd<Tvw@9m"
    b"lpoU(W*-t9BL)A%ml-tvD7yki(-5k}jpn+1a)ZaGW7uvH_rD5uDyk{85~1!3rKPyN`u8$k1nrwD0L(%?{BXtK5Yp5M>%7_Pz|5"
    b"#0*KNR}zvFDa<+y`;ZYu%38&arbWb==^21Jrkn74d^as0|1P569ysa&K7m*+=u>VrFhYKpA&_{hYHWdV04O4xvxpPaefONvG!_"
    b"ld&-@*JYN%xz?*@1tjW}F9x5TIJn>S>p2QcMSURrDue^(fGle69;+3>kepXxfcH6&4D%TQ&b(;<1qA>P6av9XY+Cx!6m6zH@w5"
    b"05GURBAY<3>Lr{|XXsl42WwUsXnt8NZ5>4L#BnZV~*^cReRh#KL#Jn=d_$8$3<fPiMC8(@J>asm(egZi5tW5{O%*aaY)Sw1<T{"
    b"Xij>9@|+W%{k{K+G@pDBt~5#w7P-I@CX0;azc=7I^If5=-gzR<zZl1}T!57Y#x9GB#b(y7;9omr=692C(`{vgL#81Gw+L&A`vy"
    b"Y7%8`4raLnr2L7$hBiv{A_p>Qzqd+{uk^UqV3cVPbqNQO=R)qrT-*R&-wN^6*E<I(Q#dh-$zJWz8&)DexR&Kt~#Lf!O1pgix{c"
    b"FnE`DCKQKrk+aKm3vQ3dHzYw&$Mz^E^oLtQx&v2NV*GgNCi76d&B>uIB4?+L(Sw)Yep;n@S_MI8jRsn6^}q((FlyFr2j)L{ZoZ"
    b"oGF<Vcc#!bKC-?7XaYo6cc1asa6Rm_ZpZmR0b$CgG^z6q_;c0q$lFbBRan6(tEF`Z)ukW`Ri~1ru^%~jCcbe&kcub2ZS0AX)-Q"
    b"OfT8{n!=-ttn2mo?lDO+oLe!CBJ_@T*z(3!Cw}=2Z9C<F1zy_alLo(JoP=J%<T?%HL!7o`pV2DjqAxGRHUpiU(Fu&Y3~RuGaG6"
    b"RP=e7n{6mM!(~9IipUB16fXlAoKm~HQm^?~=~S0|e-4fRHPK0$pSS4^`8cYaz2k44C~D&!_4;GRKI|dWXPpPY$*FQbtv_Ip_Ay"
    b"Q?jM*=?0*P^)Q|CG~mQwZZ2`8rtH?<F*`yD5y5tKB!)r`GtB$7HN%JIye)xRoZGWN-+dkV_jqwJLb^_6z+M+FW+Ki$wCU3JpB`"
    b"AbSZBel$_pr*5>CMjBhZ_<&`pHA%JANy7t@n_66us;PB@Oqo#*#7_)bTVvf2@d|Kr#y#NfM#HUKLs1<!byuK*e*T49tRVXi8|Q"
    b"p;cQ;@$4hOkOq`Kq5eEU7MMEbJTDR#qhZ5Bah@`V-%uHfQ=$66Q)CWC4WJ?m8rMI>8(*XF32?Dja`|X}AVoE0lmjn|H(?Iz-|J"
    b"J0`GM1!bn3L61Ze`S6e+v(%j3&z^|LYbH>z?~{G?<_vP+vf1aE@1c+b;j|x{h!lC^>Q3*XVEJ+8qF-(@osqX3i3;Wv;KTa^Z9K"
    b"3*-{q5wOfPSy#ZSqs6qc;Jnhv3N>mT_ykAw2jGJ^W!+`OHX-}BbQ2!@|MKg=6A60T-Qg8H*g!H&Cs|ZawgixM$QTvwY55vps<R"
    b"CyPY+AB0A5X8wz3`!-!FO<y(ic^L)i{ae`ahVKC}=%&|D!Qwy4)@8NJkUic0~?u7t9{Fa4H9g7KGbBAe+#piv1>DV^yG)RoU)m"
    b"}I0w1Jcr`ZZ9jsl~6EqJa-B@nL|njM`wi@20&Oz8~|L#smFZ6MpIGqR6q)~v%n0KH`Jr0H|J;6yU{b1a>DN`8vLebnq0=H5~9Y"
    b"-U8K&kMr=*b^eqKKx;TfD;Sf2Bn3^QDwkKW$=BK{4#hk1yGUa7>wJ=0L6~fA!m>ga>3w7^`yt9a)+ayiX6_%{T5S`yn)v!$ake"
    b"A`?n0vFnpJg8z=ovbAdLR1!CBU*P$hHayc^PYrsU=Oz(P<xKT#oS*HTB<-pjc<{Rpy$8u1OptcL!922^)j#LZt7A$3j<((lRsv"
    b"TS^1DP~WEx^AYT!E&v6~&;i>(SfVUE&X$hbpM3=tfo;0Ui-t_WI!@TIqsR!6E=XI~9xTJ_ALZ~NN#<BHceMCtIVFRng}sv6umY"
    b"X4<5v{;Cb(K?ib}m+(^goN=(J&Yb6H<!U(j1tnP6^bmaqAHXSA43zd86jD<=w?yZ$gY%P`gMwqjciGg&>X@01i6lUx~nr&Kl8s"
    b"GQyG%Miqh1AEuPTGKA1GuLQ-UA_fn*)gJU%VITv-j~MUzjd^#q>O=Ln7Ixm#Zq|IeYKh|3TI1B=2K94oVCJjuYny_p(PR~vZ)("
    b"6THYu@b}EUpq`N|`Q{3)@HTwR`Qz3Gsv&|xbD2&a2j}`_m4(a$!0MzSXv%lUWW8guM8ndKAK|Qu~J0{P&MHe7P&6BbVumrIrtd"
    b"CTf8|Uu+jc!K4f;j&Vz>})kUf`a*T@%=CCL3>yD8=j59i?mQo66V1rMVPw#nl2;v({$93nw>1*trbKOZL@&BOs4#2Z5U|CkgjK"
    b"78m~sL2T_`_U{_N!`};i;vX{&Kg&q4<JLh>2xjRnG#*e`9wEG35kYSe6pV|HN5p87x>ZGM?y3P(P6$14n?OD>%+g;5q1^t!_!b"
    b"FTn|r)eT|t&?@yUvqc;el)VY>Tw6^3u5^SAS}-V3%w^xPU)OEW`k_Eq)8;4zII(;$vRt-&_MkN8k%5-y9kWYD!cOnrf9NVEh!X"
    b"z@m+tIuFnlFf$dNP*B=*R*vRK&D}Sn|3TuJ(xU&)`TS{sS4KYi<$`Ar?)wp@612jb@f!qt*~8k>c%(m_0%&<i4o^`SnbR1coy_"
    b"O%0<hKpS}5aL^M-QSebv`8g)qLI_4SXfJ}*V&rPO<Ebh6KM1)-u6+`kJdqjp@u_Q{^s<ppnS7u^WC4V-i<`$oPALn1n*oPd}@b"
    b"U`LU2MV|Wx;66Z9>(%U4QCetJ2*S0&AwCR8an`o}*AKLsX<uTyo175JXi%==|>}psIW>f86sFr$JbO>~}W{pm8pcwe1om{9b6;"
    b"S|~`fcN2f=CF8wUP!wx`jWW<Crw3%KWXUJK`x?lMCrz~RtGIjVqResZ!Z_c!9RC7S2+!bIGu~o7JN7Y1DEN(6yg&COsjmeRKc#"
    b"oC{dgA*M@$j=T(7rJMVHgLzS!@Qu@wB}CuZZ<&Oy+>`DngpLXq`yaekjC9*#YP@hezr35MT~M1Y0Qc=L;#5j>1FkQQk!ZK&(Ee"
    b"Q-%OlUj%2#Tq$&7A(;%BRG~JZidS;`=+5494R?;-<oopcV0zo91WSbjva$ezUZkOl7!F^zC{#FU2#=Nm5jHy2c;v)`e#&;$QM1"
    b"fcug(PRh;wL20;JK&i4cN*%d6d#H|&LqWaKg@9g|n710?q$6iyu-DC;Zh_@>wH6`v=1608QjQ(#@sZ!80*<qqdhAM|b`R6fZDa"
    b"A0O6!S?}bE~fnRtiYNJHMho%*S`P&N&lYHmz0Qcm5+3=}zfq)Q??^b|1PkW@)dATk|L>SqZ!qX0J3Xg3B9e$tY}Dl%#dmozg<7"
    b"_RsaL4KH1nI$83z{ZnHzY3jDjS}>Q9Rso;k)%1w;+Q)!ISc+h?Hl|mBy)ncF4Rp?rSzZ)V?V9Yy)4elA*qE$E4LGxy(lcIQi1&"
    b"XjgSw{<)4MO>q1IICYJu3<^f%o;^#5?4?6z)sN29+*mG>9d3F$}))AG|0>0JLv>n_qo7tKwe-8k>D|B=H^5L+92o+I^yWrj*Fh"
    b"vhk;L!uO~MED7Q?ur8A7sse`ea&%Gbn-g;dCqtLptP$5@AQwy<cnBwM2kGrACO-KD+oC#vgJ7KM5yk-;EkH;fb2MI8L~|u)n{8"
    b"1Hu)SypPY$!&p74=KnE05baTZ!N-?QGQCaGYXO!h#z{@tC^(M804_ixBhm<urN>16cfVx)@GHxL`R|1$d9-Bja;<vN060vBOw*"
    b"h*{Ah7g!uWmJA0EYib_y^q|4Qd!SMLVwjBV+;BTkCRGrp-c+ImOJq5n*~FJVlM5uZ|3a-jxLXct?9WUMWrxrG(g9%`#Fm9ZTs="
    b"CU)j^Yq<Dwc(%+72|X>K)>Pn-r>3iJObl&5l_H(CwME($5@<psv7V#=sZeSItf4^!+;?X%X&w2!{u$QpqIueYU3rC`Yw~=bka0"
    b"XZx^idx8tcq92|;wM1SJ10f0Tg9H$4$Y8$C;Hz?$f*YvNK?%jSuOe6^9zMDYFkg@5tEk7KO8@gP7npXld65M*`l-+a<Uo@wn7Y"
    b"RFUdi17NE3G>VKf`ocTUX$=@Gr!yVy9R&l@d*gEB){;!te{&07bkQI{eDAZ*K;EByyNYYZQ_55!S7F?u)ijC=O~<F3ws3vzC43"
    b"5Zj_E6<v-aQmGMt1A8FMc&-7MrBCpg*C;rpc?R^$e=h^=Ym9oh$I)ff(oeqpDxySj5W-hew9N2swB#R+VC02Zz*CS=Z?!10%(7"
    b"ZaTJUam*IA5#YW8b1ASn}G?oWx3oCzp)5pcrvsNO#R~j*=InL*Tmqp>5LWY=!wOW>1%C!dPirO~|~dUAv4gL=ic>5R0<TAO78F"
    b"k$Z+GP*`T&x54)Q*JD}MFMp=owGU@0m?!3qWD7D#zuMjuKs*!L_Rk}x#G}wKG-eh$OJ^-H{hWLnp^2s3aK)%e9R~5CiK|>aXO4"
    b"TLSj3upFiMPKblm$g<-1MEJ-WxJ*PK32K{UdY19ks*(QpInc)R3%27)`;m)FF}%3{>vt*1?iXTZhV`yI%I)ir9K%#<s2?Sb-5|"
    b"MA4mWvpi;9F(!016AAAHklK4E50O_?3TNK9n1j%?N$itgHFoA6^1sew&MSqPS?p#;=5rY6+-S4d>*drB@5*<nJptPvTleIwUik"
    b"*u^c6FQAF(}<bi}?uk@gI(iPo4go52vn$GZOWQDr+W-u>iq?xJl>#vB(EmI8Y$?K*A)4WRf@T7_jOaRm!AUWQYc*#Ge=XbHqfZ"
    b"1LL7T}J&bt*uPu(=u~Un<zCd(=j&vatxH-@8wy{r725+r3KJ_+>WQeubv3oGDw<BKCKWDh^~+j<UyH<Fqh^CjC3gbw7D??=WGr"
    b"3ILW_Lwqohpr-H9H$6DHuHPBCn8AoFD>>_5ecDJNok#X^XB_<7R{?@=RsB>xG7Ems^1da``4N4;7Uz;tGU9qb4m-SV&f|@U8<Y"
    b"fE<g%s}g=Kf<Z>$ZxBYwYA05iMZZOMwFYXFrAv2|02`ch~G;ordvqEciCrb{q5&nB;XyKrI~RTpR#Ga0;_zc3SLAy#3_iPJLEW"
    b"fRbRo@RkK1r)Dm0s^8*Q$fdUj{ky}ZD?lCDCehi;)xo0Rd!i9Oyks5d(MW}f@(K-Ys}N~sFa*ZmXZAi!mF&Z_O=dQ+c+`~hemp"
    b"n@OMy|Ox1G}6M;JK6OC*k%4p^%RJJt{+>vJFcYmi0+(&tVT|o&Vp_Akd{PXCClsFU?6p>=7rN|}c0eke82oC|qJEG9;xd>sFN)"
    b"|}v@vr5Xl;NwC6Z(oJaW_?pnsnCQhE2-3vbw!!4%+18#HoZ&4)bDf*|QK1zB{2*OrEb21gN0S(P})IRCUh&qBU3*PQ~wuur7Vs"
    b"T~VTir*#-uX6|d?@1;KMH8~<Kat6=XuU!_75nb<5p&`6eS6V$`^KUK=>G-=6q@^HDiRIx~D&(&MvHpZ%_k(x~mxORkVmxtk(HH"
    b"$D&K`TOv&1?(eCG+L#ok?Kb5P+<aI|SaErV^?5wzR;071HV?E>y~sBl0TsH{k6e>wH-t<Eyk&pK)PX4QiJTYED)J~mZ<{-L>CG"
    b"Tl2j7HSeI^-e^vH~X`ft7{pMpbLsClEAAowE)KNo=oY^QAy*BhCtA28e7kJFcvZubbJ9Jp`vQL0gJrle2eJyq|Sv|=z&s*=NI4"
    b"PDd#(~>gX?X852u+dM5fyz>1l^>C81|=<+PhX<2cvW5O`i6kDiXt28oQ!F%S!-n@R-BdZ=Qq%X}HaC~CkMe0>Gh-39I<#e;P%Q"
    b"Uy`TcfRfBH1^q^roCesj}u8MXc0u?5Iok$l7#9`N9L>&sy7u+Y7OY7*O@6MD>MmcbQCK^5&3Mi&SqCRv%=2<=sVwVj=OSIzv1O"
    b"<a`tA`<>DFcsaQ48Cfnc(zvap3C`^|R@?bI2i&O;%LV)vl6cvQC3i5&SvE_+lypi!vh!!6Wsv-KiJN-8e@_R@8;!C#IutwUa?a"
    b"EAzDrTFzff}Pox<_>^HvqJaVM1woh`ueqI_-Twx!gyt~OBqt}1OUTQj-N9#}e#OwkqZkp<cyr=1^Gds-*I1J#;&^gGFodtzY)l"
    b"-j)ct*&S6`%IT_yo=#mzp0|E>&`e2I4rO1r<eb(vv__^@myyyCu}5P()RaH+TZD;aMrjoPnzrz(m2CQ<RbJ(<X~RHqH24#r+9!"
    b"tHR{iofLg-$y-xJBc^pl!cuiJ)+Y1Q+re(0{w=M9jS82X1F5t~nS%fE!a@)~8CTNmNQ(PF5i~@GfZ8u7C=UcWZYhFD1Jq7Slcc"
    b"3@hCgF1D*=nNp?=Tee<f-QmqL??`mZAz<78FsD#M0$Z{66(N55Kg8Wfll)Uq?3m_NpMD(v|*gRhJ2TTjJ3S&pyXB&*AWWULikJ"
    b"5A{B)0#xrT%5saLaI|=O31rqkxGl)fQG%#eRYho!ymyCxwTKLx9L!fO7cGf0ocn9bb=_n^Eu_}Wrrd*^{$od!b-f<W6&vK`%n{"
    b"{w*X2I)2Dm8NsgA3}yt`$r>r4c0Po1D97uzzuOZjXLzi><iWE{mNQ=pF^jT+AI{w&FE*t~_ElYm@6L~;18`nMNUPr)_W7>;^U8"
    b"V99C0F_^U|BYdPO<Q=Q5(1uJfec)oW3Jg;yid37QDHoj4U8PCT+OqFV`+3)PlngeU~w1IMJV)E9RWO;S9~wJyM1e(|7WSm$a9q"
    b"B%x_ZWiNE$yD_(cx0^<l{<t`uFCs*iRd14Q?MD@DLC49!+DLOB|@At_)ej2#Db{>dC2Ih$_2nVh)(-+Ofy(YpDf!k#}7G#xvQi"
    b"X6W%+@%LAo#mm=*(!IUYVPP$b3z3@U;v-BDOUy&oe=~oljRhClZXi+FZdIBmWdR8tIf>^v!P0PkKZu&N=09_Tp6<n-m_+<(ovl"
    b"lRxC_5$uJJMt9}P-dnt`y~j>hw^1qePp5~g=e(wP<%PJWn|;P-3g^6zC|5yxRgBj0e?8Ee5Ba+$w?v_$&iFs+gVsE~vVSc#MG~"
    b"q|7@ML2n_>(b{FEhpxjc7Mj(8f>vv0}O?U=TLMHn2}WgcV9z#rgh%;*eGj-unNU8ART=xyJ9s*zgebA<zX190mMpxw+N0?!fOW"
    b"u#qy08dZezNM`j>7e|X)sJ~(V6=>BY^V=VSO3LQpMgvlE5xHPjHMMuc{GQgFnuLT$&pnSS5N=X3`;ow{lcjUl&mz;DF2EGGua-"
    b"%Gnf7vjhBPGWn77KW*VF(Yb+Kz?`uk&UCw|<kXP<sX4^Z{XtX2m$vI#W)x4&(OnJE8?fE;k^G8pXmiC5l$~sRotj<8mRb>$5ZU"
    b"Y=MC5O9mB7+jS;J*)(<4ZTt6w7K$WvQ~ZA$Xd~p#xd6+H5C<iugP$3EMF<dkd<w6+Ekkfic4sX3ozS;DDEF9mva(lcg?Jj`1o7"
    b"8rqlSk}L6IaR<5yg)nW-S1l3J#%1KjASw<zU{-R*z$&Ius6p|9^KC$?(Rfz1Tp~6}=zQ#YmW=Wp=WA$sUU_8$M2n;XZSK!jg~V"
    b"C~oKh*X&6PCF@VRkmTXuDZR)ezhr&B`Aeb0MhWD)|d3HU4)-{O^wL*yU^{dB_o?xXkP$k_GExoP&+Xb+XOL}>S3Ku6=CGZr4DI"
    b"Y%E~|L@(K(tr0+?`KOGy8U*0tM35bNB0Ke+`J^ou!xfhsf3VkbX9v~1A4_)QA*R;;t5ov+PbYA?XK%&r(}=UHC4%FM#=uU!E~x"
    b"T5Su3Dj2V}(zNeUOj~3^9KT>{Hs5c3Auw2CqwDnT@Awf>o1C43K>I1d)pO=RYyV*+wWQ)6?F;0wNzI`2>k{Si7-s2~ejFugf)u"
    b"C%5K^K^BK%B+9jf_PU36xoApuJ-|RYK^n{OfyrHyr}-(bG?5D)M@5Jn-K?qJyS&##)}xzdi1E>TzU=BP7MqG-#hh6!W2_OB?P8"
    b"W@brfk750<>9jGu%LS9gk+k*wVj@846)N#NrPUTqQ@5coxR)TQR~S_@xPlw={IW>B2_BQGO&GELHp#m#QL3_{RfNYMWG!jL!yx"
    b"?HW`+B5<s>Qn@iUgIONFd4d5v2@tOODQS6QW*7OC%qBp<Cj4JSERpTJc2mB65oMV-;{dvgn>mi)I);EgJZ!fhaoRz0Rl{{8z&V"
    b"V;Qo%Drq(Jx%jz!YPM&)Wdu7nZeu2^gHsroX3AuA=0@T=|feI1fQYA=a%7t^u4g>^}(tyRFm!`9eAsjRPdABZJO22CTD;{vLpo"
    b"0uF`R<Z8lBPrFr8Ck!BvLq&&<^o<HNW2}M(C8(5H*r3Y^vSR)UBt8x9)5~r`&XKu9R5y*<ZbUPp!FIf?+PArxShr3Zv(^YsP%@"
    b"@AE@u%T8wP{AK$G#-1GkVZfejSTq?cl9n|1xI+pSd#G9#k4yB71{27UZ`;?gOT=1~&ify0Uj(@fU}wf+!=}=KJ-cMQP6h#F|O("
    b"SrH*k^b=S_aMAuOKjQXZ3bwct|AWwvf{#bH++lKxWjltJ>@K*T5xgJ8avo!xG@c0kT_5-qcVx1qOqVu!WhMw`Q%*dO-sV{s8}j"
    b"5VkQxBzpI36L_c-fB(~8RB(X~>ZZlS}^9@HdTY=z$~qg3G`iaFT??;LNE)&~9$4v=N7sga>?Qx~^@L*q$O7`qn7u~6E?0atky&"
    b"GMY}GZ@>7-spIDhiUKY-`dOQY2aVx0-~uK-ru$ckz4q#)i6gPi1RF}o+Jop2P`FRNIQQVxo^3(zal=%$e<+JV$&L4pvW^i1|Dw"
    b"0ene$`FwK92_P&~}-7wM4+p6dYB?m;walxfSTvZT6*G~yaBzN0g*f@Nj$umilk-=Ho`~4e@8;Yqm>-!ZS1i1kTZwYn46IXrk-K"
    b"fL6Lq0E_QvFw`jC(cLOPWg8kWueDdMeo5W6&FBy?m5kf$w8jA_c64x5DetbCsCrqumpCA`M*yjh+4`U1JpNE=SEK0Ejo3R8wHW"
    b"_XCkH`O@rve+dc->RqA^5?($P?d=au(h1xJi|@&RmTmaDH0QRk?*J@muc)NDf2hO@d`fpsJLqh@47aZU_8pUI)Uzr;Z$nruE@A"
    b"}1MA$@UCJbQEC~G@-4aEZ6At7!VDxAVbJHI33gs<N(vU^Cz1!e1|>Rn3X9Nu!y_a~UC0k1PAO$rG@V+9DblCovqCY~uhfE6NVN"
    b"Fcmg6UJi8G#aSi-O3^m8?OxhEm?X{9z*w)&hS!jBCLdr0&FZNvRtL7C=;5HCUt_gwDZQ8rZbib1jDqhom(m_t8ZxWW)t@t{paM"
    b"4BQ_CuE3hYV>eI@)?ZH|;bA`_JgK=+CB1g!<2u+<$FfD-e9(a{#DC%~-jguJ8=#o<;uraZ*_h@MpzRyBxpB$_^E87`c+(Lm4{i"
    b"m1!JfZA}TW31s&MLS(yB}1|mV~iY4cIYtoxyB0o&x7G)CT9Zg}B=yFXI#wDMswO4gl>Y#YPbPU65KnZ|_*qnO@=JEsU}&_AZKQ"
    b"j0|KkD3Jgy->E30B(~+r|4F!huNedbJ1Q3!Vu@i*g>^eKOyv;Uj<SGwG8>ynCQ@jq&n_S*Bf~4JTc*nhqDHjm87U`2@>MwOMUu"
    b"7UxprR3JiGE$8!bI!Zhit|?In5;XOg&vnZAb0^xf7_DS1`iu?r}NI49QRumJvk-WUqu&u!{?Y?3oB_PR#AUMEElGi*5>Pm(+jq"
    b"Z6sh$cL~7p-~oWrsX$H1~^yp4D0qIa>Ubw5P8qfe0KY4i(jb&7%UL-%)U5q!y4Rb-`<i{(q=>39Fc7Yh_^pw9G%9B!SR5S>9YP"
    b"fZ;!z>Am?dU#kx<o_cZXA2C}ys^s8|6lKAYY4X=6@ur@8v8MjGyQ|{f{T#sc6Zj8!^5L){n6$ZDZKk;7_rcEn}H$Cpn*Ns4!{r"
    b"wSAUJ5uf@BbN%8|5#t%%QJon6Lor>S@pHRPg89)&st;2|`)FL3Eea(VP>4E?UT4B@}MMB!t5QR463-7X-u!rB^fq<hj_=fI{cW"
    b"n3yHx^P@3cC_DBVzl&mPrCK;fFM8+H+^RCm_SWX>NfSs5B|DtAS+fscD%aX$H)4?T{Wkac7t(6@p+Q^!W>lsw4l!bpVmiM6!AQ"
    b"9#&Esz6)&1V&W$aNQ+gm9-0SVTE9jy~(f*^-J>277&DseS3O{zo>D|(Ge1;a{&bMM?&Ws5ljuht!7H%`Sn>sw<=(h3)<dn_WwG"
    b"3_LHJw05Rs*@wnGANTQKc*qT*Nr@gw45peEsF!*y`)s{{gQ|O_gB}yhPuR9Vv3dmDmn8kJig!T7xl&bq9}1vIVs9Onny!C%Pxe"
    b"iV|aOIscWWHOXkTXZXciYQy!T?u5!G(6WLoLg)??wt3h)wyTi9#j}oX|_MKk{XXh*vTa5(&PEt-|8e;BkF}KU>qm^SkCfg$XOP"
    b"%bSu0sV@f7(<T;JUBv-~r+G$s<#~8a$KT>fflPJ@S*jQ*xcfMH2sibfqw_kV0=Qp?MDXeek3zSWGJ^2emm)+)X9Z9LoUL<6s&8"
    b"-oyQlNPa{tK!EV=7zEp+PB~%k^7!@!6rkyP@6tehpS@aOf(9TzE*<A53{$STBhTJpB+fna1jT#X0>>?S`>72B!rGl9Ci9@XG;<"
    b"3mRloPz#ePoq9+*M;nu)s6_n!sO8*Ru-ei?a|nc|ZVfD}$e+q%mkq(*C*ZUUtsKMSO`y`nX`j&;J}HhTkVpqWw?RN`2kjN5d*;"
    b"M9dlz)?^ro*5+Q?fJ&=oI=HK&Sw4B6H}oW54u0UnU-6n&6;#J;W|;RHMN@3R<=jRW^mIeeC!rR?#`Y9p|4!ej~VC^n2Ep6)kRm"
    b"4>63ise*fqi1m_0q`ltk=t8A0Yfz1o$|HG+oY@QaM$m8sAM)q6{8Lf8Xq+)NCiJ%Q{$V;Wtv|iuQKAJZw|Cm{E&<8P%{?@rzRf"
    b"rm{l=G@6k=3JvB#q{=UyB<R>$VoTi_}%%h{ox{cYXilRw-Sav5C_J6kmU4vj?N-=^l1e(Exh-NfYMadfYDL-^Leb$rjHqfXh>C"
    b"marF~EC;vVEO<jq3=<X&TT<N4&B;6<B=lSbUs&@c?s4>U+12PpL^RFa!=)i~9r~DK;?oIiyI&~vR7vZ92JtQbz&r8)kRY>k2Z`"
    b"JDa0-k`p|1u6dI=efdxC51BOwj~z-8n4C#hDu!veAWym!<A;}7=%cnja&mBMxCXZc2pil%>35?aUJag)CfvXg*8z~CK|I+dWWN"
    b"MrFe%u%1NHb>)LY|BFxapY-!F^VQWpolKHI?N{)Z?vc$^RLe^TW;u+uAjmp=rT=}jlA=eHPaTUP5Kf=#}TU)+zPQ7Uced?%ex@"
    b">6N~yy8&Xy}tjHvLC)X{rpg@3zWu_c>@aFtW>cq0i^shzNQph4@s)zChSfo7K5vkKG>q0(`_P9=1WVE7He#tkPBW7A0UMBP7Hp"
    b"c#?GO~F1?*lmZyl?Ke=<4~c_KA@uip^de0&w(2Zuu>GW5(z7Mt0w8CI;}-!zV}&3eB;U47n9WZJ2#`jPw@Y6aBoFt>y5}bFN*e"
    b"K;GFAs<n7-{Kl~#sh|=rkkgrW-Z6lTJ1teYKa+Xei2=9)MaV)gnkqV6xGiT<{?#TCK0TABpawP>%u8sbB0HuNMESDo^usJe*y3"
    b"N}-1UA=;6Z#ME`u`=%wD>Hxx-zsyT#Hy$4-V3>%jQg^nu}6huC!&t{l;UYs{-@0Z)m1j2Ghjll{|Li!)Ew_;PvtqabisdDNST#"
    b"y#wgD{AsAEZ16JO+!~w>vyGSE!W#OPx(L|Nslc{$@3-=Pd4X2df7sBaTh8aZnhxdRKKcA)9KUN_U<PV4X?Z}SYV!nQb$Oib=!)"
    b">ENgsTLObKkT`l(a0<Jw!9{K<k-@WErDlepwD}CRFfqW#fOGsg%#Im0$0e}58V96F;4jkRncc2#zN;JZEwp2Trb}gw`pHyikHz"
    b"_h(oDyF)|8+SVoQbZWt|}y)I4+mpHIel!0;IqFNk{GFr0X#ea4j82?%qu5uSs)+n;+pc8Q%INULfI7%7e+E37V{~5v*`-TjP7j"
    b"A7hR)dh9t(+RyswNX6pCxr-OS^SQ0FER-;KzR$4FL|IX0o4w;gky#k~5yg9x!#-rxbobm7ugvX}e79tbqCM3+FF`C&D1K^T3xQ"
    b"CT29zXs;)@mUbKk3(D^@&rg2$R*8iS&aSdVMVRmY>0wlP}Fhhd{y3t91%vh+;+DZczw?(s03)^Z5$NDV@|Y<7QEEJw5w@Y)+<H"
    b"<O}|sMw`DD+vjQq=ERAYxCqw@-qE9SZe%kV!cOrn__;ACr28$L4Ln2&dTXDS!1a3l-|7w{Mm?9N9IE{>~|%|VX?hplg@#~ABgP"
    b"K<2|&IlATOTMN_eNZY457!K()LoOtWlmMx0Ti5fQ2pe4U1La*eC$NTETD`=^t9+ZMNV>4}05K$`!u)=Wo45f;LEp@|Q2fQb(yX"
    b"w;ZRXVW~B36%$QP7?B8@~wK(gA94pj)R~j7M{|_db6tFv67L+XcZ=fC$z^XICA)K^}+x=eu`2j2A+U7!+)RPK?5B922{kN53j3"
    b"d85HS2~murX9jGGwIXFeJ=rL70uL5dna^K_;`}R~y*u9^FcqL4dNb<|qfLLXQ^}tbjJa-cN(2xit&V1&ZIEk9n4(^?`=3}Q$xU"
    b"c=_35M6e)tYKiiA)vv3-qra^WuVot+;yhBUNyTcjk%_I9|?RL~ZG8QbUz;Lr3EesoR$JFZK*lt7x_1r_CC4L$bIY#r2V*1A4H`"
    b"oycCV|@sr&DcTWaey=G3{;f|RWVcaQJC&V8K<K?!icwc>;BpPc8!b~I?+EO<M(CWmZod!D@$q10Ry!XHusXZ)=95^;4Jrq!4q4"
    b";^=`QZj7&YV>XZ9$9#hk+MlsFhq(T)O-QVlzb0F&}*j+DvABf#^24hADm7oMy|DS}gv`GM-2pK3GuF>t9Z`Mc9fUVH$Gg}k&uE"
    b"~!T5oW=V6WGaFKiXui8T%-CNm)_>4Ts)!dQBXw_=b1XlQrEop$5t3>_2)XA5<C~fCn~ch*VXlQ^GjsUE4$bu#3onx2nR9G1G#A"
    b"x<Ll7_zU;ld;S#6LT=H65Ak+~q*=y*x5oc>QO8cS3?HLFuP%_Y(xTX5TiNn2HP$V12*?mtc4N3w4UaYqQ!ccR!&?e^1b({AaBy"
    b"}~)>*<)a5GND<TKlS^3-t0#&W976(^I8iT8DjJa!ccd$|VXD>6wHeTvKS{d|jr$>d{D04uqF;wEmsG6UZEKx8iAL*BE%^Dfzg?"
    b"y;x=$?96&?j5Ivkrdptmlpc34}YgUbCBC<Akg?Fc_=~+8yrQd65}T$Z%T<#{~m=RI1$cb?DzJvt3jV9gpPLwzkavLCeVAJYai7"
    b"Mg+1OJ9*~MIkFpHK8t#ecC6TKQw^1<qnJiT7`2DOKhJq)LM&6$5#<i}cORJ{-6nyyG<1l*mli-uo!dyI>vR*i~+k)L}@O-yxSo"
    b"$WpV`g5O;Wu(`N($R=B~E%{yQ4`^HK~$gai&?Ip3aT<#^|@h$4E6W7$(A+VKilAu0~S$$0Qt_%qWg-BStQ@<C3EZn9h91o4D&K"
    b"7^8B#-P;6WyM?(MeGz;}Yr&9rBirN&iPFtXe$6@kILm<A?nJBx0qzlZ0}J(cZI`(CJ$zenVO!*8!$lRgFT0n?ai-r$|GllHlzn"
    b"C9cl$KFG&!?03yD$8_8wGOf%n}~M}&2d+aO(rVroWupgV2z=_}h?N^$Io#L{^S5Mp|ofS)XlWf9T%x6zjw2tq<$_fJ8ZjfP+SD"
    b"~w5i)rg19bMb~}U|3nE)&rJee#%KSY0{}@D2;-R#;C(s^xay}=NAK-?0)iod!-CL_K-5O$RcVs*nG0CnoODm|0ds0e^AI?q$Fm"
    b"1^n$BsZYord8)s>9F}hW(6UAg@0_{gj+~k92A)QPQeuCn<(^dtPEYVZjxf>fOC8ONumxw~}Al}t2i2#Hhidz@!LYKaE@;>=TY|"
    b"gRLIKP-=jc0~fb1Dn=ZuIZliM)YYt!|Fw!NH+nT0+Y$dBEN_!`g4&qA0+|h|Fto=i|SvO~OFnzdl8XCx+erSF(MV6yQ1piTCuP"
    b"y@CW?Vmw?=TT9shdl^nw=OV{p6F}Of-cf11r#n}_c}+0IKGp($jU%afunHo^!{&WH52gnA<YV+8$uhkMlx4QxW|)ymnz>mxCuJ"
    b"A17a2*=53A7SFX*`Cme!3>;WU-lI(+5XFTd%JvI7jVTEWAEV2W#47Hr2>%52?)3Q?#<{$>&1Lj`cR8t&d_2O86i;;7ds#jMxy+"
    b"2S42Oxu-oP;TYA^L+{7{iU?S=ZrMNS%}*9G(t95q>$##e#eV*BcBII*azc%_yFG2oMt&lHq4_8x)T9w&(w(6TgqbHnFR|ax{^f"
    b"JC;!xQ!*FV;f0KA_O8aC^*8>Zef)Hy$V1N|E(->QbBrW~-H%v<I>E%Tk^1euGdVCZ|F8Is<hNTSa*T8m&`s{q!B#!`c*8Qc*tF"
    b"I-lt+^RItpvDWleTVhVvh6AEx0APQw(?6F%g!fiWpr~a%s~~`vcM$J)U*utD81)-!YiU9lk$Va1x}uM{Hhy7an1g5~+BtrIZ_f"
    b"#^{>aP>6hj49dNHBEPIL?PigU(&1jOAk)C^Wt!@V&fnjv9^~;JC5f8ZbZfEv<M5;?LG-`-@l`bzIV=P;NM!`RxqOv>r?C+g;hX"
    b"}HtoBBfH7zp@m*pBP6IWW2cSn`gD+PG20t1b-eP>dgJFNw(;e6_AP9&+;hR`O-X)(mVT}8tRb|^(qar|qph-ADp^(E8SGd;$>-"
    b"}#4+Pf}+kBn=~=G8cR=mDSD0Hl&83jiYS7@?0``66`_WF-<!QI5CcbZWO`o4{5TJ%)6McGXwV;o6UhvME!FKETMK0rO;ov<WN8"
    b"EjId<O#%_jPEEK*ElHok(77+LN<U>QuTx=_Pgfu6ckhKYCwXGkQ^bxj4J+2e?0fU#Jbs7l!;+8V8Ku=-)JfT~eQvGiDlsJV~N!"
    b"OBh;*@Vuc)stOHSnR9be=))XhA6sK}grTpjO|T@rSLdm$<>WHY`)_SL`|KRiO46tmf9ya?#!a_(uI{Ed#GrlV6Bim1reAh?63o"
    b"f`I#NGG)mv&zOJC2{^7zz~fd2qCk+AcDGL3)#IL{Te8kVLLM4m&PCcKMg|QDf~|p(V@2ZpL2eJ?e_a0q#x*rb"
)


NEXT = (
    b"c-lnW3zFnGvMbQ7Xai}c4<%9i-&o^-QP%IinV!zdiqMC2y2AnZ-|-&rnENs2IOlb2e{<a5Ip=*o=h(Nu;~eijo@ahDe|XM&UgN"
    b"&cFF(BA{PuMo$9^5>{f_+kam;gE<NWsh$Y*ZHy!U+{&wTImoo{|)oY#KL{dwQxxWDc1e&#W*`^=Bu?RduZ9N#|2x1Z<pY=76B="
    b"W)L?|Nq+OcIKm>V}8&3JlEy>_TxM5d**K(`*V-&dGmR>rf)x<Yvwn`etq9N?(3UR{>HuE`!mM4_UqlRI~R1k`xx`heIL31<2lC"
    b"o@`LBOzi)f;dC!&G$zRGBZ+|ZL+`ruCbLQX2G3PhlXMgtmvWNNR?sCi5o{PQCYwqVh@&LELFPA;`eBhU_%A@@9EZ^rm^Z1{6Zp"
    b"Z%RWAhwy8)vS2&vkvbPn%c%_L;9e$GD$7jc@ZXb9u*^PkG-jm%TrEK+itD{H<qh&-v`feZ2XKdpn=wI?s9Lx#l6}yXN<vN8ZEX"
    b"Y2~Y*=ezR!XCChJ<*i-&{^kw6*FBFs>+Rj|T=_Y3g;(x8clPG>+}EA^oVmC>E<d_Hum0NZeC>YTcP=(-Bv(A2FTa`(aA#Rhd06"
    b"L>@63DsvWRjSW1RWztgQU&xcuq+<@2+I{+=wcXU->2F;C2+nR%g4{&VFe+}nHJdG}vld0urML_YEv`E>uBYmHoa1zFX(;{1DF!"
    b"uwqB@y+wf0?1lD&f|UVJMT5mIhX5IXL05Q%=@tgJcuvX^L!p+J|eF?OX@hk+nP9Xtz+M3ZXi!TZzDI5^?v8dvLt6eG#5RyRJ@%"
    b"$zg%qIpp}sieCNK+yt%x}F?KKO+m7S9uOnA*+Cf{sA=@EemrEJr$T#eH7`gGwS7w{!V{=1UXW47pU!L%L`mU^<T&2a8_nQx#S)"
    b"ZS0vS$nCj-F?qxvwo3YMZ|H#+g4q?<|$$%A@+OJdShN>Gzpy%J1cZ-#nHqyC>@<_nEhyjdfqv@wdO(E$_MIVP|n>ljW!Tok#Lq"
    b"Su9x!`NBMaHyiD<>GCYE*BZ<pU9aWkMP&`0*_YRu{dRZ1WJP`B7*=d<<o49_wDO$ZY};&Zm*nMT9p+)@$#mD`YO*SJuQZEl^SE"
    b"+3UgVYkk=x3f&00<*u$Z!-xAEpnJ>4&VWmukB$@%AzpqIOGr+L@e{8#>d0zm#&B8@edH+1;Utm->E_s#~~vzZz#vhuDhlE=Hsd"
    b"-bx!muW$5>#bxl9$(_%;i8^w)IG~TH{^9CN@hPNNT1g^4q-Vz&-PCsd$XAHKu50DBg(qZj?8LK1kE;1EIPX+a*cTu_mg+{?r-*"
    b"qKz@p@`*CeE7x%iFDUeO;CA)Xbexx9IU9$ltn`v)!%4@$G6)pKZq$^KsPu#R^eB13A<j?NxA&>peLe4A5J^I}&nZqq!xt>o@$a"
    b"{XAKlyDJu_fH(l*!i5nsL8*_BoTpj4OAMD|{U|*RadK<MTkiY|Y0q7Mij=^Z)YPvM{pmdRFD|II_jwTvT?Vqb|ot-b12OLbJH?"
    b"Tu&F^k>e!6|L=M8ZQ0xj7>Pl7N{Isbovil+>g~M7J6(;l^64HCShEXrn*vordm`p|b61X=EnzbI_OwZ69(vZPhnGi~&6|K{o93"
    b"LdWpe@9%I|jPCwYvAw{zw(CaPwwKe@4N4^bj7I1fE<a-8p$r<ur?0GNgGIE`)LtnIPSY$oUNpEaEblEskVG#lFl%*0l^_i!HPT"
    b"JiuBY_hI<f`86u0rJ?ho3|{~GxwhWlN~dx&YlH%Hu>jgg^&EHh?5wac$FI+o_DU{b+`(MxvV_k9MSpQ?Be_=$8273)|t?CTj6<"
    b"Cd!j_X;<mT5Uh)_`iPr}6HF<IQPf~{awCEDQ6UUtfIqaUTc}dp4V<-=?kvxx4Oib>vKRNiW;o1|jv$V1$at#TJd3kxF9!Adg%W"
    b"0p3KVOw+lNItgUh~)GMyE4ve912!2~6%Q7ng{c+swh7_mLYp?XfKU<SzDt2b~q42b=f2CrBjs$_i+(I+|1^eq|HpVKoQHCe4b?"
    b"D|tn{JjdGw=Ga(qI!o!b&4&wha3?5cDP=o9c?w$|QzFULLq8klPCAoKlOVBsif-T$Ruah0D^GiqLL@SNd12o4pFheoJ-yGI(Aj"
    b"p$Vh-^mTX6V<EQ)N&Gp`_jp@B(~k*ATzCIdKfwB!P_(en25G>$D{@pJCwa_%?VBA+pngGuDh1ozKtkfR-rk+FUIm2H&3oIRT3!"
    b"$Fx{>^MFITLB}_@o<P*@=2%iu8zittE=RYljaih2YJ_7i&-DZZSqT5&6|8R+dkVdOFZYpNIsO5F?T6!I(TJi(q8*i`uDiX1clG"
    b"3m(7;X%6?8N^EDI7DU(N*PnYNQ>$6=GgA(-fxngJ5SVDFdSu(?COBkNc!~`+-lkJk<cEk2wR%TA^*Tc*0HBrhV&8tdaJH?+z7V"
    b"f~wib*D9xtwb`Sq=G`#P2+{tgZx`$91~7oK*XkNSVL-CBoY3TmHg%I01G+J}WB^F!B9%c;<<DG&!A<oaTVf>b|xdk4eJw3X=m!"
    b"IqdA*QI4fN_w4XfPWA|tSqs)~Ua_5>q&9&kOD=mRG3B+VvO9962?ahbr$#ngJ}zJFa<hhWv3V#KOg<nhC3`7fpUcZDJ*U$rYux"
    b"Fbca~f*TR*q1==icXzQnyOS$S3#cJ6Mw9hzCQ`JMdcCJ{+)kyW0|(}!inI4<*!@;tM2T>Y1wmM9_dyyXqAgE&z?t2~+iUoJCSJ"
    b"6lt9NZPbn&pAZ$V!l4le0l<|Lor)Vv^pK-x3j=vJsln`2=W_=$jJ(XUokb8=zv>c;mc~vk?Vjv5^-0!ys{qiwzFgs$P(`JeAGy"
    b"}na0a3BFB9ecA`e|jqHqkcoU<po7`7+sp2GuNK%o}2b{CZ@tZ$S!j;R(63*e3CzRvwY94QSBpvX69r4MA1;i|XEP@2|OEqNA3Q"
    b"!L8oN`(E$-Np{R2un~WFLuyUYd=Oj4GQoJ19wjG}}3ngYL``_$YF$u3a_o_OBdLV0nwBnb$3Q%R!f~%yzdL5&?5JGL=-3pBU;5"
    b"B=tJvBPvI^iTW<5+|k0&Vro{DqkXp{9PD<F6I7y^Z_5`qh0KB6oH2nkv01{Kho4m=<<AaP&RFP@#$0m#a(*r6no==0pG!R?DS1"
    b"#i`m=4ay6vVUo5{eWPD6^7!);40KW+ECeaFS7_HdZw{^eIfsAE!EkpGqH?-JA%uR}JMmz!stW6pNjd}Wd^3pCMUQ#9m>-?EE@z"
    b"}s>AD6DtKY`!cj-y6yH%YQW+%+eL|giRN!o=;d3<j+<gx9B>vKoaG;6J)9?@vN22E0(6_(vy--mv=Wq$~wsc5R-Erx$P{?tEXC"
    b")XqH{BGAsS-cFf%-Y9x_MHg!Ku-Y!St<DQz8h_QLrIaIR9Bv087kIX;WepY&RR5n`vc9!_#x*Z0Itn$A%f9Fw}G?no=%H#`tAq"
    b"UC3&!Ie(6FCPid25#4JDP<~d6qIduXl3}B(7vBOfexrL&A`ClWp)iuJVc#<8vq7q)Ce`!Oy)wJO1(vWLDCIp2zvU>+;QBeU@UD"
    b"ciza8fZ-TEn|Dt|RFXNlhvO^zHa|+alGSIKCB(=Xvc~dO^6(QUdlZS2x!x2slGa>Pj@|rQo?lk(F5$>S%_2Rm8=E|@GBrRJd^V"
    b"(wX`hI9S@b=$cmJAdH-XVoO^6jVvIuf&sKN56zvjsA<25Tma>sd`r?fAd@0OI?zKVxe#S0HAHkCb|KyvzbMH;}#euL*6U5Uwpv"
    b"PkcqJh_zY*}U>Rh)u<s1M?D_KM!c7-`OB{bFd^(iSgMHxuV;7pEZ?Dm8@r-v44t*JdS2q66SZ+MX9$ETpzDA`yxBdCdigjTIbU"
    b"f{&U}jF}5VuSycIc$=+>4<Qis*mmI7Ka>*8RGkK^vO_B|4Uft2aaIAA8`=#i~C^D0^oXxiP6HZBiLNtZrkcuaI<z*yiw0l<xl!"
    b"fN)+`XfG+Ur}By5;v0qw+*-$6RW*_$PRHeir0872kOW`Tkwv(1YC3on@Mk*^?!Sb#6oAk`<j*m<Q9UbIU5pE6HJ+%zE$nDW1LR"
    b"rxXZ>gj4;vH+$?x@!|Q~*^9{q_Om+~G>~_mEJO*Am*Oj19S%swOrS{uv_ZvkE{@BYfAy@+_REuaJfq<)!`!m2vkMga5-+P<I-G"
    b"s0^h<2>i0#|61!$sqUPI2egs0b+9*~t!kWni;<DIXkoZ!gwK1OT(loSwxteGQk<AD-oA!TX${akbM!$i?M;%D?wOn}dSPoJE(`"
    b"+*4>X(f}^ZC2L<l*yCLjl$_3HAix#q&e#6y!?5r2j#qYg~$T13&_en<W6(xS=*<uoutd5EciJWihX$2sq^3suYLN;=p?WTFj>-"
    b"_U;mVHmw5N|49c%&@#UNbjeg#7V(Mw*CnXZ?PVxSOisTCti>@Ys3ABe-Y3t<qWo6kcQ_hlLmIb1^`5-{4wsV%sQ=LNDcZp+7|3"
    b"9ags_1ZHT?q}v<Pw(?0P+E20nayp?C}3`sGRVeQH1t!F|e7|<$Ly@Y$i83<qQc_TYi-1cKYcxn!My7&2oi^`S9F#VwTz+CY%!`"
    b"_0^XP%ce=HdwB=fSFEE5^zNe)l5-b%`c_zy{Cgb$xqt+Q{9TbH-=975c{yN#1iFO$6iYc5<zb(qR8a`dwgK}JF46KWX6%c1TM#"
    b"}bM@>%f+C$mD+b!8vY9Fmzvf*>hXMwexwu*A0IPqU$nA7TL^>@ISFLj5|n)Pm1C4~dSiZadcvR|(vrn#%D?;S`z;C#+lXVxv$y"
    b"p0`)k|6sqH*f&xU#Z<F43z8w*qP;g=D@wIfZ}9XI0qy&znly@fl9$<LwT8?I!{>Up)-&$mc+Y}Cf}aLehtt>PPwm<E2TkU^Q6`"
    b"rJQdofzA5P6{A{XkhJY!>%z?J*okW=2ixlru<R-yAUeI2W;!Tm6LnptUV_86hK*2{&;QnDHK(BIsIs%hm<y#yX3fkQfnCris&N"
    b"-4j^Jg?0IX#zrq5JIy_{6g$w>{<_i%|WTJ-VIBsv>NMGW5Lr^-y$=_0KkaL8WWsDNZhFUBSlu$>|y7j<2!u@|=BBBG(khzY6$v"
    b"$EM~?cH+zd+$A~4{>$4+f|*NB`SN;uIzDd4{(*+x{#qAQF4^zo@j1;_?*{ahcY8`IPKZE0&AC<>2C|vgmta)f+CeSH%jzEhqaM"
    b"z4FQy3IanN_+-TFW|QRXZXbg8bujf$BBoNS>KbHFmEW+FIjDGO5TB=uIRyLEyJ&CSYkR3ExADfbTum4C~hUbh+`&;KZ(nLMw1-"
    b"kwRmYU4JR?y?bib0gg=I_=Wz^XnVXl>*J@$9ckukhzb<tz!c?B^Aq=KY9T8_C&m_-_<5c<{>0Iy9<vv8-O}52p~VaihDzqY?rp"
    b"4V4EqT^NbVPQ$^<7{T7a`l9gP2P%ky1?eaAz%JbD=Ih;+cAd{($20D*euBMlj*qpD+o=-}UeUf)0krg_20WV*X6DUbEWO8&pJA"
    b"@{b$jQ3UF~J>3n18jBWfZM@VaY=j`$U(k>r0~vs`setvxAbbNDJChv+Lbm*6Mo|VMu7u274WjpZ1?#VZO#Y*e_|@e)V#^^;7Qu"
    b"?(3;eDHW7%v~)WmsKWaGt;8S?QgwSYQ8=YMaOAr|EK9j1<^w-dPUcw1=4us_MKq2!EOMN~C*G$hVxPCnH|LY}1!jHaXI~4&_GX"
    b"jM=Y3^gWcN%d@u{bgwfb(2n9z>1V7WJVdWpx;7@P-{FM^Eb4>s#Idorv1Tp;SM2imq+D_z@O8P)Br5E91r0<ihTy~l4pG5Pi9d"
    b"=M07fdJS7So4C|YItRBZP}6<Lp_<2G+2s_S-J||NFGJDVeaA6T1deJ-+O@rISF+NJ<~*(Jh)T8Q(l#<Iy(kH<XPl1K1ca+H0#L"
    b"&8LcW3Z(gtuaOmtcgBvt{0UX&}g}go8b?Rr?<sk?vN1@Y8bg`dr9W6PkQ%W>&uIpW8O{=YQwOPf9P>pp7)3#SmKR;=9k`3D%_j"
    b"={P_jbMQ$>){NeYMBj%=A}x1%4jZE6q5Xi{?`v-4Xj<yYH{4c9!)CAx}E<%Jq_qWfA7s)l7S2FUbUzx}x;m7Na~<Il8T`K;p88"
    b";?d+pNZ!|g@Od)1lf<Vz8~fFZ1=zyK8X)sh1c8LjwlsDpxT*z=pJLG2A~6I$7Rk%`mE2=ke|b`;ugDS+#`3!Ct4kk5M|e|>r$Q"
    b"K@IH}68NAjp)23x|1&6PA#r@WxtcdJd`Hh6L?3Rw_lk>LdDY%~GW8_jb~HvMU?WIH8`%Wh3*x&+Nbm3D)+w4)kWb&WJoa}>!`+"
    b"enkl`n|l>o><M!5*b<<POC!Qgs5;d<tpg(TCI1NdNxVIBIu<3{tF<N6G4kv6?(P1GqtjSMkzmKr=@6ImMVZf853YFK~*OBwT)s"
    b"YKzPm;fH{-q&{}-g%aD$KPmhjd9XTuW@=_+>kLDWKDY@OyTDyvYcoNc&kvref3+#(rI6MFnv7vWl8x*3<_CFLGDfoA%(`?vw2&"
    b"-NH@|m_o-sRp(c?hpo2AoNNPRZ=B!vN{2DZR>r*wvlR+gC?9|9IXW%{ni7IZ1L7oBVO!e^HGWbdVq3s?sF1u#)Tu=y!6;tDutY"
    b"u8|~_PLi^Hj_}0z&+*#OEai9vTLIhpQSaq+oo+CRd4AOw=0X3yeJ=!-v!gJW-c6QhUa9&L@RHm$|4gnjprQ{Lvght&4dk7Pq=3"
    b"v^SHA0&)F5)eCuE{YQZ3aM${&DKI8hcTWduU|H4Ey|Mo5t|i|*z*G+92{E6;n`Wtx8qbO7M~w%xBGZVexrvTb9O8<3yL9J2JTP"
    b"a2opFE8%9+xfhkcIiyM)^WmW0yRkN)uc|ckjzW-K}m9nTc>D)2a)72X;2n8*g@Xu&Ox+@8Cer|i{(@N%RNX5vsAKk;hVWlgd12"
    b"uB1S1c2_X}-KUL+qpFFI51E9(2obaRJpKEHCl4mW6Q$n~=QQ|}6$-3KIw@>yL%5S<IYNJgHM|pmjsztcz4m#y+Sy5JsC6h!sSE"
    b"5m!2lI%S`V`*5W(%e$IklF(#w3*Of9rNYinGxqeEZNn9Z#=0r}tJ`NP&OFSK?uIQu4?HyQ0`p0wEdzUV$Z_9oRx|LEE|Dgmsvw"
    b"P8(oiqB7{y{f%P4Kqt@`_+5^k<s_vz8p?KS|6L_pA~!lhNhU+EL^`?_qsjf}4W5Or-sV*ju6HlMdux@of#oPzeUq;=ha_fuv1!"
    b"SRqD#0>L65AVn=GwK?A&`)WRvOR%0eCE<uv4tW=~}yUPXBA2NW!6>cZa22GT)2PJQHE7MwdAZQaZ=)IP1D9j6UpDTk}#McmH9w"
    b"R7R{)7h0v(xFG^0#Falq15|RYOCL!(>RG3Fx3Z?igZG-PY9uday7>^y|xGYXuVhrrLwj1XU!3hv$d2Jfn0S!J-|MXKlEG@c-w3"
    b"|+f>L+X+b0)<;=`!1c6=Aafg*+YQX~XiohvSD6tR=>M0^wwn#$Hi!8Fg%}st(FV$ibIN7*Je4t@DvmXsp75kwOnySkzO}&WuCc"
    b"}Akp>oETLO3jwY~*3ZerPn=f&l#u(IL?>`Ey>zr%Bj-nbYFb1jLuf@<fz-^|qfRvv+A+37`c#R4beA|E}~t5lIjiQnD%Y+;<_L"
    b"Q|r**>UCcbTERm7xkFcy#I}+>z~W+y-5{%fJcJy4TJQ5|@&*pwpc#+C&#9Pd0Yg%lL((a$<0<WCE+#`Zg7P3ySp&iDmp40oAOJ"
    b"IG>4WFttZqG_F!h-7p<h8B*O9=Z*K5@)fd%MW5QcgrRy?i98-#>M9Wu4SroNGm-$3BxOp@0R-!VJH;jM&w9clLpVY&7$L!n<3&"
    b"gt3?Vxjd@q)|`q3wYN?P3CGL$igrA#e=2euuRr{$olUtp|)*au^9H@^u?&dczj?E5cGlZ0f@XID<Y$nC9A-bat>tsUNC|LjATd"
    b"20g`1WiIXt&V9@==Q4_f4rmH$-@Hzq#_Pd~6asyopot&p_70t>#oL;`V=GCJ>PDym%T=MvumAq(eQ}gmG=(5S6JUA_R{mcXk=_"
    b"qz+>#FiCPuP9ZrXFiWKS5@>M?ZLx$Py}@p{;(kA3wBLloKm`N?rQQ55>Tt1j`xlpynle$?xVMNjxtu`xHSc_n}RiV&y{SgB~G;"
    b"-9^C9<IU6kfS$J?=`eI2BoC9*zfapqdd*rXGHZ8nYc^Woz@iI^{Q=&#9`4zAk5_XpG+iy8<uYy29Q4;v2zjY(Wxu^faRnu`AK-"
    b"t!u&_rnT-cTz<~8&{)wjBn*-CuhcYT8z39)Hc3&_{>+wV3Cka<4*gio77$}an#%}aLhYd5BQ8X6lp4c@U}nmp214?RirY?vOnm"
    b"fbCh5jro~L2BRxn*y3iHf)zyYBY+u=N;}?d#$v9cZeU^KAJzHe2(Y);p=%kc|drNivO?N4hQIZZMoH9B?^_$4-`~oc3FiF&=v2"
    b"mHMRzAjv)}5`g6#d2Ym1=wJPZYa=;5vKHIf9VT|YE_8nz0Tg?vDcJQ@4uX2X;1M(>jza$Bl&cogfnEfN$!|MPgY6aweXESu28V"
    b"gIz#sikvCz8R41;e&EHqi|Lh0NV<fXw@Dd#?zMYd+-|mVBY(iA7+$x5W+sK{0zURg)VOx=soNU&LQXoiYkw<82;Jv~q}tf7J|0"
    b";-SF$a-k(0K<kc1xjfi6`&>80O?Xf@=3~lb2U@;IMDzgi1hR1^=q%Y3<|QJE-<HZY@+ITLu2r@oa_f#Nch6>QpL9KYXPhPc-AG"
    b"7JLIdazr7;_37qVche|pR|S#pz7_1nJ61JZktmJ6_VnZC-jp|$39wLP2qX0|W_aG^mYpx*L`JS^P-i2TzZ<e_d3cwL!OuUumWl"
    b"{gW)eHtx@7y6~b$-_da#sIjrP+T{jgpK=jH9L|T?y!_K!LxDTF`u(W)~HPdAVMJ6a(Rho$a3GP0^n&kqiMFB5hy469=g^r$-{!"
    b"chJ?`USkO5<k8-4Q%IVA>`y!p6DE<Xf5`Xih$j&{$%D=Eh^oH9g%{h5NVoFiReG-tfL311V*9#FstMXSmrEom7nBT%rxx`&NCD"
    b"-MDd|Q*^N-A_!Qm{kQ?CqQuXo6y{vUTy-ZUBMe0AqSdGIA2aSQ3&Hz>*qF^DLrK`1nHg#X!sDp2*`fj|!>t`Q;z>3-*!}_}VaT"
    b"Fvavn)(tF}?ZB6ND~NcJ)pa}fHYt<K2^yA2)Am$dW8MXH?v~zvj)r8m>Yt}Qg=|>yAPY|Gr384dO^paX&@t9t$-=?FkTWGj`Vl"
    b"^wr06M<lE<jM^tDQJfZQ!9RraXwddZ_Ge3HNXx5YL!RPb*{%PT;DpuP);*IbNj@kA26w{3~8fFD%SUONCn)>jrpLjI!>jfR}ni"
    b"kvcV<dT)95V(rHIUzoKuEh2~b>0p-PR%-6)=~l-N_HuiS{OMlF9}re+Vybqyt#phqTya5_dsnEQ4?sgud{t~B-+=ydI$^->2+u"
    b"!K<4u1Dnd^O<%2Xj-o8P=oD+Ad95mFC<3DF5>=WVVYF-X(oMn>@^owj!$^2pyIy|B4BofGH2*24UQ1eoRRDhTiUoo0w$P;xe`("
    b"|3uW3gMoclzaRqU6bDl{o+q;^1)vI^aQXQ9}@#ijbPq;nquq$6(HEh(hS5IqWXD5H8lEl$EYZaD;-VjMGvqP?glml3KLs(wSg~"
    b"Z{;t_ibRcxB;CHjsX->oYA;RW24G&E)J4286oHqN_5(~oqVFO*5^r6_JopJ(z5o*KN#=~m`8B#?F3p7xaZ;9W^o-DobpCYp546"
    b"Wqo{>zXRUd91iq>0}0U^uX-l)1|pw|*$X_S_eg2DYZ<2t->06ZZ;`4EW!*|cae5Rv^_9Nz0~jJQjrDPW8Oj#_mtuCnE@Q+_B8J"
    b"oKdNAgr9Wd9dGVc`11Ik~krpD$~3Lwab)wJ9C_Oa0S#}g^uPu-YB-0CQ;&Cg8hRAlkavoc?RH$HpjB|vL3X4=(rNjb&;I*vvMS"
    b"~=^LdCZ46Q1YHfV9AL_8rBhwMKOPX%yMN0WflpzaoP_M2B{mqA}(OW^fr-euYjvM*+q9N^V9UpQx)w|w37~lJm3!rr!We^?RZZ"
    b"BX52idjRzI08Gj2;IxM|q+Ls%)2|&98%m)P0nzhYX(+Y12yHM`4y8A9I!k5A>2$B@4yPKgxapEi69St6Mz_2+?KO>}|eNw|#mb"
    b"dX;6s=OR<N4m4A(6orsJ6d>o(<MVpJ*w@<!b@w?~ngBUVcOW3;)3VQ##kGSlyW`%k0B1QB2@K<IJ3$BaRNxJWNfUhfy}~CD^E_"
    b"{P5K!Xl53X6_d6I>@90}C<Lmi^u^BhZ|MLBer^P4}xlhI`c&gOKY_ehpQKUO|tGC>vY>wc3|q(-}{MF1u4L;_`(DtnY^V&`5=z"
    b"OAAADw{^~LEiPCC!^S9QKJ^FW&V&K=8es!_6>UgUA$loEjZL!aiTuLx7zgOt{!q={BJ=yH-zmcO*vB!_!LQ6KICkdm*|Y75rIu"
    b"}8LZcxn`e5pvr}RN4kifTD-4{)rzyK*%9M~K`Fh39W)9ikTA8$o+tFT$bbIwzsXiZ=5b2O^JdvP8xa25O9cce(-!=<Tp{9Blv;"
    b"F{r%ALFFGr7)UMM!SjDk1hr$b7`7b3iCCWv$C^%gH7ApizB~UmLis89h1A|2Ufbfi94B5>C+wHTkd@tx;>hx~eV+DdD7=aqQXM"
    b"PU2MVj_Rvj6pT1D8i2Wou16_nLfy#AhZ|^?*`m*)3?2jmPUNx=^nvjHr5Lk%7;W)GQiA~qMTHqjNU9Mi-B?nsUOyZ+30-<(t(K"
    b"woBKHYyc&bVeu#ody)}}M4pM&+B$3x3DmpJcQ9R@k}01?ZF+6xf3`w-*_RIZ-&F1sHNyj$|WH|Tjl<(lU#AE-~+j2DI}Z0_;$="
    b"gRKdekN`_w!2jYcsSpHEHlN8fznyzg#PO4a%rKbXCM*Zb%8W^u2Ff!SIvlHw~7TyPVx+mX_(rs5hG98&O&qUS{EkCg9z9{^evo"
    b";B0GPD_MxzY{5t%ett`L0kX9)ZHf^Dww-O#W3aF%wh2kf61m)I^g+SK1qi~c<q@#1T@lq`P(o6WHcX?A69?z|h+&;G^kah9-J0"
    b"Ool-lN)C=)gy(Ruao@8{FVQv~C&}EC1^eeOBoBwz3sU4vgDFdqqIBQd-+936Lp<(+tf93}}DorGBgLRv{<?5YmZYggO2~n7)cd"
    b"XY;X30z_1G0aYERNc&JQQf6CuscDH~Nf+^fbq;e?rG=(s_5Q)8Lxk5GKu;aI9~+4_umMIRiGO+(rHf9z+2Tog5k8)%<<}H^9e_"
    b"H&(89kgaO%G7@UMJsJ50wL=TVB%eDf&$z5yHFY9hwD7+_c+qwRjxn|>^IS2rAX$6kp{o7P{G6$hJBgW@CCi?C>cm66+&azlqi*"
    b"(K|s&m&{l^@ZLRe=yssPpN!8hRZe<{0c2OvyKXhx9YCEud_@~Y%&aJq#LI$k^{j4I$Gj^1-<I%xjjm>;)&-Xh(iD*-p9VW4^u&"
    b"od5NB(=A0ECzn;8SEf`P6{AwG69`c=pZ*Lzj<?3uNq;xMKuY!x*hCrF`o#kj!O(RT5+UG9~y^0gfwtjE|?&c$67<KZkLddzWBg"
    b"f2Ys+A6f9CTWbCUdC>Kkd~|Wq+Y<<?Nx^tCWg}WUqE*Um%4|_Eh|$%!B!+zQ=SUp#y7v%Tqv#f=f4gN+0cw+q1w*TFTJ^@v2F|"
    b"PM1Tw2`a-pEunlk-^#&0m>oEx!F5e#vxJp+3OV@6*SZDlT)ZV`bW?=mX&PR%>eflZ?oSRS`+p_M$FeM_wp_A^Z_@J)A5}v5k8}"
    b"Sbo&uHn`?(YE2?YIBHG1WI!$<^A1IysypzD(euY6c?8Li|3&3Rz5@zLhJlyS5B^fz&c`hFmKtP`@I2$wbu)E)Es)E7-KyYIF#&"
    b"!a1ZsN@<;XD>sfzQv`?nbc<gxtK|%ktE`dDscAM_NG(7@$yRw@jaf!7FAokG_8~Zn}uVakc7M?NNdVh5A8u0f~M!mn#Knq4K6$"
    b">LC7tj!HWJA2EZgrOl^jprv0t#1fd(qlKag6y;V4AW>AIZeU-o6b7{U^SEyZiDYwUeRfS|touxDo>VRN(TFa+o;n8jA;L(;qX!"
    b"e7*lBP*8M1YWUW)p$n14IUp&%-x*b<^ShA^2)E)r6zSvW9)n*`9#F%hG^v`Q(MjH1?h|{*_`1B3fAW0K%%Qs<t|+&~IW=mE*US"
    b"WQurrDanCddCRwU;pwuAnJPq|yTGAz@dk~m^xLP<eZ!e*fIQleOW-}LAtx%=#m{-M<Ly~~h>Wnib<*<|K$e6oQ3DeNWBDM2lM^"
    b"Sz-0ez~-PR1kNtT458Un!=ERp-pG30UJDCUcjk9;gPPKZj|&=$e%L^v0JFw6cc>-emK#A&sc0S*mHoWd5r8^|7ADS%wgj_)ZK^"
    b"}#}G+#tHgj-`}eUA1G_VfnAO6%vk<zRTHv*@gJ(X|sIp>e4Zu7E@H`{H@ruun|?rP3?1(Jca78vmp@iQTdq#kWOgWZeA&Pebjs"
    b")kx~1A>Nm?mS2uw|j1&dkqDCIdy9VSRG11p^j90;|JwPktMYB0{k`A=ea&BQKGQ3*29IF=!Os0lu+oyuX)DJl#N1Z017*Yq+h0"
    b"QI!;*M6p<G_bfC{*6r4v_9^k<5>x{|0I_b(o{D)=kou!131b1#ja)Y(q2NtGLifN8cAB{>qzdL*8nZ|BcGs5rH<G_(31@uA`CK"
    b"LMbS*UTH#Wb`%rj7^2;~+=*ncqb!}uzDAt~9ul*OB&34Kj=Vhv*SVFqj?7%WxN?zH;zMx6e^W%hJyqCwsEXy~n)qNqsk!Q6RpJ"
    b"Dl${5jC_gX#5<;Q7(9)UpQjehb41ySP*3M(YOZY~}q4JiI!{uI}b?ag?5bq`R``IF4(E!{1t6doPs($~JpszispTxSkJ4Wt4uy"
    b"<8u28kvNUkhkeZ)Fxd*n?n$oFtyB)h)&IRAC=EW`J?Ynyf0_-kxYNZF}l*qU)H&MD=X8ly?ppNR=T2IqcNI%h_Wk_VUQ1C2cbx"
    b"1e`GsdSJPf8mN&@>ry%ly6oUD5&oV%WV<cH>l1sVgP_p$ds*U5<$ns=X6Kz_i)kZmm^xW%5fe1j-vOHQKA|yN|+Yi=E6<&T!Pw"
    b";Gsu5lYqjyFDr(x}VrD_@;tWo*T3Nxv)p(yEb8UFB6On4HW$t6-^*eD{j>RYna%qy`L9P`^_C`N!2-*IuGs#uOOR8QL(sFB$76"
    b"ZHEv+J||pA&kSFJ^NoWzOQ+qYQ|sb}2+J0dW8Vx^vhm-h68OW&l=?Mrq?6$DrKPV>)ZG_7Ko!hVZGyA2+7LInK)o$`7%Kp;XW7"
    b"?6Hpd-V$0V<pq=1CjXh{+B>V=X=MQSsb=-~6@&to0-Z<TpXUyi-EY2(i22BB)Tvai;4J)nl;{HW+`Zx<LbYsYH2mSQ>y2AaE6I"
    b"oq1-_$iT)nNni*ENf#>1eQVaF(^QgBGbd|K4?P=bXf<Q-^nSr(kQ+@#(lNusEf&{K&BMMButL&Sw^Gng~ye5qWf6dZXUh$bQNu"
    b"a*kIeM8n0`)e^3<=us8`H{#Jflsfo|CX>GmrbZU)uw7{j3rpHcD*yx9ze%M|}Czl5fu6p>>flaE3;I?n=G`{UCNcz6En&`;(l`"
    b"1JM@4_Rq`Atb2GCFlANt}4VkW0_LYj`$Il+Ng3cZV%Ygchi8FNpI8N$%7*x|XDwco{)vU#eBkUjWFqVCp+YI8Zr}E3oC-^6h({"
    b"K;|S~wt5+n9HgoMsPv-cIa*l@oJ!u48kforH#!!VN^d~^lNdI+Yh9{Cf|A1?1eAYuvN={#ntyxN=}C2`CI?HiW*|Lx$5fp<_UO"
    b"RZYO-q1BvKZ4+vy-EC9BYT+pev($X#s<n9ufsQC#g}AfD-skS!ox>iriJ_M+S;+WDn`(9{zchNOiO`(`M2R>@j*Ad&^l3Mx`FD"
    b"b(Nxd^$=BY`f2YAQ4PBUP4$+N7S<q?wbpKYf)0ni0-%^Ay^4#ZSIgDsmrdKiaE$`P^u3`)S678P6fx^_LrO)Mew|egnV=gqO6V"
    b"stZG!1SWzwjo)Cj-MN9+@l>dK7-oA=ja*0_238Ax<z6uRE%;E&stZLMaFoC~cR?`VaxOyU&II!1z?HFZKBCr)Jr1C@VTYR}(yj"
    b"?H9s(BFU)X|gbSO!S=h%a7sZLQ!|dezU<9ucF#Ay1$|Qjq02JXH;1ony+QmRF<Ny!nyVWq~#StJJxiNv-X7b*9M;P^Q2fn1mEC"
    b"d<veqltW+jEB6wHm&3TPRz$+mS9Ti2ga+LqEOX*ObQV>XQ80$VPI}7bgcE=Xye$0ywt+Q-xmq;SFe!MobA_;j3YxlncQ=0S*?="
    b"jsny<SE97cEZ){5_tXx_2(NaUNScMkVaD)P<rD{(xJfNjGGB6xIPR!8fs7T7k1N$hR!t013x_T~NSl{^;0;`ML|N>1@KX7itN$"
    b"lp!q9LG6HwA;F`Sw8I5n72+v;OY9Ab^LkD<E%<av}$yeXbyZZc~$KoN6*P)>8e55%v)U7JeQhb_ZYIO9kq!pg~RH=MeudC{-ZM"
    b"-M4N~dIUc59GqD2nq@m&5BtHz6x4(;$P!a$Z@m;-xxUpex&6;^Z%OJ<RStKTWzc@aTfE8LE5?C+GE=M-qTkc=H`UqBQKKUs79}"
    b"uGB0=+4f7UhHj108u{YIqk?F6GkmEteP~F5<Ge49I|~lJN7bk;l(u17obs8(MQGj4e^QZoNK^yHLToVTvIAlrJ!f^XgmhnR&Nr"
    b"!}1>m^S#KPdbMO6HzJ`-M5uliY{^87sU6%?j#}#<)a^1ay=!8lcGjBr0q1qguF8O9Ap)#+tTPD*7s!CNNU56}zckx8Z&j+G2P4"
    b"H`fCnN!Nydualtgz_!TM_;Hs75Pu+3G~i&B-`9@W&O=8>~6e-6tFv*TJ%fS7ZX5xG~SAsRewxWjzv*pVoUGL_WZDP1LBmJ*rhZ"
    b"e3h@qKnnELef_&Cng<5SdX(J@tWdcAY$@w$g6njSs3}gtz=(>yg3We)uX0~%8UL=7P8mgj<1E~)z9B6@c8N-@|F3t7dn>3v24N"
    b"W%rdPHYC|E==R;psm=Z~18_imU?XotR=27j9c7ZH-oXhj2=kU!p4AQt-M59(8VA1DXsbn|kjV9LaAy#MA-q;u)P0VprGKGI}HI"
    b"UG3Nx)@82*}c4_48adIQLUZ*0Ouj9oENurKRJkYo$D7R^#(+1wZQlD6sbUskP!;qlz}CX?Au%*@6tS<4@ST1+wG=;CLmj#PF)S"
    b"7YZr)hM*6Rdam|{HjMzM;DjuH)yCKT;i?M`_O+f*O)4PWwlN4p^KH&$3qrZe-l?41NpMi!*ut(n%b^38hoS*My!tl4{vq0DbM2"
    b"bz+iYrYSxxCIK<)&&4P4`DhAa!&{Xs5sEp4k#EAv`s3qK7WFzWxa0#}DUiWhINRU-&;6p3(DluE!O{#w6)<v=|JVVh#MG#38#w"
    b"TZ!KgXsd54<O2^i_7M2?81a2xoUNKh<oT+u7-5KjbrX?7UR>`h&tCLboSIg-4sYqt*hrih0Dt^OMR8S7p8zy91FgJd$LrG24zb"
    b"vPLjV`y0Z}JhTcdC=%GxIJi7qf9Rkp@i8LKdm^<x7aWX8Wu7sCCG~(nv%4U%Y5#oq`s*6-M+Egq~NK?kKd~4vXGLUPblVqu%*4"
    b"a_YF$=GkJ0NJi-F6Ok8W(k9#tWWpsxv&!b0EfZ3eSJAi(jpQX6dd#0L!OjAswss;dY^AbZ@{&Z;f*3BpnAKkwwhjvQ0p(Gjz&2"
    b"59$1%oB(auT%bO{$uYq95)VkNQ9x=t(Ky}o0cMHL^~!tK8OS_os4ct-qIBj^M?Ep}KN5(<ezK{od976SmYjuRkunx9N-4v*4yJ"
    b"+fqEcfqcY>Yv<(?+Zla7^5)a2@HYJ?S}0gF*{R=ixsjOwvjtTll%%^g8w?_6HOZ6$waxzYTS9Pm2hvv>Y1&sxE6cR(Ek0q<Bhh"
    b"6Jx}L60kQzFp#a6IHpgF|E2$e3JJ+)p4>+CSR2~<I}L|EaSdcF>nm`<@+JE7|nd^VyVh*6LkMp7hOyr;%Jwl7Jil;F+mSCMmb;"
    b"YMn}D&(D+ydl@&%Mln`(+CS+9LeG<N)J+%&ly}SjKnKvx4|5>C${;D%`EIOHsL@C^re%uXCA{2!owC@sr8h4wR%vyUQ-{s&$o~"
    b")~5%8L!{34MQFCHf)x^-MY{5|EK9zSsoJin7b_LQBIEL}RWT07I3l4|8HviA9>lvOH9boXU|o`A~nnj{oZIWGmOy3(4-O<bDv`"
    b"cs9>+E|cZ*qC*9G7O9`*E~sUh0*)ph)h9{kz@4+ip1DbuST|&oKavs7Pt4@5x{F_JYS(7Hr51=sFwxcBD_*XjCW-F`fQ6C0EO1"
    b"J$g%;f~gPgdpmJ;0zjSaR5dzP!Wv@k?XWQJ#5ri`w;2cCv`Y-a%=r;iA;IY>S@G$om(nD@&wsO{)lnqry@uX|fwH=8MBosXhgR"
    b"bM6;n&Kt(hW>k!vo+MCGm3JfJ?kCmnGT)krw1J*%u$1i_0x=u1}z<j)bR`o*a==|X_qxn-`~|%rlusJ*OYC;(iynxl*;ai{nSR"
    b"9C#BI<G(tXA7f-vB?)<FqM_bid0DWMGQ>QH4%Wp3IwnvHWeH135tH)RpN`A^$j-|RL<6QhPM;rPLfe)GN+3c`xVeAO9@g+`+$o"
    b"Tf`J=dx^X_O}qf8dsi?c@?)lYZ<7{tyH2)rCFIm{BWJx&{(RNYZG_Dv7X|QN=A=a6AFdQpMWds-LxK>Avdox>rc-ytwhm)eHzm"
    b"qAS*}R%|Xc?`=HA`}fk=SDEv+9(eg2SG6vsQb4RscUBu;`fvUDkD4ebs&nkIw9*Dip7XQ~#73K~_V!k#BB8rWnP^!vTHbGE=Q0"
    b"YSS8qyDkDyV4MCkxXCX(KIJYW#hF0}=h(vUFZSwc$cZ=Mi#A`tflP1OIWMoDzZ=(`Nbk~J^|bqv1C_Qrt<AYEofSn5njPq3$Gi"
    b";U8K5(Jw6y+4GPvjsqiXXJ%uS;HH@shstz$OriMXIXtDx8l#)qMG}C`M?zu)biUy0wg<tk^a5{pg(VY;(YYr&9*5KA6B+%O$+9"
    b"&xv+lDpp~BQQj9QGeUO&R?0oCQz;K{i{Q70#R`DUY7DGa5b{zFVI>;A5Eq6JrJFNd|E15Kd<EnuLHDhmwOLO(A@x8!zwTFj_$("
    b"NdP?`qugwr5ZIrQ(3aktbE%$ScgdkV)reT3}a=uDQ#fmYWlL23+iL6mSei#^IRzmWhZq-ZD^tt3i8VeF<Xgs^Ss}j?dyDXz6bh"
    b"*ock1KvtW!MuD*OBvI%CXU8Q}Wg)dDqDP}|jgBZ#9V$LaJH|9RZA9<2x_73E4ps~!b<J`$1`p9mAoO9YQEG#=@JHGz(N-l;s1I"
    b"{XkWnv4-O{-v2u5y*m6lW<w$IkEpn2$k0cu`bZ(J?akYZu|Ze5~*L1sbVz}KtuuCxHHm>BHk5-}8!R_)xXj`k=8sq(wYbGRXmn"
    b"m9}LWVbk;Thpjf&%#B1BSr)79X-)BW%lKf@wL_P)JE+qaaB)dC%hZ2+xY?{MY$?|)~g!WWlxm>k}KYLCYT%&%B^?#j`Dd*nr|E"
    b"YLsh1uw3R4Wmkht13Pf8@##5@xzD%A}Q@W1bs6S2(uON7@%$gMZ?(f#&4k_m-YnDH(4R&?}$R9(;oOMVfcw5)CY)!o^yQi>H=Q"
    b"?Qauo>f=NWF<Kg8H^K8T7`$@~YIqw&S6(?0gfHD(woLfwv1&QS{cQt;ph(kh_gMfV-5F!Y0gKRb40mTQ#^SVCBmoba|<jhyPh%"
    b"Q1h2MuK4#3cy2LpAI?u{NfR{d-5iOkSN@QGNb(@XPn`{nDuK&xILKPNm36~dIA};xuQjG%M;YnIUdus7-bLhc)o-!91P6Dr`>!"
    b"2hiUf#?9^^vL$V7c)?dkNnG>VAB3QxR?nNo=t^evA7mraTN)sqy&cDCoa9MI7oH3C-?nwVf!QbiSv{iv;i7sgOouopz6ebUTJ_"
    b"j~ntNhg`sE%>hB_L`-Ew9io5>t0`iNYdW*@;b(bz7|(gpQgpzQF92nP>llW8CbOvHMFjhNjO^<$X-7tjt^F(KBsvc6?$`@uPfY"
    b"EXp!E6wYSV(OHW_8NsT-PzW9|io6YllYa#}$k@xM80iJi+;qHvYvfMf>Abpd!Ln_MDb%3!==dXb{$}dP(_SJLd(JuS6mfGRa7V"
    b"cpL=G)4EVRrJ>ru-oQ8nwgwv;d9@5lZi>zQtct*PM0Gbhv=5YLtHMi>=`FxNFR~M1#^SGgOMf)e5{dcGfXpe)1Ls%B-(;avyS*"
    b"y>gI6Xq$>x(<(Z9iG8-(V_*3)4x=7CQ{f!`rnhK;@75Ct16EN|ITz8pk_Qt;N}stKI?zL;7PA8vq!jz|tEqUC$80^=ATMZBZSW"
    b"}Iyx7_vNt547%dT&6E$jAO{qoUDxCTBC2N{me>~r~v)hE8cW&tpE1AD7JC7t#1cq$637*TU;)aQLP4V9WBKj*Nhs^VaB(mpKkL"
    b"azeVs;2y?p!H*9e7Q{85jFLI44vREQid4ZSz#cN^fm3p>RQ&Mb}2QA!>VYoya%Zv_xsttQ<bHErA+k=)P252wOZ5l=9d}rFl!-"
    b"qE@7TD6>blZ6Lm^`_2Rw?u&ZjWq~>nW#=k^W$zQ7JrQ(L|-$&YTb4Iuo?IQI4%l-&(88IZ09L=<8;jyKSNE(es#bSWHurYqMwx"
    b"~`PV8!w55SQ{w_q?GZt$XJd%yW&tK*!aH!E0_FS0~J~LW`}a7Tol$^5(9Ux^8y<?p?o8Tj_3<uM==6I{|a}BwUZ`F1U=`IxR(W"
    b"1AD}()Mm}mM1)8pTcOQzL~VSMSf~Zq0-lu_NZIfj<Zkf&xoi=jSoJP3Yh~FMgQv`*xR)O*oiJOAK@WNNV>Rtu+}4>BJp``m=+6"
    b"pf(P)~0BEzcEK;a@Fst%eV+}C#<9iRd5+Y=eUDj1h+k=7s)MPt^LMDpB-ZJcm${0`62=GL&|1kksMEM6aJh$ns9Q`*z`u}*Yn%"
    b"$(tfQ=G9zA|2aRQQ0m0R>WLA8@Vw7w<W(C^)yL5L6!w>amG47H9f!+xW2Y$uT~@oPc4HA&3>l4Sk`ZqqUtU7HjYiS@f<g=e%jI"
    b"F5?uzs1!)m*Y^0+M+brikwX26pg>_Fm2Ab>}7cxUTnyU1i)orW+wNwahLH()}hlDY7R{i_KKen)0Br1$L$5J<bmHt9TAC6_U3$"
    b"b)c@;bKK&a%j@t(4(nM`!N=6C5TEnc4{2X4h~1{k?BneSDl<F-O^VjjCCLK>S?!$B7pRKFgdR^+0y9DpH|eRlM>W1b!383h<hJ"
    b"gj{zwKgTh7v46L=2_$NqrNpqJIGQuBi7FnTGx8$C+-tj_e*LS{qe&<@t(#T=deG6$qSJ8k6&uT|1$~i`xRAADZ#i+kPWf^DlB;"
    b"8J!wAEid(ER@oFDz-k}=DJu(|7uH=3<0*y_p4#QiDjfv9~p`>8v8m#EomA6&k|uXYsAj$ydk%=L`%<x0pZ3yl*H!>ihPu68ICU"
    b"k7#TfsFijta#o73Gt!>WcE_Y@|DZU5~a{#GJcjA#AQpib(cn5mXJll4uE2=9UXKhFwb7vG!H68%`%~au6jhZ4%qt*dUh3Sp7la"
    b"mvIQ<3=W<#5maU)+(eBzP@vzH>Q$b+`qvP1(QrN=W=(lW)7L`VOormY20@-s1ITg#Xjc90@cvQBbV}eQs6k^t*TH!|XHlcwK^Q"
    b"-6(l#N{t6@=<|tDG>|H2A#37|uGBY0}*LI#U>d$S0OF%U7R;7ty`4LwMh0Y3G!wK_1tJjxmx@wWWGic=E2c*i|tQ3pj$0G7AyT"
    b"sCA_SLK7$Vnn;oQ+;#W`4qVG6qi(aE4(Ft$0^!nl7yK!|l}glsgs+Vsfu%rom;=Dul<{@69M?rdfe<b#uar;$_OH&4s>)+_>Y?"
    b"l!#6p{ny)$Yea@Eg$iA-dqlJAZ`{1_)Jk1!5IgsV6QC3@=i(rA2FYmK91H)%Frr~q9jrkX<37lD3i*4(1gF%MvV1;r%{)L4;;v"
    b"8--kLU)0xTF!Mm*3hf}mMMGTG3J%(hsoullg~O_V%0)<mk-ezr2aS;EJ=`P?Ve?xh*A2ptQ{_rU0yRCa>tShR>!XxPYgb$35a$"
    b"55WejHdpI)<<ERdorRmg`#W>qdtHhM-?34N;g6o$tO5N;FBhO$#^{}N^JlcXsqOSMTsJ?bbdiSn@w;1>vEoPhQ%bOA9;OU=>Ev"
    b"e(Wp#BIj@h`MOe*mX!b+2iM_DW@y5<2;p)4|hsMqRZe<M~l^&bd}cLI}rQf)!^aN1ITEV=xPTQjR6%;kwY~ml;FLdhOv<h~7%I"
    b"+x2<Kasi;ZXc)-Kd;A#&`Y29}R|F8hrPqAi*=(YL@G(ZzS!RM>H+Uc?7v&gRiw<DA+Zn*g-4G=@xwhl}?1rlVepv-_0-I02^<L"
    b"`J4m^F!%az*~ggcg^9WxV`a`fD&ZKLeDBL%C<JqXyIdi;&17R*vj58Wnz@1^@!JDgSf%#MK3DS6&*5zhm+3-4#IzL;m&1HnJr6"
    b"B#8de$_t!3Cgb;=4zHTs;{uHS`B{2Sg2Qy{fXAc#ey4>Ubde7(Ky`Pb>JcX(ZQCBZk$7jA+=twaa&{eKS6(;D)bd7BF43bt#DW"
    b")%5U*>*7LYEd`E;D8Yxr_?23tr2IVjO>L0p*a}8Jkxs_qrh1J=W6DEWAhyBF;xdU#@j?n=oDK<{wULe7@4uGl0f+2%bQvpU{sZ"
    b"O+{PpOM=KGpzH?d`8ad1mohQ!mOy+^afT7P)HzFM8LzzChO&Wkqo?%5bSXt!Df*cEV;}HO)!KcP1rjaR<me)@V(Z#|G{6;mf4%"
    b"N})R)f_R}*OR6x|(<N(3rXYRL!9eY*<l59cgMthbCJD~=?cnAr6MzKFwMdNrSXnS^b|!B$b3G~Nxr8LetvfetEFv~;X<@`;c@a"
    b"`B(a6@TshST{rpg>==f*y_PACkh7H0tGrQJC8h}AyVK^vt44+GWSCIlw$caOn};6D?eRE~WvSNr^>zjNKR-hc*Qm40XCKCcp-v"
    b"e9YAj9}{|&kmPrtAHf;t51q8T!Bv8sDte)oai=N6QiPHALesEC;cLHZ+${*baB)=4y@JLWuqcjjAZ_H$Xbx$j?QgUy<;3-sc2g"
    b"OXdHlC*jRm%Ykub)eHF(W4N%9;Hi5YJ|E6WM@%~kKvYe)B7?;|Kbt9GMNz&5OxPwu9Jj2sVx6l`WqFOXpjX8TT8`4`41wK*nHm"
    b"2wDxh`EDTZBc~UWp7$POGw}=g(EuqisaGB=o}E@7isXE&~S<Vi+ai&oUlq&CcN3ot0R!*W~8-I%Ea*QZ&f{&qKPSCPiV<f(Ux`"
    b"jul0_vH(>9oTE8uvQ=B>%;raDg+8liq~dcL5imEE#DcepFsQ3(wSy~&`_{m`y#gBAwO6+o#B(#7_2QOTb8qi@9g_5IKgMmNoy-"
    b"zZl}_&3I&~GBKnB#9{<KGQw;H`y|GK0|Za91AM&s67HHwK@&kuX?=H61LB1UN!YbLr{dY-MbpTxUs*5SU~`qCf9;$VwGoreH6="
    b"b=l8UU{(o>3gi&R)_N}Qq+;%R@+sh4=!HI<LasR##8aB{C<`td6yCGZ@{BirV<8iI1Q>CNkw5lT|vooO>^pni}{WCWuKP(ev}v"
    b"X)gw!H6z<<ipFN=!Nfa!1<*2owAo(k(^Zb%|wRNZO)=ip%<Lyjx)=_mNtx+4n&esF-Zh6RUW3C|;>=J8&r!fk=02Qxct3r$IyV"
    b"vjK7|S)I5)4!6fJB=~I|S>zdx@+-dI~$UVUFUvMQf>m%p<Rz@$zh`MFYB=7}2SdZ57IFD6u}$^{rO9d}Yi&KtD$nmttRi2-LS$"
    b"n@FVODLtQ^yr`zwB1^g2Ln<bo_gTF|6(Xh~c6gnPpaR`nYPV9ya}fyS=PdhG-(Qom^I62#4$*l_S6TQQD9huz)iGTp*H<qL)2k"
    b"L({;=SGt0zI)tWO|{wr9Inq*3WNtX<XAp0V_Jl37ViYX1g-%tpNp5ZUY3uA>O41G4Sl)Td|OeJ_$V^L0K?Ie?k?Z**eXB>Q>}i"
    b"ZN!r{P5HqH%+@Xd@Eo3;6!j<mY34M7x;bD6#^tZ7^m)?9I%xK+{2IJtpk(bcC;m<Zrf^&&U`{Jvh$?wbyw;HpQl5$FUj96ms}Q"
    b"&M~Bh1Z`QSE+Sj!Np?m$fFr_x`oc#7?8#vMrlj?iT4F_*0P#t%LjrFZRY6-oD>YQ}V$I{ncZRXa$_*oh>lPgdY44^4*iw)U({h"
    b"Simbph|5Wqmw4D>rMp*q+w>?38C_P_=GbWCQ3<*I~;m5bC}TpR))1RmTgIEA5qKdBNVOjMj$=^zK-Q$&|5$iOGsm(F&6)zeEGO"
    b"-Q4Et_BygjQ|NEKA*Rf&n>sIq7=rJtTK}y`qN*ar-m^w|S{~IVdrK9`9_Z`Mf$sI&)CTn1*6Y=Yz*6TzGKLHyLVu<C%LnC{%c|"
    b"_?%t}h<o%2O`=2gQgtKRyK-lPHc;@jcJ&N_VSyKb|(wRcBruvNt4;rnXy=uVwa!41>@>X2~H-%}u~H$1N6OC}Q>wJ}ReyjH{=X"
    b"!x^a`LDtY3fV^J;!7rY76Il9K@n9Zbcf?qP<NEr?#;fH#R{2>jx48pH0v@)45IM~LFPT-{y1hoS_L~w=;n~hZxS=`uDi@v#|9Y"
    b"$08eRT$NiOq@l^;9#X7iPaq{oPh((}4q1o+ezDI3Ges<>b8|7nY02r8m7Yt+#>mkzIJNK{yj&X&v`e6}xPP@Ul*YX0c5!DTnXg"
    b"42!f}d>@Vv~B7EBpQZ&_(-BqqIgWfED^|gC))W<WYUM60B}!)T8pOR|gLcywb0=L(MD-4*`hJW`xwR-}24B>nudF-q<vj7k?d!"
    b"N-e=F-0lt)WW84pyQiW++shH5^RY%o>df)mqFcvCoy!@CwZh##;aQi0w~LRxVMmwoOE^}MwZ^oolg(YlG<o;Mt^$I7)_<L+I<<"
    b"6Bv*>)v4{vb}_{0E4;hr@@=9n?-Jh~yF_-z9V)?i=spc6P?tmD>crS_nKFttFiXj^7eLOeBbcsrJDF2B>n@rsPzw=V6DyQ8#DH"
    b"X263)tyntt*XeI<pmW@S)MfvxVdn3p6T-1a6R}Ui;u_?xy5s#gmxOyGdO&Rf8e0S9`E4!_KzFjA7~N?N*;3WmA!TF)X5FnXlh{"
    b"6brphU1<mWS7FXh`Ss=4A;=3v1Ucr*lJ6qRH9jn^4XwFK0!1TBi7PLfaW^vT!z!5LfQil}bE*H{$l;rQsgern%F0z6g#}&4icG"
    b"wYTdJZ+_Sb4f$Eq7}55)Ale8Ll5yN=XiWp-RF!_Y!y4s9XM3(xIjPg^8Z`vgfYzoP7@UDXKntRDS2rfUjVebZ6`Nt$dKT%4Eb("
    b"l=||z*b2M?0HmU$rDP`#_;ydux<~&8d=&u0li?A$7r5cbKRZ_m`@betP$-Iuy=?&s(DSRvt`mn4kPO#B{*=+wdcgARmmhHNT}N"
    b"fpJ;v#M$UHh@zC%|O@~l4&%vMk5>jV^r?X2;Zg9Oqn-XWy=>6Kh-VR0)ymWiw5?(7%OE@-uaURG_`Om(gc3+_~wibr^q$igZIS"
    b"U)>hqE-U5e~7UhObUUIVyJC*i-%0u5$BdqVB_RbLcAz~ML+|A?4TOfo9)yZLpeml4r5sp&pPeZ^OQn)nl-~72y|tz)iF?z#_B~"
    b"#_ZCOTI`FCLI0wSqj<y?>QE3`~%M9==Ck;{K+Flhn<dzN5v$#EDi8>dibaY%f;tgNIYfUg8^#>elBC%PK=h<QNqv_iyG+<jH6R"
    b"bg3EiAl0WlBwV8FiX^b=Sjs--}0e0@T@A0|@h-t;>p81z$m9sWlx;aUC^m>S&TiP#bo6@z%0SzQ6d$z^aR-u*|os;4)L(AS~>{"
    b"_DeAfIt$Xv)6ag%yem;&<ClD)yy;{;SBKXcRFrz&fzSL(cD8TqYs-lLd+M+9b=bpiTGY$vaXOQXDgd9o|LAc?JAR+jV{Y}fn%Y"
    b"sTPyAP6-%%5*0-KCRnJDr#`niGBx92VQT<X!8Kzlt~zcuf{*=_vAUY^0yHPvLfN947}6VIo~EMQFAwi&>(d*aJwM{qj4tHUDa)"
    b"^wV4d5(B~+N6+(Mc6_51!O#c?X5wNilwcJrBUY2%?tZlZHF3nf1D-_NA2lbxStyhzFrdzq!rV8^O#Vxt`1a@fOTTZuJRb2OJ*9"
    b"Y)bK+YKi1R*&SxhY3Tm^^2R;E8GDPCzritA7bJz02pT&N^pL|7_en4<WQ(vtT%}Z!^87V=CqRhg<IXjX-u2O@U=F)4r&@AK7c6"
    b"bUC&F}h|FFJ?y%-Rw*Ltd<Bt*~Twl_rm_gKT_euWqACZg`7<)w!xV64qv!C`I(5f2xgZ$FG)Yt1%!gL+(1;2}E+gioxMl$!yCo"
    b"AP;l^jS9ZDLad|@cKo-Ds%R`xV`0mG%vvEKcxJW9Qm<qA%_S%p-4-Z&?cC*luoCHUlG;~9dz}RbzZJv1inbD2n`mg%UIVgmES6"
    b"Yjy)D)X-0D*P+l1|Lw2GBg7t~-7#(qoLB)`|Cg!V{HJKv8iV6>`36Q^0ZTM)w1zn{&C8X7;k)6(%zahjlnl3ELKWhZt0UCbSs?"
    b"uMQyrJ0zY%k-md%=azt_pWL6-iC86mWTt++HM%1<UHv-#WlplUeqqFp{Gs&dv}F}F_T+MT&k}+pZ*Zv3ZSn}0X#eU)RzA3L)l7"
    b"?N{$Ph4-Zfzlxx|4uqQU-r0jvSapwHie1)qWMRT|JW!W-nno#>;){f>wVQD<2=^+I<r}*a8yL+rb*=Ofw^-}6%jP&T4VLfz=$k"
    b"#$yjX|t<tZ53Ti3;9%jRWoavxs6@qJXHDUoz;8HJz2wxtPCsK&7uK`M9;db;NjJ5#<GtThxc6iE}L}pAN{<FhNH~bxtDwu|%_X"
    b"*0{HdZWKeh=x8-~;k61pDhI<;G~ukr?Haekbo5wjV(<Km**10!Ds5+8nSRugSwS}HShF3qTtNWPF`k`(36;~e-s+j^aIHIa2d;"
    b"pSn7<dg;F>R6bPs)$7hRo%=h@nM#Lxk=d>hrc+ogiF1&*dvcdNN?RZM2qqUzT^>aI60OXOUi6S}TsrM<N8XG%0Xgw-`rgLa&w6"
    b"hX5Op&QY&+IAeM3&(ax-#62x3Uh()DM83&ul9VeCFP@7M$UdaifmuaLt;00Onpk(BM{Q^+$jz=Fz)znlzs^v%qhJuuU|LgdT~n"
    b"Ygt4n5K)%OVrgk9Zv!~FLBM#BUtku@=Q+y~sb#~;T6^H=2_mav6n|;T>nN;jujV)chcOY<0so!?=_Iiq=Oya7ozduWQ!h%9J8}"
    b"*Trh3Fd)W;>YMq_|5aR5Y{Iu|Y^E##{n`5(W^SdOWpvsNswB+Re$s`Z*VPg^dA8V1tEAQj_;v7Q>{SiEeG`N2v+3^90CYYqPsh"
    b"3OdKxo_Oc6NvHT)@~MDP=or2I2^o=s7}iy<o;BGNq|B!Ru%P~V%KCZR9lq`|`B_k(MGi<h06s08x4UWYspmo#kPYP+*}JbWcCd"
    b"Ac6mMKUr*JtdXqy9NrKkm}a7Xc6l`Vo&kOQAKxhqt=;F=or$I9zh)A}xTpR}j4a9R+vZ`NfW%d;EVqEYnG9N3wZ!kwH=dsl|Tb"
    b"i*81Xj0x^Jt{^$@_D`7%N>O(kIJl6BO7X2f$;&_DDlqOJ_6POtD3z;rl%q|$si?ohoc(sp;Bo&{q#Ji?4me$t~EHJbIZ)lSj;k"
    b"CTVPJN^=yAele<FQ68uP5Sl5~c>fql9UF7nzs`8R5*SVd3be-0H9i9l_^q)3$X?qWVkp>{B;&;>%_TyBFl~a3e=y=DeQbL`rki"
    b"H*x8Fr}4|8`afbYqPWMUkon)<G8wc-)s*Yj2VNcDkjNx0feP-l1vKyz53>>3BSIH7-l9M8THoT8~{O*S)5ku>5}OjDUK^9UDs0"
    b"Ng&YYQ$6iI*f8}aKV|lH4p1dw#)H*puw?(y!QS$7NM{X44b3n|3wKJ_+KeCAcu}>ZQ?M~XF;s~@3=IMDA3v{DCC%B9d$xlv^<I"
    b"bWM+HGG^({gRSG|q%S*O^;JRQg6>}y&^CCHU?HFJc_oXTA)KG4c6-3fzY)(>@4r8Z2D5}>c``?>nzlkyX&kI}iNr#ER-4~%w{7"
    b"qg}I@`P=eN9}iN|Fn10{7E)kpdUiIAv@G3^Qj3nNtpwF)<11Ikg|sCAiL}8nwB`|66@C5R-FQ<u54=et^UnXeUaSPOQT929V*>"
    b"kST;-t=b(PpGNYAYn@23+)g#wpid@U}6&3mD3>Bk|JKl<?#?elFrQ;<ApTO#7#dYS(6@K+Tl_*w+A%>ovKvbj^YttCy`c=q+@L"
    b"M$2@!6cuql5kA^!)a;M3jNJ_?J{cSLGs1u&_J7ag2`KDc+{L2$<~rn+?{*V47s0RAM{!sbjqvF`e-!OzFmrj$Z0)5WF>>1;tPq"
    b"@0A?4X2SapH?2<zI2lc6y0!JL5i_|*06L8zco!e_t*o#E#qjg`$nVu|Kb^KbX6V3GMr@l%BNSL-J<7smUeVGkpoQ7ajucaKrjb"
    b"9l`JNmDpK6)#p_OOku3t^81vF$I>;Y0Iv|SC4vhBbHVwzqa2E5!0I>*M!OVK6n40S@wrD3e<iXNa-TA0dmAx4_Ij4mY{zSa8x&"
    b"lXB}jK*hpK~Dz>%}$TvW+1-Z+=x5rsR{7eLFuEu_E~@Cz!(51m&F1pxV<lG7(k$dGSp%!Er@#+Iru3?q5z|WX`EjmF^q#)&0yS"
    b"R2W7emcRLC+bh@g#b#5E$EAmDj1Y#rC6x_pvsy*6xI!8#Qbe2H*EQW38L)2&h-Ggxx?ogGP*VQq!Qc(0E*1A=`eJzsfVDm2c9Q"
    b"hrS*$CuqR&UM5id*hpAKg-f9g*jnuXd^4>tN8?Mtem>ZHi(HX&xc<m{v$XMd1YFQ&}FJpU}C#67^2Pc<SC!?R-^fjHbqNF0RXQ"
    b"#|}2+;>mEom#!|(tf9Te@qKHGg5hH{0Duo!`B4)&V@wv$qRx0t^U%VW@J$X+wS{iul`a&rji<rErRoI~0VeCUjKO8nPRnxA8{k"
    b"4;7uCJAkek2K{Oa$9r*(VOir;!cIVlWvYL5mA&>`PQD&=r|wb5<EzMM&3P(=#p+O#P#GRQ5T)-;`*!@paqj44%*_OsL1D5jno)"
    b"$<*^3rKcMC60#tMwr;yP2Ol$_1ZbURqa+cjDpQSsk19ScxNIgQqo&DN36S7CBAfx2Hq?kYY_=4AZKs0X_9Kw$0_K(dVayH(O~Q"
    b"MQWpr+1teOHG~p3?ZqkT`r&+AV%F4&bqJ!R@4xpt%^w9x*Tqhj;bNP_FJns6klag=%UNU=4--S)SoylOX!o{mziBiKkoyT0W4("
    b"U^B{8e9@S2Fa?ildKG%<V&5qHd6<>zYDHyS6-+T>@+@9P243)+N6kck@9$BS+mzHJ*4sYkPsduTtNRlH~lXlN3Q&cf0SMKXaF<"
    b"S~tB3urWIi-S#cXXItCTCVsoHYJZJ&a8*}GP`}r<>sgWZSu$|OeeaS8x#0Ts7#QBEQ+xwXX;=<-yKt{}%ZoGJI3?Aio-EUC-=2"
    b"E7pKZcnKLYr{!~~|-8o|^--F$3(-t0#1Bs^Z1>Tg*5%>;p;5m#pV_v`KeI;NjytsQ-;IaARgs2Ip`3yC4NcmZ|xA#7&0wZE&r{"
    b"(9$d+l4b<9US~t+-K-9*8`MKD!8{(gT56@QQR27UGGoZhbCBv^sfq^vxfL6hc)VP6fxSqW;16KdU)-1Xv_{QaMTmuR=-t`=yP@"
    b"w^|!$Gqj|&G!RGoH_gk%2hbSeg9K{$`Jx1eB@$@aimKyb=GFp;v2OIJhtKL~tcJ>&h%eEa1>%;YVN*<^b?N{fG(kM>{Z>Q7diI"
    b";-e5lzL>z(aGbB+>S)<>9?1ZRr3U4JS26(6fF$lg>ZYrz(wzc>8Vhi2r@94*ME9JuffCBPD=dv(JkL)N2dR@mPLICz6mv74kwp"
    b"%D1%B&)Ej>#O-ukt5oCqZPV#lIDakOALD`Nx7^E1fku&MgQB;xxs7Ug>hs;<EbRs4oe7K@iDOM8Mv<@gEeaLCJ*AyHsgYaF4)a"
    b"GtSBnd@EEVq;3+jeYb^!FVrXzhFigw|hmE+4x7h-qQj(2v|B6V;NC{OU{>@k|xS)wlW;MEasWsG9@YspdFoCQ6YnvDW+a6`STj"
    b">;;*Krj5Mpku4Xk99v4t$9?{U7cm=RJl~I+lmm8bm*{*<;@343Wd*~0W6N<_fG<I<1}*49?O8M_UJO1ufkjR(Pwa!tvS{~=26_"
    b"8#*rP+4PbhSp}S^mP_T9o1@&%I2_yRO@HF7?iztUU+^NE-K2PG{dyNZ`;3*+z6P0$Q=;!s)>Tk-bqGjIO=%8<|1#OI3Da*&2wI"
    b"~y;WI|_Ej8v(zQMGP5J#KjqAUif9b&X<~)fmhK^fI7$J-K2+z;Dec?1U598`SmeXjk>AVZ5{TPfurQsB)00#o1G8r>ZDZ!IYQ|"
    b"9|in)le(MKnrpUfWo>}hx!hq{E^!3#v*edxB+6BB+atQmwBX~{7>Fw0tIg`e!MfT(ts6JNzKNeh2WD)E;zl%*tTo$5lVU$Tiwp"
    b"jhs=3$0z2F_V26<Hf9<>i9GqC|rg}#kEE6(R}v0?4iFPi+XVF+W4sPH(JDGe5EeJfD9Kv0Vhkq=EVD3r{)e$*Wg-@#!a7p@6Qm"
    b"Em~5#W$aN(j1FSHR>IYl&}m)(O=FEW?o!iQ0nO5_;$MXvfKE@Y^~&vaxO-Rj`c-{K(p&>l$2h*b(rIQBTk!5K!~?y;qGMt)}X("
    b"38f-KE4F)CGoOKUI+Xe=66fX^%4gx!FvJvFyY@QiE5V;?0K@y<^I66S8mfW6t${!uw+c-jNhY{|%I6Q_Jwcl&Unmu4j#G{$PVy"
    b"WV5?mj5O3eDEPl0|+fXU7LY`Uuk*y1dJfrKs0Y3qF%+J2k5d`kIYC21m5qcbf6vsf%m<i=A{P+Ep^b`OumEw$j(cqsU~h0<kd0"
    b"S$lu}gqvSy@VXMZH-ZA7-@c&jPKbXxWE&mS0BBARC2?EIqdZM@zcpE<0L@4(bi4U$O{Md^lt}Dv<?XD*)L&N}Jvzw)KKs>=b{T"
    b"Jji(k91hH_&K+|&_J24J7m^{bw)D2Id+noihqolXzXcG}fKPR9S@JnTR3%<|x!c~$vT+`WW&dYK)ms+Cmm9sVX$GaHy)Z4EvDm"
    b"RhDmuUctSxUehucVcwxIdhb+qvNgnrW9zrh}B1l$?v-u8xUrPD3=oF?6Ks@E7gI@P<hoeM$QJBK&C~VD+A+|*l5>bTiV0MXOui"
    b"yGDpo9S)|R5!zmf?E(uT<QP&w->``f%S2|T2Ktm%@AoU}(`6;KkyUR!+P+dZp99aF(4H|KwiRnxe-*Uy-CLju`3y9~;?JjJ5m*"
    b"-5gSHhV~=p5qFzJV6OS1{jTSnmp<U$eGMp1s!Z)P+|k&j3f}vNvujMju@|Eqi+n3`-S<rMzKe@fsOxD!FGUE+q`rfxYdZ{mLm#"
    b"#8GgfWic4ITM?GGsfUU}*oh##i;nYHo*sW^r!H|AV6-BS=sVyn$LfmVS{q&+!)nwYKLIIqpMM=5WYDHqOLLucqgpaxm!#`0qTa"
    b"3qzi?H;!y?mc6b3W<vZt=l7%o`L{YDQc2=CwSy;4-@VE0AkLDZ0FE3v96-P@ewAJirT#z33F|1|abL@yYzBSrvKc8Sg)8sOee8"
    b"Km>qga*X`hIJvC*RL**0CLyJcb5k0-+$E=Ss<p_tAd$zIHZ@=+P?At7tTG~(i6lbi?b#XWl3M<Fd<w>4mFnZH@VNWF@+~~GiTs"
    b"E(Nu{z_?gRpq%Ft;Wecv&jH@0))Ikc<H58YI#RRFPn>8(B&536vnsnT9>ZA~<+_Y{hx@_ZT7E=e0O($_4k<`-Xd3R;lc1jBUP_"
    b"|9?2uHDs*4(lqhhJB%z$&#<WIxO4T!NyBCv{`;zIPHyB@0ZZjtaa6B!>>w93X>xEmI(}*ws7&LvU2)-H}q`s<MYl<LdyDdbQNs"
    b"WM5ueHF&6WW<P%tq!YW=l-@NDg4hos@U3vCZ7Y{GYL8BxX|2kz)>KZ=8nZ4qUqXgPNdGS3oE8pQv(x*m`NY$iv`3A*-=cv!dkE"
    b"8|Zfeu;2dZgkC4<hJvxU+a1r`SG;-%rWDf~2VA$a_kMM?!uk(<1|w>D0l5|!w@QL15=AI);_wquM=(9_=Wvg(7)FVpz;uZ15KR"
    b"^6p*pZT=ny*ebRV_3>4eCsm6P6v%aoTsjKEsO4A2r(5)Ez_nkdMMe#!QhX~fCQHRvO1ES2&596JU@L{;8y28^dPR!x8~|LJA<H"
    b"=?a@T<T2@kX`CW5^F-CZ+qv5Lt`<B}>ivv9VYt44(EJ+Rt=W@1X&1<LCIL5QH$-Kmr7-yBitgsBG0&aB!EIaw^ZfAsfrFn7$p<"
    b"0&La&WOo#w=)zVMDY3cKBsGF|@ZPvsd7|<4nD<wGPXx<3-1_G{L73o)Xu3)6xq7K7S@c{6gxkx)_Fim&|`UMMMekmUnS5bFRfN"
    b"Uzy7K?hdA7`O9?>4;ItDJ+0C<pl%<pLM*JeKz6$q=BzaE*BNWgcPnGO-pvnHZHJVhsUdMx(TJsEVcu1@7EW?d7MX4Njj}9Vy(&"
    b"}j;W($29<E7Lv%Aje!?XsdI2vEIdT)cZ+UxRw&_q!EYTA92j``J_O8odnt*k*|#f;0JY*Kl)BsT@pc0HHJqHTFECGhy^F?YH^H"
    b"bGqDuElA_0g`N(TV{q0`h(fWP7&R|OLy_<h%<>`qwKeoDJ>wJ!#vIrUOy@SAm@2&^trti-J0*VX6-(s5JBB833!Lhe$=pE0xi7"
    b"m?P0nEEJ&<z{#3TgSL1q<*R{f}b6Jh_kz*0td;Ko&N(-}2PD{zmpUwE!PGIgiJj;ng)FqPMk;^q49m^((yq&pJzbbtng1lTOUl"
    b"=9=0J`dA_9}aws~Fpz#R`GA%TtDJUw0evm7na$l_oirhUU3;<c#shk13GLp@R1};Jk9RJes%MUR4~7aCAU>=@Vb|X*EVTs}chj"
    b"W2cYh*NRAA-H}qu*xjeDYo(MUjBCVn0=HB^0E61qK@%L%IXE?^I+aJtEsw#eE<yt%_C@V{3#@dr%r!g)SjeMjptfI?Gu9(n`(5"
    b"jyP5*ii&Q207N%dH6y&b!UkdE6ji)opzN4!-c4?nzp+1l)7Gsv7pa*Z=iP>^m>30)1Pqr=_X>lxH!`0zC7gTDgRzZG!Tz2dcR-"
    b"laN$_d9Bjf|<)n@~Q^s=m>?U!eBJWtfvk@{!lTV@?9;wm#EX^kFnRc%JbkO)$xI(^hfdNvn`9#j^u%_X%f&7^J5J6#<aP|n!z<"
    b"Y(ux0^7FBAueN7kKD>c9?SQDH}rqxwC*K{ikei49OLNYw0GdYgq{#`>0oN81LOp~Sp1#P;PC>9KnJdxD4<U`n-A0o0vq{N#Yzh"
    b"W1DK%b|1ZSD0XrksOjhu-Qjep*AiabwBS%Kf-&;j5|oF^v|N`V@_nH_Gc?8>=EBs)zGkh<2q|qn2J1Wv^qn-(sNLUCrtMYRDAj"
    b"RrtvrYq3Eu{GWQhva++(5Ao$$66=qMzE(C9<*lPRwEv#pcrqh9D<;EM-P)l)=b~!pndF%uk1)$@&G;^wA=-EAyqf61rvYJaP4B"
    b"*rr?jnW5L6EwIL+CFbvgZi#QkSo^PENc^40gWJ?Ic%@wA$QGz@!5{~S09hcZy?h->;rPE0z}bc^p|6_BsCu3yY`%#xD=GlwgCN"
    b"~LNWey#pA!r=1cM5FbQihQfV3`Stba(7nDU9Uz*?Cdz!nlr9DAg9q{g&|PPn>&Uk&-0@F<Kz1EHLb`|dpTSkrhVtRrdHHI4#%x"
    b"i=5F8|9OiB-P^od(pOqB0JL@C4n)To18}zkDj~90uN2#?T!ka}R8L5{klU2jcSp{@-v)M16=f*CqS&NfkWetZW*epeci83oHPI"
    b"FSV6T=kk>#br9-RoN#<kvuw9?n3iYwM^h^sBd-j7bpo606t}r*zczHC_+_@N2_^VI@1{uew4G(?Imc)R{Lo^J4oU9KrVSHnwtd"
    b"0c}^!#hwyOfy2wsgW3Zmyd29OSwE}LuarfCnxh902u>oxP=K*7$Ku)u*gM+;&c$XeE2TO*ErrtLHC-8X?oA}Q%i!-FhE6YsTjK"
    b"Lh6ac$ug5@30eDJj<ej;WPvXr#SD68HQoV)m|=;^e~!XYcy-w}J4qowzt3y<_O9dAgKDnO&AIqM=~8bVnqmeIVNV^q%_wu?7+*"
    b"Sw<6IBl@Mo%$}LyS`P{el_m^2JU{p`Oj5;^Vg1)$Jo)xoo%E4qV7Cv@BINEwM-f1?k)e_#X#v1V0A$gfj;)^qvBx`66qiW@I;g"
    b">`~1e!+`CG}X~qw4t&Z^~2$rGk4IZ65!c`fe9pBg^KRS0)R#>vJzSiDx&AN|rw61V%aeJi%8q*@aPRK+7D)kyxc>Kmu8G?&Z*v"
    b"z&@%j|WR<c&?uSH4T<yLDQdy;bcqs!|!CSLev&@pk;yi#f*MNc8(`ww}EdG;j|EnW?puR7aZ=UMJRomc+MahA=p1INSlt9b$Iy"
    b"@yr`H>Rj}kzp)w~Ry_pwy~((tWM5}{ODIY&Gnzp&OzY>y$m8y^BwrM>*q!eh$Ewr8erT%*YcB1ZFeG&}*r1P1DW$De-y-*VtE6"
    b"8wVdW8&(R+d9W4VAz?%9}p9LkhJiidBl0V=G{y&UgcgFG<#F#!y|SJZ)#I|JEMMF?0Ki($FD|9MqIUt0QHUT<r@)7kmK94cAPa"
    b"DX}a#7ez^h}qQdaw%%&16xq-_KIf}+|V%{KV6niQzAw$ULeUk93s!wP=En3dq5!|@XZ36f3@^?&=aQKbwGJmQl)~}*QitI&1*3"
    b"DQMWS#l@0AIZ-`~wqjEo6KhzcLzAO6GRYBK&>eY;EIN^P$t8>YjIP7VpR<^yD-uIdZ0{0}Ded<B<67JyhVvVW<)eJ{zp~Y(val"
    b"G65Fyi*K4Rs#%KIGfXAFLaTK?CVo`CXmkh6ZPj`q#;-jFi1sy368NmFdk2+pA$-jSC{Bn`%=b@pfKnWf9;)1}2@SYvU@znmMa8"
    b"#1~~@J9;{uZGRo#QplmSRF8pXeaz+XOgPzYscf-q2pF>}c}>IHQPFIeDXn$lk)7bI&q@+(fntWIiGmJ!7D4QOo~6EWGO7sYYVR"
    b"usYtYUiTlP7Y0$A9p9lL79Oi3irLB4d90I0%XJPy*O4><1S!pDN;YE7}1MbW+uCz8>%EabHAtJx&i<0h46ELZPGXSFX5k)bbl2"
    b"NmP#byS%28b{~k!gtpdY%i0gG;P?yvAoPi2}Nfo5LD&~2y=;E;_M`7T>`^GkGAwkRPQzVP<cafp-88#{8pD5n1b)|)UuqX(KL4"
    b"*{r_63KWk_S-Mb}v2>x2{gMFlSz}+*XA_m8kS5f7*p>J=;*Q?ky7p8o(m7+Z60%3v3kf=5I`+%Q%`!I^w3h3)R3WBG(rF%yxQG"
    b"RaCgqfJCgzD{4Ugh4JdF9LbW+%r{fx-C7UN%kypemuj1wVhaHbzUw(s*obBFT(F6(&|}Xp_!-(>Bei-m38e-p)29QF6KniA&4w"
    b"vqfvJq~I{qlg<+!tAKC#>VR=a-fUNGa<!B@93`cV+QpXDd#?erCU&DeJ)Mwt31z5?LQFI0cP#&!dkO0kOOUZmFEd$pw_=V(f_o"
    b"}$zS_J2&0?a`ZXxHgakCwDukMaF{^}7ix>$vV`j0$}8IW)98gLxd*VhxArsG*~UO8qRwzS+j>%LDqbans)PK?4??TH^r5{bI<6"
    b"xnPgqAHSzJ#BG+hDjLbhy~6UNTt0K2TBP#VFL+GhE;pW(u_wfOGcGcnk`bXdo_|k{JL01>nU8C1DIS;7Q<L`-<OT2=&JUW7Vtk"
    b"=01=`Fb6|ce9mu#w?o_2v8)$o}sr;x>S>6J1lsw_r8Z$^ou8sG)$%R?^f-{~vF?SfwG8X&Hmj5~ogaPp0gX}RZY;?w+*$12Z$0"
    b"5;&tMW@Xz8=xXnzn?=Bi^=w-EtGJ>@L#WNuZED<&kHru~-{Tk|zGo9f#5K)SK?eh-YPxopyOwsM`r^H0vDHo{qA3H7(y-Gg%r>"
    b"X9FCjZ_LFfgWT53r2{Ed$100bOtL!!ZE3JJxn+oH4`XT*<y_kg^jeG_JEI5r-GqCutuMDZlW_jpw;a_=?aNLG=@o8X@b8a#ZT2"
    b"$I2w{z0<eqK19@Py~4A#i00E;MQ7?T!8yYt{P2<JHJnz-ybZiXHY_R$&^M)vXbOe)#Z7C$@a5w|jRDMZ^iP0)`PF86W`?2Qx6S"
    b"^K9FY1;@fKKCjM=&#L57C@%1Z8f-5d2kVFI|5((AY!nOHXXELvpN)rS8j52d^<1Q$0@1Xp@Gbw3%y=q3!!1~NC-nOb^g<co9s)"
    b"+D$oF<jCV#K?ASF!D-G!CEJy9t9uIXlEVb!bv&L7Jpvkba7X4~Z#;l2(8TO@(A#JEi4b_PchM$(aQAZv<v)VAco%F><|7^p+YB"
    b"V{BZRHxy+!SnYf>w!IS;wW^>Ah<?V@}L9!Pi*p<*1%;TOD8roA>$rbykq+U;0VqcULn~=4(mtSY29;9Qw-lzB?w@2v66J>j2MD"
    b";jO5{u&d+eyUI13`-9QhAS4P{I@j+kLqo5RlwM!E|32zjrS#V>UWa?>KH(4P_sj*#c8Fz}xaJ&DS$B{+X!&J4OdTRbvE`s6X20"
    b"2A8_TEDfXlOCoW%iy%=&*#!`mAvmQAB)xCU7AG97hFE5qDeiF=8CYxn87Y2PWzZ#3!)X9;ouHGOJtC7vD);w9E~O8ZrJh)%9Xj"
    b"6fFTh6B|QJS%zDFzVpxu~5FJo{F6lyBPv9pGt`qm!}Mq(N5LH^J8`h_P(6|SeB!rtpT^Z*6UdDYXV}G7N?MHKDvwQE2B^dh2eZ"
    b"FbhW(GonCIdrNfcu*1}1n>L>-^`t>>;>>x}-hvu5k;hRNCNGqqlQrTMTlA_XNFt=n+gL>PMc;$t2HEA;vd7PH>X8xmfE(aE~RA"
    b"ZNZtKMmQ$1jPg>13SWdH6C0+v{k6uA)2fek&Q=tElP>_aDKY(=flCt?qShlih5M_+e5=giXUprCth{r;OAWm?Us9c*Yz*I)@4z"
    b"2bFx<2PXuq`o-iN(9fu4^3hZg$ha3yUXJpkL5R%?Yk|9dBg@L;phBT}BIz_71?Jjr5m~tU<f@*wyvwPWDg;;4&94E4KY&89`%Z"
    b"e&0o2qWQWUm|&zio@1<-sn&j8b7tmXkO<<1*S1*EZ~9rb;+EJlxO8SqvVBHtce?U3!g5}5ffa4hfo>gzc{pgiHoYIz~#!cvyAh"
    b"$>xOy4n_Pu0J(=TQjCEBz)7HI|Z7*iXn|$popHxQ(49?)sWnz-la8cG`kkPyz&5<#xpxqpgr}nk4Fik)MOx!7baZCsCrwMcHha"
    b"WW7$}%#rJxgA!6^KpxSjYQnaiph{Gi&l=)VNp=xsGtnB7%P@-9m<I2fNsd92K`!j)@EXsLZ=Z$K_8l*kkteUGridqj=gWonNXC"
    b"SDJ>Uyg<jDD=*%pP#>F@804`~4`y(yr06v8G+JthdY8_@WZLzIt!ATT<`?bNA_ZYQ3jgWudcTIpgJ0n>*KuT?`o}t^7K{%0!c;"
    b"#qpc9z;01iua8RKSR%})x)40<KQ1@39Xk{Jj@I#aWs+Y{38Nfz&HL01#MOAQ=uDApmk9i+E&5a(vko%8LI!zYtK6;N*&E!8q`R"
    b"*%A?NWc&#|AO!&COsDb7Rhhh@gejkY&|KfkZC+rW<+gEGS|feV<57A1Cd=n;b%l+Ya6=8Ox`vn~r~#VAK>Qa;<bYwWD^nfYM8K"
    b"zpZ`8RG|q@vdvUXt7AB_hr@at})zjKRM)81y+sK_IAeM`)B#A<Z-Zpn^&(K^Fsq8{5s1adkU^eKg60kwcKV=xV?JOvE{LD@^OX"
    b"RIh3`bUH?s1X?q`utKib2U*3kn(I!NJCdg{x)T5<6ihmon1MAdWW_76Mw)q}V1m~lrpbt_i5Q53pPp?n;-bkX@^sefrLXsk%mn"
    b"`?ZftQuOy3uX$V*<H#;_v7H>gxT3o=?THc#(u4$Ipu#%SbxrXIo{LZAK`t(8wSmPDxlFA@SEX_gTnDOK!t^vzcqCRjC#?v9gD?"
    b"k6#tf*{&{<@wp~+TvgbcELc-^ym>QPmzx3a5LIJ0U8h3U1>S*cwriD~S1p|lPEeaThan`bs@_f-x-0Nfz7SHL^@s%XSrlbb9;-"
    b"~v@oF@kRr=M$^XrtOu{=H)uXtN34}C+tRt%n#z1`?Aj8|8^v_wZ3RqE$S(rOZW(RiW-U|R7&vftV=^p|R@*s*MnenE%2scxPou"
    b"&RM_!ROWS;nk4x-(6_wLo~1bjm05s&;`};>d}LPQnmS!!@g$EHt)6S=%+1~s|nFoo}>Pk(SV)hC<|byA_FYzjT33J00wZaZMF*"
    b"TjB|h5cSqztji9M<tZ};#UK+lwaaLu$^yW(%;*DCQvzd(Hp3QYM3PyGR?HUjkkyX~8^yn0el1Uv1z!ZqWUQ;`_Z+26G<CB9oHT"
    b"Yfy`!pVHvM1`$0g@^9S-Omp*Q>5epm_xeytTu;^f0V_fb(c~wnI7Qd;KO+6UB3Ga@cZLz`_MocJRP*$fSL_mx>(pzF#HDF>Lc5"
    b"H51q6Yra*S48GVdBqd2c^=^Bl>@FBw?xj=h;LNJBlq(M5`V5(vVDP|bKMIwi{po>zRdXz9DdG`liJ#OTTZcFhxuUv;r;e<(+}>"
    b"M+X+_h+dDDsuLsJ(ib>BM>;?iTh$~j;m@ZpLVWO{xi0oJLVcbPY+bmJg)ET0mHKnHk_!dj$;9jjcAB+bsfl3(ed$cf=^HnV4DF"
    b"L6!5DC)>%EKOe2#(heb&vKoLFaIG)a5^$FH!I$0#QB+ssA2BaBT<zxBs25H3`|^diLn%3GSV3w>x^l!t}A$RPHk|-)Yv<MbFT#"
    b"nqlum`HJ^DKCpsLl{#V;q3BXrY%~q@Et41Vk$`kyZwNkExt3c>i#{-z7b8GJazv9N++UB*0|8?)JgW<+~x#J%6&&C4JP>V>co?"
    b"0EsH>h6j1+7V4^wRb<dy9@~Ig#VfyfwfT#{R47&XOcak|c><#V!y4x-a*?SnEUfEP$S$sjAM5a5qyG;e`mvm<!ioNxm=qPE-M~"
    b"Ju(Z$wlO(JHhJecw&ktlu+a<;8aozZQJzQKsRETv<4kX8pWlLk?r=tH7Cga9L^c_2UUXdBN8MP0JLtAM$*PsQLAIlN9(*z}U0f"
    b"<ETZELIOFn+Kvq1Nye853v144=$Z#Ych+AuCdwtB=)-1<jc=Jz=p@^@dFRSu1nwbOmB;M=MzkD+tX0j#s+l-hem2z6jX5X;*=w"
    b"<(>Eu625JL+av`C}D*}{N5PBW^d{UMmi7*+nRTi$PHh>%SlVhZ)8q2aY;*fr-HX!YpA2uyXB6o8TOBMw1ssO%-9233gAPK@>VH"
    b"l<%qH;I5BFgoE2(~-hx#|rOx6C6ql9t(Dg4cF6n%XA{0NUONgciUV`mr_-cz)=h53}Ft>e%+)Rcp?0raWBn*EF27=G;UpF{BOG"
    b"?~kW%oFh43h5vB}=hrW?k#7Coc&ROU-se5)8>ATZOlk#XhO%tXiZHX@{)qDoqU$V#Zh~JFiYG<*oGNWSf&GXJw&rFgS|fVH_wa"
    b"yp3u!9;NOxn5xkb5VZVAcb&jbtX0RdK*=);k}69_OpMx+(z-vgk+DgK^fn<To0jX!U}g(KiQ`~mbw!q$A40olhBsE^vm7-Zf$y"
    b"(<+QBS$@g(H}ThGgB`VLHM`e>4N=l1A8+Kc~>VRmAZ{7=nM;SS^)V56|v@K=>0*hq59w5@4~M(t`RZy4X)+ZY1SQRVID;{h?Ue"
    b"DlrFykFRO3n@`h_qY-*^k+1CP6lgy03-kS?qAivSzi6hQi`~jlyEO^2w}0X!lS<{T+><9@SuIQ-pEK6zg$K21H_;N-Kjl=pBAB"
    b"Jr4s|wv}_BRH<uN@{=OtKD$#F=VA*1`#yV78lAw{GH2)}+c+l<!Xog9@vOaZ227(^Kg`hV1X#F6~eFg)JXa7_LAW=MaVAwO++*"
    b"x4PKftY0yXj#|=!U@be{}9-b0+ZP&-aWL+ZT(DUh&a`P{23C3vpcz^Ja8(hb;Y$B&o`G=yz8u$u14`p9Qx1`|*}c@1(AKM;MK$"
    b"xK}d!oE8heONDBSy<cS@6LMZ6nM0_rlqWJq&a88`e-abtkGS?i*vMXMAQty^`%4svtJ%LL%WtTOs@=PFCLw#z$$L#o1YfW7>uF"
    b"-C2n-8zmOIkP;IF9wQ%U!JY6`BR=5KUI{WZjC3&|sYEA;|#uiKG=ea%6|>E?afXDsP?3JFX9Oug&vf3$UGf5fdF8mJO=_Qt$-w"
    b"(L_su=m>h8a26qX|3+bVe)ld`-ru^^HOx|wzS&3V{u3-65jT{BOqGe#1v)(PZa7+hj)&QtexdGv+_Lx3TAL@LXKR}1{DY`=-LA"
    b"Gh@>i^6OKLK;Ke!9x7Et`E-+bvlm4|FZPL<fu+ev$4r|=+<aBs9V7pLAzk)fL)E|EN3R?Y(^Soh}tp$k!kQf^(4ep^l(~%VZFy"
    b"*P6D8txNjS~ym4n8Q)z*2DGRdtz|Z17A5n4EhNj-%Al>kr;p0OiXKxpS-?8NAnG7D;QjsD{`}VhcU(>26DDh0WW_dip19CbT{<"
    b"kKXk}m^-31YS9Vw9dM-rkw05-K`AmbvN@-VRRzCKLDc7Ll8E~2@fuP(*9enW84|fvp_A4$px&l{J8CU_$t3j_c@`cv$#1e2S#$"
    b"nb75f_l(UygLgA_Py;3On;44NQ_K1JIwu(?wS{%rnBj!iPk+H>SnDb+Pb(c4`4jczl=02r0VYFMhplYf7(o3bdJR|kO~hqRWQm"
    b"H5BEwAyxIWcC2=#ZXC?_I|gq{}q4sHbT(@WDfyVD){p#&>ZXPo!|+KCDey4>!x>7`ACJ{`M)#67k;DI^kA;X|BKMtw<+LADa;Y"
    b"JXd&2j6MVhaTI{Vrj8TsQUciS$MS+%D?Uqcf8m%{0S9W7sNJ-L;dxO^KW$fTls-cOmsdJ8X#y4OESmakn?y>yGCf~?1x1`4F8J"
    b"d9gE87?+0!)}D&ts;?FAK={Oc{p)xpuaCEY3T<xnFpz(N`oN;aZ=Jv!*T_P(`Xy*HT>N%jZv!Hv~BKt2}Ix2HVrh?GBxMH{vr%"
    b"iX*4ep|Fjq+8a&vQW&g`hjFbn#F2k*FVpI6ja8yhx27TI9Z5_hYG%CFnSEdS@2!Qu$eMpwnnBZ|ot%n<UK?mZsTp!ZKUw*$&(I"
    b"S0$xN0do(L1py3`#q*=ynzS(wjf2Kd%I=&l<GSfUxDUAY?h%jEl>)Xfv`CC13ct~uYoC=`WzuF)7>fm<w}B)sijUZV4f%<>71+"
    b"zuBjAEpME2FFQCW$h{MD<nUlrAmGdVAuz#JCY<$t5H#JnqsZG#iv)5^D>o@uA*hw7yr?ah~;(nI5}hJ>;5cKq?g2Ll{S_&WDN0"
    b"py5jF<F<VOBO)^v&87=oHu?!td+fNnY6-j`pHfb1qP_`_>pYLysE1YS9MWG~nGlQ#SOE0@NQYRFRfsAq6CU*D^7-FbNS81B$Ak"
    b"?~Sa(e#e^j=bh``#z&*kkhprb$Vh99cX7AYkyO>wm2OC2{0lUYqc_!|QmKmTO?7V_U-urbRHWZdT4=#_`JIIqQ!SxdaR1RRrQ)"
    b"!_OVzb}laNv*AZeb9*!q3iSX-t<m>v=gTa0hp)|2BoWW|h$Ie9(1MOFyP`Ru?5O%k-*G(*RS$JJLr0DOkiG_Cx0knp858EC(Xj"
    b"_!hn2%KPo*rsqAkLfyAiWEY;CM8t}}%J@4P%Olx+mHG)L}ds!F3iOB%yAC^%(@GZBdyYc%MXbm@b<+24P(s8TwY$b~Ob;GD>0Z"
    b"w^_bTe9D~#_lK@%!YAIvCgKXnaAoDIe+j^9$16yV@FA|hE4~<;C_vj&A@fxMU1U(#obh%EypfN$oj-D9dSO}?VH}f%f-92R#qv"
    b"UXC76qN9#$F+FFjhZRQ1ogaO~8urpe86?5Pq#-FsJ-wFKl?6>nBV79XJ%&SS9OY%hY!C;1gn`-oIezi3lpis&S$GUm2xilIgzq"
    b"8r+J}E|q@1T!&ar`_2nk@)gP-0hz5!R35^AzTJhiCdO#emh{*N1Gbph~edDbR*CCk@y2yQ5d+i0bNa*q#QWyV;g1Rf5<1P7Qgq"
    b"ZfDet#34-!VB}7G%lrP99#F;`#v3<$Tpdw$2HV8NjFSJbrTK6H11ONTs;|r~MN%T*k(rBG+3Lu*ZNwnZ;%6E6r2;`1G9`aC!I4"
    b"u-_sEG!!rOHvZa_vG;iaN`jLP3f>LNZHzU2#9N70J@CnCqh!rOo4GN;_FdjhN%<3`RwQ-T1cek+OHno_yD6-(hz#SPml?0(mL6"
    b"N_{9mn&uo;}b?&>kb)UxkXad2qmkbGu<3tZ!N13h>&7UP4$=W%ic1`skI>VQeeJ^R`Y!p<x|VC6~&dKo~{Ef=pGiS<)8=fD!8?"
    b"EkKnE4Ni2wS6~D32f*jqvR%<Scs|lkO*d1Y`ocQwP`5Beld-}l^ITC@KXa2ySssH{I9*}N|iV%PPdo0?4^{~r~?QNG5#yw^LmT"
    b"2RIuUPUOsF4lZ0ivHN_C{Ygfm?4JcsAdoB?9kqGP4d@|B(-ilfQ5$kW+x5q5^oy{$kYmFL$L@azkg19bf0@_KO|uhcC4Dx2CWs"
    b"@~#R_(c?S*-Whm6QYV6#qZ}Zhc8z3_m&df|kzERQ877~Jq1%l@+&>1QV(*o1(e2j{{QiZdu0e`85`^y7?R>8o{B2N?%unCP(t?"
    b"-z^W0j1Ge7|7ui*&HtQ*YQf;v1rZPzGhBRi66nQL0MX6&47ZF2W!6L9K!sDqfqHt&as$SU>vkHAnw?rS+$?CsgT?Tr1t4(f>;u"
    b"eNgn7D1K(Mi^Kjen#~m2ca|XiOgL~_p@tvp<Ft>+HhMFs|UFiKT7iRFV_s?hYHEE%HkKOW!UV94v{Fg80VKQP7txje3NB!|Iv("
    b";5z-V|m2WrCxow);2hr_kxad!$9Pi#RX1NI^9)e5bfbT`UaCozcyR3}jj7XovlD^6n(%?#3X2JA*LN-Ix+4b>TSt6-QeVeMqeZ"
    b"ucl@~mA&XEi}cW2RX0%t<oxfR-J<>1LU^+LT=#mv`46*=;f4-Ys4h{sP3XqFmPyFxu#SnR8tGab$H=DfqUY5*q_<pm;kT0}$RE"
    b"K;FXd&;9<?tNe1ManTOaChv~GPRkY|PUb1ejsHqg;(8<pNjV74`MZQoV5nTNYiM`?()429;~bQG`-Esp(6U%#za;vlr9Py40@n"
    b"DrV+JTag0MaGn?{0Hp&&yBN<gP5&;Gk5YTsi2?JfGv;T;UyI*}Q+&F!8VdX5eA9hqv+SUHcy_2TFdVHVKaUxgcbrB0!g3GUhha"
    b"1AQSc}kt?S+Lgt{(s6UDYczOiDDXHS|kdse7SGhk|?*dwj=s4Ax4lTtcAIrHMQS5Ie_p*$&Ci}9(O=R`Am}xntEaR%S13%i=XS"
    b"&p7c4N0Xc|4#2MmZTqH~zPUS+h?C0NQ;&UD4$kXfC53pTXJZP6qw7p?X#A7i?f`0EP<$R0<K4ih=PQcN`rg+}53*2>R=011Ucc"
    b";9E$uhDIs*%v$8~1a?NbaRFucyFUHE#4@6OlY$5o!4cR*?NX2Cp)0Yno3Z1xAm06S!3t4K0lweV)OM3pcPQqg4o@i2~Eho>|DV"
    b"&E{XQ9hUi~^t*>d7YvoY&GxV)q0Qdm{x6kTBovY`4*e0}Oq&;XdvE0FbcbT(5MQgZ?yRNVW2h%jfyDb0PFRZ?Tx8_<TuUZg!f&"
    b"l#pn>a$V~^6$4c=*~HGe0RS^+JGb0e7pP-GDp_c;kY=+-tEClDo5GB29zqYZW*9}NM7_9J%D-|qhr-hEesf6bN40F`!yUXssx8"
    b"4CLYhH-ZS*x~iLan!#xH%GH!!>M;P3Dqxv!fjknNP??86x2iEg=+^3LQ~UI|92OLKDb8WDk5f=4&;FG^F7Tz>(7$|imx}<JRxL"
    b"$Ay$k=uXs1xp1*HV>SfO;9i+eQCjjZRUs+L9KrUHULRdxLedWE8g1b;L_hifdAs3A(bggI3Sa@*%vlIW;Dk{eR%y--*-#PW`hv"
    b"Mqt8FY^nG2pLSdcJ%57BP57wZTflo?7Y&`nzU})I3AMG-VFqg)%s$jXkk1#x&9Yz}xFQbe^hY>1)aZD?fVl0A(2Ol98Ge39&f>"
    b"OqPU9uldz`-HJMdYX(RzDu(Z8VqPRg@M*Y>FklTPucBXlj&i$v%SWj@;BuT8`=28H4HSGfmp6I!y(!FuK-0Rk+uzch4r1d-f!u"
    b"P&((dV|i{5FKN*Fx&LPhvWwTxK?<tU38J}5Cdq!Hu+t)$QDfQ#Y8=yIriR+CzeY?#6ow)V4D5@3}Adf(8P>);UV4pQ!Uq@isR%"
    b"W4$;Nr-~(+e2-@%G_Q8qw{F@DaGhlUkK26CMEKurYtjUoUPH4h|P)H+~BNS<3h-fT0PkI(x|)8Z^FGj@V7)bqKA}mWe$$n!?#f"
    b";%`(di--YJ>9I?IMg1-5bdzkt;VV+f(+154j_6BU!BPE9-d3v?D{mbQDmX<xp1u`cIlvsl_D3o^)0=TfGQW39!&r(bvlNFQlge"
    b"WTeSL&yjsW&Z4$-(|o&pqFWn=F&9nuvv6^g*{BybPo18(CAUS`X}jz3#ayr5w1g?$NR|WlgJ@ZXSF`8kKrna)#NRyPPyj0j1sd"
    b"j#z=9%1H}5GAqAHqHq?{1)K$)GL4WRmx+RN3jHCq&IZrR1uAey1#yyCav(<8-F(N+6Wy~M2=4eSrJm`ho&}PCZJ(u(nECNXatQ"
    b"}xTeGb0liyWEOj{0QT)L5o4Hr!?ME&5?VJGdT(Y1vKQe-2?@8mm*I-uipN>P7ePuq3;pq8zoc}{zHkQG9EyyF;%+<neq)2arFK"
    b"97>#Ntx{(O%!O&{``3y1$H}{5n9L)F13K2_gYZxydQk)zoyqk`|V-YT~u6&0Ug9>eTQ#Fiz|S)%qWHw>PIjrA~oOCRl3|Ea2d4"
    b"E$FI-{s{fPVvldciA!^&WCIVwW)dev`*v3c!dCEp_4tO=|lftejE&wP<BHdP`&L2R**>ETaPATA5dO@D|&`@j?yIRfKKQXlf9m"
    b"$A131EjsSYa*XX-+n!i@mvH#Z$TP;`w}%$-A7Htuze-qg#V(kVMkK9Y^UemfuVU1K)yY-}>iuk-c}xTFvOw8X|(2wCV;S9rRa@"
    b"I9R!tnw*YT`b^d`^g9WBXA!;2O{(V<XH;Y10E(T&30?u4Zey3cLL6Vg{iy!wuhFc9BK!XCY9AqNr*!QJpS7)yV7H+_Zl#79z!`"
    b"V{`KCxw{8qZ|pBkYi`0TZ@&Nu^%iHa3?6>M0j!EPq_D~$~2s)Ctw)DTmxHY0>9oJ#Q+?)Jwf5e9mfcLpc=bkTf&FHB~ln7ev`^"
    b"naguR_Rdx;$Tz{Om^cI*7Ict-x@^Fxb$T%g~-Cq8_C~Y_PNa1`XQnzz|JBPCq3<rKVl}v%+9!FRLH>#pT<qevQjDwow)sk?oyx"
    b"h7hmDWIV5Dzg&lD)iId(m@aezJDlL2uMdt7x)i-R3aL8q!ab6t0`ePzAbHyFm35!XDSJHchYX3n{3)==-HZ^irTf^Nk2koee6v"
    b"T11K!ldLNwN#(UdN*o%0Vr7hP$D)mlOaca;3GhZUF!$THI7EoRX(9;0PGCKSlV8nHZA%mNdhQNcyI8l8mH}r48lQnHh;1LN&7;"
    b"Lr*5$i4`!-tuL~yA;v9F_d7{0fS@FDbXvJ_=mfPa6c~xG-M?<zW-<?x>>K6S8~T`MpG6A;FSEo7+T!W{Dq6K0T?j&Tm7i6k8id"
    b"ab^~FKAhF_=<mmce1YJk2Jcx)W~-AV|zC?r?@8?6a07&L5iI*y+2SrgK+PR(fqQ=HBE<Px*6Qo16TDi2g!vXjfdbsHQx@b9OMv"
    b"?AaLtBqwtcgV!!PfHhJ-hpUjZ()z64>q6nhDXpV7EtdVNdtP}t+=o9^uy}3-Kpc435a9Un>orTz|C{7W5nW$-?t&+2*jWs`Tq2"
    b"U3DDT;pp?2(?;;ABVrV_6WHA9u;fy#eW{_c>*vpy35g924mcJ(@QtqmEphF~qF4!o6C8wgnG<-hOC4xg+7_=3B!}>p?g927B9b"
    b"p?woV`OeL+OV@{^KLlizbORhdS)w8IK&@|G`p9{@Z?ONXpmrsRO?XYR{)bBn(MX<ndP*KjZ66-bhz#I0>dDQsmk*(YSVH<D^dG"
    b"WebP~*t?d1cNOp;cH_M!?gmTUs)Kh3r043l<X<3ZKSD+SlV`t&n_lA~e($uKj${mLOt?wCiUOqJG#5#rbWgITmXYI#DRYMlz{Y"
    b"R@@y}C2@Bqr$qkH#iziZfS$0nc|8=(>0#PKk5+&S{M5<&c45?`&tsV`dOsnmxI=tqbw=K&A%pt9vL7?Y>%j%XQ9!>~i12O!+rR"
    b"BkrpMn?AA>Zb4-`5stG(qKWVJR}pw2V1%q#w*_$pyK^Y3u%yK#MN;4P84;b&??^yuS!zE*e-SIdGh13%o81#(P+5HfP)aThyT)"
    b"j-6P%5LbGmO=6BjCb5_A5w({q3O^ATnj^jh-H61+vUCV60B>B*t>xr)2=(luU_VpZvf^r34db}7-y}AC;t?3utTjUPGB(J!gX3"
    b"{vDud8uhNLMNg>Rk|np<)>)`sjoua*iLcMi0o)NuP$|*c;p;SK}_}SLYy)HAFgj_<dg}(u}mE`|55sH?pWUzwJ&&VD%O>?|$`#"
    b"2_z?F#f+@Qo;jjJsTl92m)q`j$*p0C7mjy%!>PORMY~#AYJ>MH=l7NjhlaRZ20LNm#Q{|6E&RK<yM0X27`2%FUPr5WYO-q^sjJ"
    b"6NYZR6Vx!*apGzZ)Zc`qU3MN&0h550+?42(+bd=HMF5A1sh)AC_jtn`Lg(N|Y{DJ*0*Gr-(9^lO>j{_;TVjt;QGH**-+FDJR5r"
    b"sak>dd`EpHOs#gT5L~rk;InFh7?^M>#y`r*P$$lVU8od=2aAR#=He~e#UrJ*f4r*NTB!ix3FZHqy_zcYoF#_9wEJ}`CS?{8yxv"
    b"d=3&Hn`A5RFn4lAl=u}oyvF}JGko={T+4K2~-Me_JyDWzZIM~zQtfMEkWZ?8k?)8wgxj@5u{JIoD@8c`(jKf5%-;0yTEy7eDuJ"
    b"h`_DUK5N7(HpJfD|I8A)fH?`z-n|;u&Pm*kd({IU7{Lzc^LYwtKNU8qSg=w({9P?!iEQW8Q~J;)QVkZbvj7`VN|hW0?+d;Q+kt"
    b"M*kT#OQ%W>Tfm(yNb9eu#kU^W7#KbaXV0CTg0RzU!7olSV#bdGkx2#p--BYwfB*il-?8gWtyIH&!|r<*o9a~i6VAEQn{VmKT&P"
    b"AqvQpaa7*85g{*;GnvC54xq^t3tynXss`-nR-cP*A2Wn|Y0kl90z2ww;^4)mvJ!H5e`&4ei~(u@gBq{_z#E|*Wn1j4VrmAE2cT"
    b")Fs0V#JK6ALn!YjVGLM=4%L{qTvddm{vLr+Y`T1flrD`BeJZ-`+uQ`t0mg0VY+w`%h$P{z)y}C|Agv<JLMj~7%oeZ9&cedOQQH"
    b"_42%KGRx;^cR*;`ypRu9)G_znTZJ~1jMUk3F`sgs=qmvCz3g!}!=iiz21MIN#u>A1l96tZ}er@QA`%K9z<d1F!fX}hI7p4%!G>"
    b"80zmRUI&N!g$ON*J|6-$vybcqne0*7<Q&+f^DTtF>$$Jh!FDb*nBxB6xiMl^20^GH&sZTAHH0Z7)sMUVw1^4cid<?Q#OL{qpX}"
    b"`tV2D9@%^<*9iI*8|J>?NZ-ZvWFk!)Axszi(q;gsq*ab!*=wwju-aU}M~?LGv?%A5UaC>eFBz(280sV1Cgvd2R%m1jv1CL4>cl"
    b"J-u>gKW8>qR}FQ!?q?M_q@C%WUkB0r3?0%|E`fj{r5{oV4&9#RF3Dt<jd0SmGUj$G8j?`$?obHigM2SttY^2|^C6twY?%`lBCP"
    b"+bwL2yDpY#lUQdfsN(13HVihb^iR+B0-{pfY9$la>)JuwS6-`I_BvZ3&E&gm=kDH<Y%u-d}Y9%XEcRka$S-rOmB;xD;%9cm*f9"
    b"@M{ZEs)YWzw(UBZ4Cq>-wF*>&9L0oNQHeN4T_wc|LYgch$WLGt&XXfxw5$V8@=Q57`sc=~$6$&gQe`k=I`c4wD;aCK?)3e;=cc"
    b"<TFwJ;60GhGMFyb(C^LYH15jmd>tVu5nd0O@sOyJ<EtwPu^XHfD)%o4*KZ8hrN~C~I8MLQ%#2T{Em!JC%uPB2U+DroYIwI1|?K"
    b"wOOxPLcUWIW>c1pRdEbOF(k5N3a3^;?L_By?B(=5LDA+}1Craec0D#do@?`+u)RTw_P~O}^Ln*VMIu<@$?^m1W-1qn6}ITU??B"
    b"52(OVgAKO0C1nQ{8hC6V&^Gz;EZFw#z{NY9YRlGeAvQEgBh7}xJAYcD;?7(g7h>6b<Wd!c_B49oq%r*{lM9l{i|Ro>Mvjbhl3J"
    b"iTqE;=coZ6x>jP5wm&wQ67DZyeD5d%Y&tQUrZOT6-?rX_ow`%?6$DZIkguMbHJwVQ6-)tIS1A(Bx-LY;kh+^KjPtE;p1i)sSMp"
    b"Gmn8P4fnls~v{hq|?{oSQb5;UjG4AAI2L%tJ*!dHVpzjn}nS|7N{(YV_l@Bt`4JK_`ONT1C(ZI@GuyxdMYm0^|9+o1rJc3e9mB"
    b"Fs?oIu<B!;J<2Ona`B@^*ftxG%Z@m2nc2)^Iqx4(Xx`^s9xg$RZpEp|z~L2?F{2+bNRJgiR`4^g1V&-PXiR_(<PaAcOL>6~k{g"
    b"Z&PfWn}|PD@3`U|4|fx1e<deV7p3m@S2~-G^%(^VxMB-V^XoBYq)RS{3h&mdWx+R)Y`flnJ9uM@H=AifNE9Z-5u2>#ohC6^HEm"
    b"Nyc2hcLfIFaq-Tsr;mW<+zpmeI}Bov(ap37WaL$GR#Ed*Hk&xDrs4QBXC#=?6p_mXzJ)4N4s)F5vVIZ8;Dgh^->q)IU(&pY41u"
    b"kzWc=zub0k41AO(GgMi^yg<vm~9qmb_y(Fz(yMgW`Utyqi1nCW>4#EKy@#@A6q#&iM-ux#}MPog!EBL1PH;#S7e{qy{U%7A0=+"
    b"MlW&IUD)izQMJ6Z+pOy;oDIkH9R%+#%G1`3IVD%huCL^8b%EP)xCk42KICkf;q7M~WbgYTg!Yvp>dx&;%PqQE{Vua7c+7UTjFI"
    b"CD}ir%noB5MYVmU7+#a|a+LbYxkOE47W@#|Uh`gL}=Hzr=zhm@M|0qRWY!!N(SVFH#|KpgllAj%ntPA~#OE2vRQ(xEX`4WNjJy"
    b"L@j8JxX0N8*3#W6!>ef4)JC!JjtQz;)A5ZwhU`GEn9>naMYCb$*RW5yZ<25%lPTWi`Ln;56!X+&i%88Tv8N0*Ac8BsjZJ(&(o%"
    b"xv(|iF9IeYdkmIWt!^$8B=Rk_~%X<3_1C^-YjgAx|V)VsR2^<0OCX2mB{#R$YfV-{-U006R1h{RFsxl_~U;D0rAbK8N3Dl1Xpt"
    b"`K`(_hpU<@_O;xYsS{7YBN41Db2dCdZXF3!+RqBu+kz8o%r$TySLF)nLx>jX#IM`vAm3)vY7dxY?d@(Pf!~mT9uRlJQl=(l58|"
    b"e7;(c1GM#xtKP^MlFq*MuJO*}RgoP<Jk(UgZZ4<9-rF3bisoKHv31=n2B61frvL_T@@`EQKXkP>&Vky1{bS=Uq5$VI(`IaYS5o"
    b"n4Q`2Hy#UPO7gcZcGWB9q9{$-0;ClblD;*689g_h??fhvh9QJbQvo#@i6<GD<7waWP3^;`0GS%N<*9x#VQFD~+>67&DXY8N9D;"
    b"oVGzXrac9@2xckA!*Xp;v|A2(!uNh)+W#_LuB5U^+A>?N#IknBUqRDMa7;SI0sbb3{27(4jvRQ&>EPvdS~oHV1oddPPV7aOpGg"
    b"w#m?hpBqGNY~kzhuy6lCu@Ku-@CN%NVoM(^x8&?}Oga)j6q?YTI*(+FBw>$a9MXQ;Dntkg*xtX-@ouXTEM{DCY3xzqGCD1XPV_"
    b"?WXXM)NWeSE7%W(p8Pq5C-~@Qu?KxmTX%Pw^7uutO89R|DDwc-&2mTAd>WrjjH_W2uB^tCgSxKPeIy3Wv+3cD!(+qSUZlr)0cn"
    b"t4mt4|#Z^k*cQ5GX`<}KqDXsaWeux6K_UAY^><_4}uC-TD<9`>DiHl1bHf>OB*V^jr7^&I!HQa3<NY1`XdVGvCyVR8hs*08nWv"
    b"^y5_|z86r#w~5c%$%mih+2P;CmDWqeI<;J<66wziD%z|0`v*M*V8rMQ#in(O&XSDz!Y_vxo;Hp)|sjHThK^lC=Ds^Qr?wTy5$A"
    b"&Gy6-5F;vaO5SHO336CiN0!iO6j8HEulFy-4Oo*AnL5^q)!ZoSpofnEH9?qdAZVMOWBNLmyFJ+Y_k#+L!ZtWu({GvfXKR{koq+"
    b"LvxLXSH(Uqb&K7t(6IA5lzuW3cWo!rD!6si=Ti;soCJJt^fQK%W7=|%&Ejd67&7<qo*2Hh^lt7niPv}w>%hX-Jm!sBn8h7HQQ)"
    b"@tcFhnB_VL<F~GL{B&)#*<)r60eUK!y4>N$=U^%-1ziew2~%XQo5z_mJA94v2HDu&0Rch52{>5ql(>K+s-v;dE$DZK&tdKdASB"
    b"q3k>|gGtl}?QDHHrnmVq6RQ9d%z<)T3%c7_N0_tl$V*Iz)GpBbN+dGj>MmpcJB3*EE)}OR=_K*k#IG;weX4+sDi&Lv-jSy^0E7"
    b"@-xzK8(bZ)j}n)^8~a8yOeEo7B*7529Z(p0AV}oq?sE+G%yZvlTa;bpN(U^=CTEI)&)7S(#V9LXixjWGLRY0Q0U^->K;%hF=EV"
    b"but~qx4783GHIcQ5^SE-1g4-sHj}+)GO+{@9nOi$Glhfr9IgA;6k8~`j@H;)`&HS%1bbzzEMHoXn93{KfZ<H~7J`_qvcw#h*+V"
    b"AH^SAZzIhi!XMol+z^j_?CGp0qnXI=3Nov952{UBgla$m!tbY_d~uqo!RH0;Ou+aKzm+-8V|6|SVeOMf2RD4D>G%d~H!NuTKsp"
    b"R{o>@C?hT$psP6p1Ak^Wqw7}jl*MK+Qk}rn^VBMPWb*K&tV!iyC!#rI8Gm`hz4y<!a7mG2+=kq{j>l2bw$IqDW&jjx8eQz8LMe"
    b"(RL%&r-X|mKr%cKNYp$_(KZ3VaHuuvjPWPVfW@NEc_5rfZ1jSy_6xl9ZNn|XPG>;(o6kR5OkKWzC#gs;Dz*U;V-RSBzLYyE<{x"
    b"kEkvyof4z`bbfe^&vTM>Z<2oKz-L%dfMtFDBE>jLJAnX4H&y@)EAIkhkNGgUCcAOQo4P#pCXu3|nqYzaAxTs}*50d12Q-UR^&l"
    b"A4LnHZnI2Z&yx9KZwfHuPDX%hrnB;6=-&`I85Z#t*8fDMch=o|h~Tm@Hr;@gP_fmziNj?p{2i4R?Covhf`nCy3d{7-Fnygz*he"
    b"g=!28^iJyahyg`w3Ns)S%jCDa`B0;RK~+%nZSZlS7br+iH^(vm_rt(Fhr{%=z8j!X9zzM&;`e$aGZ^V>lm{e6Kzxcq#LW6r>u@"
    b"0w@LF5W!yE9sXBdhm-}TU?8XBLp&ysg(-*AWN6Hlah|dU$Qu(-1}5-uv?&b2{i5X=JPkVNhyBY`&jMdBfO32OLR58TIEu%g;|i"
    b"5=>@*~$#%VEBGrhlH2B_I@Ql&&DmZVgF}$+PQxzP2!f)@M4CX+uGGNl)peZIx(DwOTV46$b;t$&+RR@4xOIb~30mHJ7wD}wZ=#"
    b"gd|CiYKBchH!neDw3@2$r|;J=u=Jb#&gYHSeQCOI6FRF_^l^8t8Z0%L0&hbL!3DBhDle{{Z}9*jb&Gs&_)u*mFJ7Yf*t>FtnOm"
    b"ut_U=8=p1z)c0Z_l29W@;m0?;CLfnZ%hhs~2<*FiqIbWcpi?Meh}|=$w_+zNOgmE2mKLzsc4rG>D|n|RI`y--34WV52%Tw{A)&"
    b"jx1hbf*79;L8ik$DWS>hvoFZmlmMnDZ(gMcbIxJPTioS=mWFHubq0^{GG2`@z@5x{F@tu5a;98a)JrYUsmQu1t&!9jeMWX(r@l"
    b"ayOJ3?3@NDE5x4H_=_E?#$Bj7Xi;dg7%B-hV4mSW@6z|=CjPhcJgV~<<pv7Rk|TKzJFIyc9b2;Lkon%j`$ZTk=OqkAO{!T?zV&"
    b"u`7yO|m=)dIfV@Lyxl1?-mf{i8QjPSt(7$pCXOkjWCX)QacxDZq=Dh&ypeqoMYuvsF@j>0r@i*_WHaw(*1~%f~k}L!VFiTMD^F"
    b"3;d-+VN3e-mCgS(d+Rb~Rr!k5s_kf#u81dP9`H`O!_@C1!uW__WfV?xUkxh?oH<NYPiE(tfCEv%v<6)fg?UB4RV+MW%9*azJ<="
    b"gohA&=FL^9Y@Mp+Q($%XcQ&XQY#Ms5flP)hjSXOV4%VZHI#t%8+}1etD)w^VEJZVD4+$#+>35>l9X>&lP5j$X<Rqmw`CSP|VII"
    b"D-rzB#RD{O!JZpa0P?wYsRr+N(lG3L!sf9%M&@`mo85}0v6`IdOYH%?fQGkEq}sbjxV<y1Q$Iu2Fq$?KXmA7|UMXH?clkW+CzK"
    b"Zyj=Oxavb;75g*RX)XOQSq`BByi{f{!3Z7ngl=4q+TH7V3zlFw1<}12#0pR92~wTOY9-tx_SR1tEvC(OS>)zobYy}I+%@ux?)G"
    b"Tc6T!m_!RR&5fgsi2dE^}P|PcEXzk}lb8L{lrJKRqZ=_H9vxV}(uns&4#2srr_3>tV_dHGb?q=SlM7~8;s3v(AyzaL<?97IC*x"
    b"RolHP94SW|H_PwAB~=KocTr%EmVZGUHK($#!=8x7HCFd>xpq1E_9_KH|9^Obto%*JSja#6*}xo^;b*`k#mCE_9*AmJ08VfH#dL"
    b"5;KWp(biUZ9-1qQN4;?EOo2aw7m|z$VtXS~U6OUK?9yj^my_~M8E_8dRw?FDs6{sBo($&K+;3v2{AgLC)Rc#jV=;{wT(z|KES?"
    b"kz)uJrvPFX|4H~d;KweR<TLK+nozCM#W0Kk5+Iokg7Se>EQ=LDX#ux)*Z<<DneA5j$oe1=tIFj{2CCb;oew-aM#8B_uM|5McBO"
    b"epy;GE`q}hSEkF{baA@pvb%7C&6H8^YyPpr^fv@^h*emNTon$SBQDUiRE|YWFpMG2HIm1{@n#VK!~<hi_1IaoA0BvF==wDoJi3"
    b"_tO^@biq`g*MC-3$P0F3vx>R{+ZSd2Nzuw|yHjbRn1JM=7u}|pLmd+`EVNw;l!ZOu?UQ8G&kKc}`HF%7rF^53oDAPZhPe*2&W?"
    b"Oas-(szP>N(|@+fHuG#Yy53O7b00>L}^lk@zM>JAnKgMo-2sn$iY1g{SGc?oOGr4_1WWvu7VB^t)PIW=V;yxs)cUO#GL0)6~40"
    b"ddWYt$M<HhkrlZGKg)eNNMcmH(r**wxu?V8-MODmBPp?1eis7{DIGe_P^UGu`b0uH00*JO#vO{4V}^L;^LpsCsK^~ZC*YYB$F!"
    b"2DYHNlx^d%H5Yya;lP^8)yu7&ksc?2{yp-54G*G=3bShWcJD;9)V7q4&+ABjxWQvC=FWrX^q-uZWAVeR*NCID1PkwDsES~AI%{"
    b"k2$AD8$MI`A6<G9C&*Kr}rf2HZH%_O}(;Mx|RrAta=~7mDPhDpI-<3${W;*!a8P*t%75dYueiImUG1if3!AdSvow+^z@VfSByx"
    b"5ynDLt*GKB-Ec4b7E|XeWbmiQCCtFd)#iV6yx^3a#$(1}qvb}|7MVrbcYT3TW-7#8FD`uv%;936iksU$OjglOu40;RR)q<nBEi"
    b"HUY|KYS*%M$0VpqP0k{>N{b;9KC>Tdcb7Yb%w}<>iHlN#p;=IALGCgW{$|D^WXOiS@C|5UUf&D71&LS`|7&-`eCoXWAJjG!uM!"
    b"JFYJ)p`iXIl6r-rJ{f{aG#Rax7w%yH^H%p6+!PK=V)yaLtm9&HxAJnxz48<qzbuRhO6aT5S)Ugqk=`stB$0x<v8^kjtE@<jNzd"
    b"dKFu8)K#h}9cl8UA;u!MX=2_FeF*4$I;{@2hL-;<m-y>GqZLg9L3>~O{HV-?%;hL{+=d9;aD4C0v8zP}I%FwK`TR?e9)Nu%i_t"
    b"05PGxwyrUt-wz2Wa37nS0U4aF-zWqtvEY>3n+ham%jh<PO@H-?lne8Cg^22I*yCsyBn7p;V3wu5J0i+<qv$Hmm|N`o_N-e%ey{"
    b"%EJcUzz}E<34~@d&F>doTSy`cy77FpQ>j~~F^TQ~-{2r2#GCmRphqrN!a(6%zEW=k;_G-|X&=eCQGNb-cC&{Khi-YlxX?h(k&3"
    b"mrF2{2MG1Ct2qb3{9P^Sq#gl%9P;a+Fa;??m&UZ4@KDYFwDD_O>8*bI}E8GB)$Sd-g*!VT#?SRx^Fk;yX0Y;#6-_jRLZHzbl*}"
    b"VSZ^C;19pQ*BQsLx@6+yy&dI3%fSg1F^(o#-~~OSU9D#l4qBPRkG{5lJD1{h{Af;wqns*}9226@WJcr`@#d1!F~_N$rZ8&-nUE"
    b"6vCA}xIHpiexdMEctAE0KtC(PAuO37M8A`Ok`nBzB!Yd*Ml{X-lQaG$evx^js0>ysII=DZ`FdFEk{G4A-*7d!CpMLI*X(|?mj+"
    b"SWKakFaT0L@oJJF<tZaV^XLs@YPK4GQiq?U(KCLz78466&1KoKttW?_uV)CWRF~fG%P$Ksw8T<5)uUVa+I^1h##5gQlJWPVTt)"
    b"+MV3E=jiDEP;}Kosjrd|B^iIZX85@5Ll0A094U%8zw7>p46adSO{UZfDN`$)>)Tk^jx>*%t17q(}E;^}3>Mw8k5p<P!4S6Xo%+"
    b"f^rkWKT(hAU~2@63QAwZAqkO;^)49m^hzFePgVhD(X1qU8LFCX9&7FDvb3xZ?Hp>e4^JU>73s^4>m$)2*dT%_1GQKT7mfqAjV{"
    b"k>O4W;X4Qwq1P}SI%6jq@^M25Zc#+_grT6@&{EP4bGh-|p7WGjj`8iRIjm2;)MxC`TKcd1;W^#OFwfMsXChZhpuJ%PWmX{xM6S"
    b"+pmTZ^Qn~L-X2`OE2N!0G4g6L56WT7G34{kP1vYUd?pig;?{LIp(pFig~|4xkUoiU$doZVgTR4L@yzXDuh5Ly4fQL$L>gm&<v`"
    b"_Rua+60v@d5_J02;SCpavg=ku{h&;S@2PB_`rYu!7@h*2qBHI-bczzB|{2kH@9Vq({X0|9SD+}ycmmyYhmAtnlhTkJG+%lng3!"
    b"VKWB01dg<M5Tq;VG!2I9!<FToHrt!KTFnBY|%b!{dtYRIuF|hByD;}Wi+kO78=N}HKx~X7MR-N=M+9d)yg}hmgiSkQ;-17*VSx"
    b"D9QNa>pmuZjA84S9oh{+>+f4`bgPdulG;J?DJsK4;M---%s_#L@JmPxaLWmQnb73y<Jb9ZhSe@0Ay<og|q=zelPl?dzUpK`+NH"
    b"Za03{+6D&P(ipyJIEXl0khc?+X6h^y#4P3If8N%T4PnkfYSx5}-Z|BEf+JZY-vdgV(%913M6&%BQOXwk(wrxx6ifNWe=P;XVid"
    b"G9>0>T80V*t4SXAOIm)`xy2yY3}Z2+{y-nYxY8_pWFf@0a=D;e=I3e-G)P%&CErCGt+pki+|PgBsnh4xe1sF+`aM7Az|-!O-3&"
    b"iu=Y(`c}fBHkl8LW>FtB`UQ)5<O!tHmeys^3m*oVqu>pEUt6oahPWnk<@4cT1iSr$gQ;hg-p5Wb>gVjBw5{DmtRXp>yEcjm!x4"
    b"^#3tQK3<8cY^@q#SGSNKY%AeIl(9oz2nxAqD%SUwo7AfQ>%~(s~4ScqBr2b2X)H&*wwHni~u79~lHnD@bN99>czl-uaw>@MQpV"
    b"-Z7T;0lRFtW5|^g+c7xZOxvI)tJmp6i4Vc38h@YSy~=JFNTs4KR}yvO}vUH<9MYBqdH*I?fRy@QUd|o^d6$p6gA)pi+}J5IR_q"
    b"z)!*cmeDLyTir^0bprC{O-CW^;t7|noKNE#gLaWX;!*16*6RL8Q)x0lkLKUo1|`f?z=UwjXJw9oM_DjX1F?j1wnKi-v&BdzPPE"
    b")zBrzk|UFeMISm0O2LhURdx8~_c&O$8D!<3*y2kYxo*0~t+Wm#eL*ZI?!kdJkuoC&tBX`Ai>`^q~jaxn;o@r@Dc9p|<c&7*>0p"
    b"P3PIIzMPLe03d%B<i~YwbXi6bJ|=xB_Oybg~MUz{U&hPB_sM<-ym5N4RMvaQwG&m9I)fzO%1;`wm|cyDX8_?Lz44Qj2DpjXfNT"
    b"U$JCH{za!1wdH@ZVC^LuSAlt%N{q{jf(aD06`Plqr(00IM)TdXBDKZ-<jDlf{l`(s#GE_XM(_DL|#|?3v<V6ho=1tw6c0Cjaga"
    b"NO8<`0LKJl9U@SFB_k*w(H<6L1!74i(OPJw_vwVqmuX?#<(95@~ys*+AFN7I}Wc>v(kY{qy8AJE){GH&W7_m}%{;o8W<fwmDN&"
    b"?&r`Cju7X@WKtjcx0nDM?Mrr9OrfqIN=Bi>gNEkc6GLi0B2v+kr=u`dKCf{bSObzQj0lsdP}lsu35*D2PTy(rD+W?2P-n{;lZ%"
    b"%_ilXOA*X@7+Q*~SRqXT8b9F%`-J6&y82+&zli^$)%kQ3W!1K85cd|^wVpda~@lSBqYY(tY8YSd-)EsrC;e3avtxglg!+V*meZ"
    b"Q{C0Z<e<;zE?-XWiuE^o|bi!8AA8)#2UDoIB=xPd9aC#IpoX&^=oGGb@D&M@H43}Mq01~L?}yeMw##Nc*Ce6$uA2wrs3#1;JS1"
    b"nR<cgjGe5BHm-r~GyONz*;<5oQ<I?8mjH958*@EqWx%q9+44(IhX7idbFzXpCX`^)CPoZV6TX8fHXI2yOKe@_V!H^w1O2IhY@X"
    b"C~+edFQsf5jZ25+8{wh(5H)XUhBtK}h}+iyCA5Y@*4kdul$*zKZCLUAhhTa&NtZSJPo)+O1*>u0!>w3VvF_?P?i!Qah2(xin!C"
    b"VAkS!QUf&A-*VyEG5lD#1TQb^fAgxR+(NV&TR5X=z=Ry9#n0zvo}kjw!0%D#*0j;0(w?^0JagAC!wJ4q-Mo;SKVV#{Tmp*#S6A"
    b"^dFNDz;6Rk#2f=wNv)8wQJd|v3~?<k4J?&Fb%`F`WvxU0?eR(FQ<;=62#i5NRdSJLfMW9eF*>hG)&FJSm3B~UIrGz*vZHKR@@X"
    b"Lk&@6ce*eaVEgdKuJ9KG5fSmw1!LBW#8NQ?n&Ix(3RzDQ8HCR4$Z9#lSrbl+O=nl+3f@&D@(|Tju*V0c;H!m@O9O?ui2y&yLeX"
    b"=@tPYe&A9KTbvp^O@A;XGOxm5?0HW>_X*c#GiAWBQCQGW;%9jc)$?JF1whiay1P1DEy7x&Ar8W54-tYChpp+*n1a5#Djq_$nGq"
    b"}ylTV!9w*~FNzMy|6hAV++LNPCnDOBcGB7&?h{8AC`3n)c`573g#Qi5pSh$N+$0|DlT**B5oAAR`3(4$@bE8es_asVmdrx!D-F"
    b"o<zt?9yYDux~V@FMb=Jv#3OCJG=If--Dy1E<1ZlqIeloBUUN<Lo{bT9X&)0ZNdUL&`=2JwI<AU=$_mkyIOzS0q15@DOEaxapR>"
    b"nAB#l9uw1$0>4P&mNdC((^N1<gn3Ier3q~ie4Fkq*j{Jx3^2306!jK`L@(7&FcHny%U(Q@l~Vq&L&Q@!=D$|u;$$SM}m`a!+<7"
    b"JOJvnm2x&&-e>wwi4gIdyQ*{ne`BNfNMy6^nKJ2a@SU*76AWo1~q8_Vp{gB<I#fM6Buv;P82Wuy+qJKwhMrzX0=P%l<4Uos)Wq"
    b"vEG->y$Naul@G{mPevcl1Rs?go(pAMWxM@v=w*p0tA)jI?z9;Ey5PeT<wsH3vETU>BHU_tq`O9T#7Yw$G&-QAGnb?dMOO3SU>2"
    b"wAV7{(+9jLn41k&wuSI(Kw8d(xAfiZrhf?-~j@MGskh#Z16~c12zo{r%fgD~!h-XpH-ab~(BwFs)dT;%Xmd`Nfdo2_lyG-ev1C"
    b"VP=VsM!de}(AX27fY3FLd!>w-7Cd(23#O2D0Z3zA2Rq;$3Xk6XtDnmWDVRp6jVCK3WLSIGWPam+N0bDQBth{R3PKE#&Dr?`<&&"
    b"kr(NbWQOCB};+=3|kt;lx`1$q44A|Cd8IXX+84!bvxsvKD1E3v>j%K-Q&^b%m{1t#$KDx8$GNL6A69R5sKlhr4JGE$cxjU3}=a"
    b"Cd0pzjt5ti7bY0rF|uNK>ZM>_!b-M0trm?ra)qcgyaN#wqTq{HS4WrFW<}SIP_M?@)8l+uQj>F>Ge~JZdIBT#==u+C(2=ICWi0"
    b"41}3v@uJU<Dn#%I8%l1I!0Ep^RDK(;EaS7M2AWsYf=Wo>17_C&%zu<=2JY^K=?^9&DUbfAiAmv9Xwa1T%^q!a9+=v2_I6di^!_"
    b"Qn$>loxBjBw%3s1eK5(lWW4NiwA_e<zQh9YYf@%~Y}=#(i{N|3*L|$4PKKwbf~;>y^D`7D+7k26F9uk+}Fy(f0-omr1-1(fT{0"
    b"Q12kz(*0lhxf0kG0Rh$%Y=Lgk<d|=Xd@O~Q`mzJBXLO;yE&~bSZP_5DC5pkeaQRNl7`GWu(}|EzBe@n0_I;pW9Qyv{-Y54<h5g"
    b"nWD>+hv^P_!-TV(*iKIcH2DXmRveESH1<Hnfw3-WEg`!CS(TddH%Whf8=W9W39Gm?hzG?Ro!)aoU4CL4c~<Oe!7LCbcYBpK-Ws"
    b"|Py6H0s}<CXeUIj99`-#8$#R59?7-OZ=dn))=w?oal);TEN4Ut)b*BdH&#JXR9s~)`=I38@m57;}zm;dF;-4VDKm%1b1t=s*g2"
    b"@6Tv`dp?<#4u>I*?nd^rnN#FC=K|Fcejh=waZO?P8P*-Jbatb{})3NJQC;KqX!|P7Pvz2GO{%6KT3>C0K{->sn4@`if@cxOR2{"
    b"NY@Y-+IwQULIH%fBwTmK?ZPHRzRl`et>9(}lJ92?)l#VQv7-S^hS#?q1ycRlY8Q+?5&inI72>SH5&+unaDC{NhWUXYhi=qNW?O"
    b"NfETTjh&{g&kh8Aw|V>?ZnuT$C5yauo_pDZRu`S(Ti?r@?%MTvX?!G)MkYCOp8}9`YIq`#=>SUTHcEe|38geD=_luu4N4F_dRY"
    b"#k*EM9h=};Xre$a4>IsiN~)7b5?VzN7U94(3OvR<-_8_tx}tK?A2%d9u<TJh2S8(?BzZ4R0SlKnu|XzjO&_T;)JnG22gbnR}1W"
    b"b+^8#d0eV;T(0p5*`e`83%x*Pw9-^%uQ@0F<B(xb*%BM(P;jI9BnvVaNLw)ok=N$gXa;1tU)!F_JhW!Dw^dUvg;m@l+3E;$Tzu"
    b"3yQF_Qy&V#MLe^9j?V9>B$#{l-)^!iOl6;DpkZzNg1T9%wpm@-G!prXtx+5%%r_;d)0w=3e^??M)r(%h$f{=>B3>E|~Mqvp^qM"
    b"ZK(M^Gs!<z!D=#v;sUDNB-ZbiQ$u@1g{+)GN{c%y{)HPyX@!9qzIQU-hNdskt$m(|TT7dUn5GNKs_L-rF5y?1kmp<w*M?VsO2A"
    b"=^Kd<qOu}zl7Vqj#jEDlz}#m^PkR)(mmV;IjMM5U!uKwW)on~FnVXu9nOyZMWv*n>J$Bv%s}eYqvUw-t6K;iV(u701_v^u5jV_"
    b"j}{O2-U&QdO=JlK;L@MDbjmKz`T+R=DdgnAywk_*hRjl=42{-kqiuBUFGtaHhz0%?Iw2qsnA4&M*NL<llbo+g_}=WO`_X9>~e1"
    b"h0)Q-86)oc9Oz5EH;Spjl+2Cf)i3pZEX%FDDmmZb12z7LIDvjN7NY$6{BmdkY8|Sxqx^QgDl(D301j<sAm<-8l!E$1IVX{bB~_"
    b"6>RA#A%VbgLaF)nX5RNz5!!zxp3MhEE{9(&FmJljTYuK7UN0hH#e8CCzy)+zy|Lmn*XWX}BQYw<c{;U1L+nILf*jjQ9Z1vFH%5"
    b"+th1DE_YhSxt$xx#}mhLo#Zvfnm*VRvw!;Q<+fvsUrq$kSgghI$3QIthd+F{NKenIn=R9W(x8TL9}Vb=Na}{W?Ye6Ef28b4Ji2"
    b"(gFr9FPzUl9blatE{T^Bm#60?Z2zAA%lfP`liF3sUQDCa5JmX+6WN-O#@`;#6|(wC*z*;!&fG@U4?FN3&g7r!+igsy8kAwF$ta"
    b"xV>_w4PW~Z(KI@&Uj3%ywr<9#(%ec5%z+WOdWq|A#-6Y*TJrzKnv0}7O()X*EfCBytv;;yADuT|JGg>duYKE0)UBsP)Ku9Klo{"
    b"mXJ7tOa5q5slhg&ghb~6UJcA++(t3mY!q?_1ZzU#9O`PY|ve4M@rBm(K11ef2qjo`n1(^CvAau*HStdN0tfrG5WQ?$jqn#%TBl"
    b"yQ<8yVrvSTC?6MGjy~uM+mQm5<J5hw7BIP<!xW2ozC~9g0=0Y1RHos4c7mzPGU?=}ztcWYP-#$Way*rH^(*~F2__&o@ix*dBTa"
    b"pFl)RVe!Rz?z**DHBJ5&^iYy;}LVrvPP!GfBwBxD8+^><adF%hYaQ=jxMO$Eia7zNw>bdOpgwH)GFkZpbNk)Z_v&Gf9X+JSXZn"
    b"h7FlS1L-T0D}8Cd<Wo2eZ{v?M$58osCVE@K1ijZeT8FJxnGQ#vl_j)674BY}Gum5s;4-iTkH*cD_Q=I#kTV8P|LIRNt2aoy_>;"
    b"~8c*y{~2}eww4elGUh_qr$(}Tqy%hBkPaDY@iC+rm!njQX1(pbRCYt5DhG1G9>*BbUjA7L!Wf0ZHZA8`<wvQIHncKUk9v|acJD"
    b"&OL6W`5~4-=qXQrnYy~r`uO;&$E`rXuPV%5hs6@1&C(mUQx^0i-pQnYueSal>*I3Y+WZ8dCNFug{<0PS$Gn|E7FQRH4ncgaB{f"
    b"<58Lv*VXaZFjY{@%WuM~5E#I8+?L`6J0ugL~vW(U{hCq7&k-Z=(3FyA3@7JIOG5&Z;WznmVF6<>)8rOM=qET~}UhgD>>s)Sp1q"
    b"G*%;>k&ge$rFd-@7{*@Av@L9bz_)3Fn<WN=sBrQqr6Bs|;J7HXfX2vXX+EaBlr~D-lCP&oIY&Ljq)%T6*Q3x^F4{V(pOh)P+$Q"
    b"M-)o$*5*|h)niI;=<h=&VkD^h{)YIyKi>afQ>AK^sdp0ZKQ0+wH=aft3mxM9!+3KGZy}Lyo8V1**~-pZgX|-7^~B;R$boMCK2q"
    b"H7h-psvuE#LAWzWqQKL}dY=Q)50(<h#&VaYt0C&YWq?(?ssS778jJor>d(@umMf_O_H!mjb^P)heA@#?_#6IE&e4Hfp~oG>B>3"
    b"?6>DacRkt!0#<b`5OwKxw2oKe_;1};Q0F##7v1dJ*EDpszC+7`cN<zr42m{)k%rkOiK5eeT^Qdl&|+HPaU@5?0Sq{Xy=Ngb*DF"
    b"4OIB<7`Ta}wdFcqsPcKmKEW6<h91ysc{P%7$;>2FxmN||J0lJzIV~#}rZ&8MpJ|y5U>q-i1^XJzHHJMW*5OY`zuCoqjA53>Qqb"
    b"C!f^XZrTs_GXB#_wXk!FlbuDWdENBAMTuQD+5jR_^hSMi)8LFPI)f8CrE)hl+4$T9hr*c$<U{m`@S7XU5K0-VVot>3D__b3dis"
    b"6$In5BkOt!XU<jXGUbU$Mhy~k)_-olEGN#k2$d$5fcw{9!XT<PIaWq#{pHg9QDOI(yC0%%zt<Pwqk+S4irM}j$zXnDDeQ-bnGv"
    b"_d=Ym|wb!?0M;A>meJ5i4IoN%bkyrSVKiqZyw9DrH;ErWBvva>oDs&x~mJyDss+I#iZvDfmA-h);>uQBSC@)e3$1wn~$gF=_7D"
    b"s7u&{cUAw^Rjn)Fh?MvYBTTm4+2BBc%^^8e-<Dduo~O6yV_FA!h6^~#PKCCb>tfy-g8E-MUxREA%%p-EC1IEQU|Y2IgkIkMZCG"
    b"AggtrpJb_-4uk{Cd+(Wm|WKU02WpkBQEgf-tlT00qmWx5@`U^^}lT>c{5-l`MWA1@BZJtQ;uiR%>PO-0+WRoiAG>*p;*vSWj+D"
    b"IC9ghhZ>D_-`A-9?QOVH9$oYcC`oLZRQ4^y$pn!M9`MlQt&FmD&c+B~`V&^#2^g<GXsrZ|}(ifK1L}fPVn5dzn_0XQmV$NjDQY"
    b";NCvehMqe6*CNfzWe?c>6diOI>Om3a`?vgwUC2VWP@D^+adV)Dt#MlE$BNsG`{FgI7_507YOt4q3X#^-1$O0EMdr`vN@c|dN^4"
    b"nNIR5E2^xoJzV4(+Okg)D|18f78+)hV$8#S%n`QCRz{Gc{cQ^K?Zt!<-je<*H`k%Oy$a-iwqhBb$l?>NuNp0GZz%SkMP3B84k="
    b"8Kg3c2`Q4Vz-caU$$uOg+bfSw9@uc3qmJ;)S)?PAc)slN=b;$yKLX6T51grOOe$v;cC1QZ!N$5;+HV~<0^S#DTKyncnM81exz|"
    b"r0XdYSBpt<^{|KUTM-_VN0LjeNp!PNPnI>{>g!pHvYQM9Y{YRX+1c~A92AHsnqm_{1P-q<1!aDNi-t%*UPt>UzrLPLE;J^oBx7"
    b"HBM)5+@d4!lv<M+vAYQnVUv`2N>eJvc}8QVyt#>t2yl{_vi;^DPLPsgZXu0Fl3q^cB6KZYgRp(KxI236V}Jfw&227F7tZB$U@n"
    b"Plqog4avJuE-#MFnsxB<G8PtR|KZ>^q>6c9KSN7(mZShk(802_=L-I{&Hh;Bz%o|&=3G8jUj-P7CZwtcZZx|QUDH%yT4nno-ZS"
    b"ymJym6%H;c-RfX%fjLliB0`<|tyh6s@6I%eGWU?m?gd)?Cv9I9Ulo-Ko86_{8sooo#$3XuB&oAFDlDq`v_;(2HhIy>&PX9kU~Q"
    b"dPPsyO@oC&9Nnt`V|bNk$G>dClS3KKIXFXE=q*V)A?V3rvy!+*igEA13NH-d&Yer@`XCc@X2SZd??*dz&MrO8(i-@ChrQ>P=!r"
    b"<b#jV<)+J`58dm0{lhX0+gG_O(rDeQFfVeu3mo)KHI^V{!((V4z8MZqjdOpB~Z<!A--}Y&<m(ul}sGqf<lEg7?1M7Mn?31Mj_0"
    b"Ed<9)>(7uW=H~ccZVPJh8^rKENRDs#B;q!_+5KPAygjP1;$<@>Pu35}MwCSg4PoeB@X#*gg8`Hu=kvOJTxKMEwm}`UY6pGWPCH"
    b"v+n>cMPz*owgy{~L}$q<H|^w-_;F<PXNg@gMs*SsIIrtp-X69s&Wk$^<=^aIjLwyk;$LY)6~&i4zCAj)z>YfW(qX*tM+u3}*5n"
    b"P`I_Zd4>aIgL@{0j$4}8U74-bVCAa3><9*3F2Jp|{A3pf11&03AE<ZD<*b*Qk<;_`4#XyyCsA<myPOkOXeEIda13FU*%^-W`@;"
    b"n0P_@cQhjxu3eDw9dYjr}Q9_oKs`8mo(j99R%tLyfrI;XBk+{6U*N|En$)cmFb`<ARhp8-Cc^4oBl1Pv!wbrnSS}=st-@A%I*4"
    b"lWCrfDcWdFWo;e?Y74)ewx4ew9dMov4hwZMXrxU?R^7;LrvWD;8QLfb`s4@=K5mvsK&@Dgf9^%8c{2n0}?77vj`lr}D=)gpr)P"
    b"MymeSf_5j6K#C;(cpvdNet|v2T30i=h>>jSv4R8HY|;(o5MXQi(X#zklkC`u$$p)V6o=^*}YMO-36&{@(S{Rzz)>?HKhgIVgBC"
    b"{rqY@J4GaB`{?~DeZ1MCcilB*s7K}jj2!G}jZ9|(CvwczzqK`8mIbLM2(5tJnv(k;E)JWI#g<kd<m{|IzSHk-(@R|0seefv)=6"
    b"ZaP)w5!TeB*xfH5Sz_JJ)Pyg&vb-y16*TAzQu0%^g-iBI0K6EJ>Zr7|%|pr5c*f6T>R4#4K*k*Hwiv^=$!B7P?X?_?a+@@2ZT`"
    b"8%=~cE&`;K4*D@w^$tg#+`iN>)N6my~YrM-m|S#?b=B*XX29L<<J94bZ5tRvp8wYrTDgj?@LmBCq!bPxxUmPsf7Fu+7&af0VL1"
    b"IRrqNk!DKE~<`lXsjiGZoR1w#>^_hXw-X<r}ZO$NdOk@-)OPQ`$$yJt;^+)G8IbEbyeMh4M7Cz2#`(awWWBi1+;QUC1s$f)XAw"
    b"t%XD4Hs|F4zj*Qs?yGMauz^_4ruAZhzCwaLg;3n&XPG5%PpnAoYRF8<X^xeSI<B8pM|iqwoYnO4VyoeMM-7>s!)uiUB=ne4ZKL"
    b"3Fd9(d<;YCvRVAT6bg17!8`Q3+pObZPPL6wbO7WSkbHNwj}pAF!g{_18|L!s3+Z|rS?|Y?EzS7vBA49_JWg;qWF(fkn{(&vp(b"
    b"`u`OH`|tl4O}G-^vqH+n$BMng!smrp@sYw@pZ7vmbumP!_I^_mFABG?TCL;S+p38pP9crqH0PcFtNf*NiVu{ZsolFoFrw_X!#b"
    b"Rk^Xo|!UW4%q^}5v0FcS1*TM5z!*-MlA!+Dkmvc&pyN!!LYBSo1nuUcjmbz5H}61s{U&K8z?eS@t(dL{6uY|DE~@Y92K-hAOAh"
    b"(_;};jfQQKw=u(YD4?l<lRB^anlYtcmy0I_J%M9;mN^^Y2OMysj*(LwuP0-JLo89kwSARxAPe^ee1G)5dW#y$Fc$6Z)n}>Gu6q"
    b"T3<Zf#>+akRm|q~26h?n`aPZ+{9XLdR9q`k-5bP(!Y{dw#<y<=eAYcme>GNS;A|BgE~1GTrMbM}e|fb)!{0DbdmI+mCKpo3w+m"
    b"dBkVZ<bM6a>mWVLCFr@nw`!mxzq{?iwhj9vXtEiK#ZCrMweO6g|3zXelyC;T&C#0>JlL;i*o1scKbB+?0dBH1Tb7Ce1$49Ke<o"
    b"{eUcJDl&<$iW=096Ht$@5nt%+y&4BKfA`AcJ%8h|{{Gd%?wSw;9BlY`|?y$Wzr0H#OE&^BzIHGw1Yph?wY_ywPS98qwZ*1>q&9"
    b"qc)jECH@wyvQr$0&b+skbU6Tw~`P#=x*LnD)JR5L{UTMz#;Sf7xPf~RQTDaC=Ko=+W=BWSNWaWua1P(HZ$ZFo!)fyj#r-6LKXA"
    b"4^sMTMF;2)O6RSM_TTCepGBXyFr8e0o*D10VFHi?Fe9*t~>%W4ub%KP18Ch+2_CY5Ml+${-5C(qMS^;v<E3jl*CmJMg@DqKjDt"
    b"V}#EF!;QdK(vC+gy-kV=|sXxuCsg8HAgQ0$x3nG~Dnrhx;`n4Z{rEDNX%aSg$g+Q^OOxl^1aK_N*Zy&rI&8{xSX&_t<wM<(boB"
    b"?(KPX44XYc<lLjJ#)N|f)-EHwVp>qxBK4K_fW`=s%5?q^|H8q8MFTe^a|GOG!^D4!4mz4du(LaGv}r{kUS`Z;*!E*`a*GjgYnr"
    b"PM2gx7x#B457(H7Irq<vDF#ivU3Er@c@fPYz`7k-c;)f5u^OdIr@u%;K-=~oV-(=qAHH9?M~#Q{3~C6GYrRe;mzzybh3{~0OW>"
    b"-{%20@ow98<`g}-#fh-*%~5H$eOb=gx}?9h}J|jYHC2Uy^`ks!#&vmwsEj&^tT-`91tA;>SmidpSQN&NkUF~m*KUQxpZ=Y{YZB"
    b"VavOL#S;IgShyxX3ieYtsWdOCzpm^ExSr`|T<!Mc2H)1f3Re6<CaL&`1Ck8x}m-)NV%7oPiB*tEY8f`6qx~I?Zj02R%@3zTuBj"
    b"&u|R6i66D*q5ke0Eu_7CU`=!e7vPzQv=!JR{o3m&O3J2=uH^%EDhfgYu3iQrRyL<Kt_&r_J0A6D7A~<UeRjG*(3qQgx&k^F?f0"
    b"OXRnkD6r$q9JO?y-cjx?U>i)1(r!5|)-&WL1@4gzsgWRW{`Ym^wCy}yTRvBi#;E3&95&9+Usix-wH${>@Ac$Q3z}{v^NuqSKT0"
    b"@D8XO>F_vejEqusKuO%3n^qZ1iM1D+2hJB8IbIs03xU8B+f(pu(NVwpWHT#s2lmA2#19k9@z3c`RmGr7<ux8hfH+@0_xjWhbtj"
    b"e7^9fP9De*`C$rrjKPY8ni?>>Tk|uiftr^z6)2$v`TH2#n5j{K>57|yzS0~{(9?GtCYvQvzaGY0e1>xpm*l}y_3bVWfG+s&6WO"
    b"4aKJDHomN<rYdN)A42!=Xx%@`v*6CQC1?%AM*rLd9kj84)%xM19I@eb1w=K3&4v`+C4NIK$P70rw{}a(BRiQUm7VlEJHxTJDY="
    b"|;-i|><7dzFR!v{x`cT_<@;p?T*YPi&tJ+~@^n=CVm;^JTvFU1B^Y`BgG1t|$mRDQ0iKJs>f&szyLd>-}zQD_9TIe<HZm(Ql!w"
    b"t-7Z+8NkaO3$c*6Ka_oh_M>U|lCv`Zw43beOIV0*umO9>)KHZ#CLStHiwofv#{e^KV$CN&yt<MX&=N<rI^%yKwZ6mr@4D<pY-g"
    b"cAykqO^;$neOmOlwWT%b>5JTqTX15d<1lWEsa>+>Usm0V*Yc%|Ag!2##mF<~3=<MP^yzq%%}o7kl#xFQQIBP!vNAfLaC478Lib"
    b"N;L7sTTX}P*)Ua#o<+)x}98ds8E(l&B>*rFOjxaw3&Wb=z_VCk_`g|kw~LKC5_hw-4iU&QEiv1*LBrz7&gD7QGXQ~F2AVr)K?t"
    b"@hEGQOXIa7=NW?r_!Zw?09Yy{NyZJZZRxn;(Li-z+*2MP~a+8^JEupY*++U%1CW`6ImTt(CA(V|@f3u^5-@lSS_tfn{^vL#}44"
    b"h}iJ`rMfG*(7mdFS7Ac&CO?g*`n^f(_$Zw!rg{72u4XqqsLXFhXs3MAiO=z-r0El;sq<2ak!?xl*_9Ni3Bo3JF)^_dPca5|OSg"
    b"Q)MmA-M}QI_6L#Pn%%1qLL-qO)QqO3<iQc?9UKE!3E)o|IcryCkfN7LWSc;Yf4C@Dv=GJ{nnsl*gW|e`d?Fdr7XLCZ+6e#Th^-"
    b"-@uKzs0qS0pYU|Py@3kUEJ>ag<H5~ch!Dz0f(^0;O8WlS#QKwFO2p7+flO)19`C)c;N$v%>e!ZxozQm$|D`#p;ftswD(-BVUC3"
    b"H(?jYOwU{NkbN~;U+kbbnzsS3X`43HB-(TQ#rw|bB1Mt59F>=*)t-{C(WM#;-Dn?l`o*fzw?h4Z#oz8WTNNuECvlA<elQ}>71O"
    b"eb!$!_KcG<+6hWDIdK`DtJJUX!!N+ec2=ZM+n42{yKrr!Zv5sO&-52^gXb6vfD+j84gJv7?V;_ai1S;&uSSC}JuXh{dGiAGQvG"
    b"094YgN=2cZUk0Bnb3gUwF1HeD2guOXTk*)d-<G^`N)bs+Ing>$c^He^(wIsTPf1+f6_W{02|(7Jt_3gw_|#$Xd>@`1^r48iaoE"
    b"9T^HynSt)9S#u8;!ERT&j5>g4Q_FJfW3#rO<)9IHNA&ys2VeHv{Ms%8+Tk)bF`4tz=H)xW|0+7{po|n@BSC*0V)+^jZ4$(;4UL"
    b"xip5cgX^I)9fb%IctJIr<&9MTm;KP;y?Nrhq1R?=xKT-T4nu7pH;h&PCS%Qj}k=m1nYDdYqOKZUexT@F~AF{W~T2WyDryiAU7x"
    b"&+FHW~<5nCGFYBSch+ca*H}B0UF@T$T)w>nsF|nPK7qninl1f=a1pk!%oflOz1d}{x&~e=uAwR=0*n6pxB2%DYS%b>k~Sxq4|9"
    b">dUKGV9yCHB1oYPDqe}*f31%?s;92v?^s+x?q&*|XNuxdMB-APm*V%OgA=!d<?UGLg-kf99S8FPJ3ApI}&wzWjl7%%FKb$)<rt"
    b"e1j5v44KR2`X583>A(0L#H4q+R}#nE4%U1YYH=sU1DiCDnWv16lc7F9`kYIV<9g<;$(%0wHR3#5${Ghj>2P`4KXJH5kPY75004"
    b"ijdf^39q1#;=FF?j)-9U5{G#S>=HJIeQvP0Pv}jTp+nX`^kWa*-dqsQ%{K^39>D#V!0jw;Nmpma17o7cGat}2lU6!L(M}k6wg?"
    b"%8w(&>Bf@g*&&8-V*4A?mxj=}~pZXmky_kf?N_m?Xn9x2!rA6a0z-=nNMsIxl?@?Jw%oX3wd4$S0%j8|?Dq-X3V-6a35J>Zq5!"
    b"iC^_g7g4?kjuSo8wZ4c*IE^M$JHs6*9S_zR9I8Ey@X9=$dfS^c}72^GCtM@bt7hzAC5HD0>>q=_Dp+U*ChTWQu25mrOS`2PlXq"
    b"5m@@*7F^rDETe8D*x&*dIwMEw8>nZ3aJt-Fjqci1bnAfWXz}(w$al()VQnwBcw!8N>98K~}8Vt@F#N<;aZ;U1RY|Tj{w8<!T>&"
    b"bQh8N6CeNUyb-AR|w~U|4jA!SiBNaw3Q<eR|-H=Q*fQz-kVX%^-9y%+7ip#XB8}o%MH^?jshbP)nwx3u2q??g&L)bI}mEyeT9D"
    b"b^Mryq!>QUTTHmfo*Q30je8Xh#g8?epZtqJ*J{sbxL4T#+gL~at8JLi5S0#28yL>gbI%#rw@nQ#x2l(iVwa6XQ{fnWuaGH?PYR"
    b"@6lawLeio$tI`yO=F<~&$tB=Y3{w`R_$YGu2QIjo5_`7r@xjTx*<PC0uEJ%E8QYv0R{=FE3|RX&=#7@F-Vb`5XF3v_kvTaE|5A"
    b"jUqT)#}2i>9k5z>tDel9~<|-M7yW!wW0G0*V>nr!baf3Ir&leC&ic0)}_Iht94gkD3wgM&#8Q^n+l>nGOly-9L*hLIq`E*EZVG"
    b"@t_h6m#%X?IpZ^@0=_Vr8(1L7mpfGe(ZksE>omioO;f9VsiZXtgHPe9Z=S^B%LOou&)iDpxpIDcc|4Atx4%~rsjqvK=M9bKCwR"
    b"c3O;E&jwld8h*o(4;|I4LAs*F?P+2sea<@AK9pUT2{+ef5aiqH1D{q^(y&YKEUYQA&;_BGk?c+n%25thr)y1Yz3FEA>1V-&J&;"
    b"N$3^_fZ=W@oK`wOIY#DL(n=X3!4y#<9>4Te#5R-%6&6T)mQiRq;42hui`2Y$dZh7BSxCkoXS#Y43HpNz()#Dq3vsp_;{iI0)1="
    b"*ZFs?<I)$q|K+PCjo!^1oY;^vn^Xv;l8K#j6O=b)l{Gt2HPCeJ<ujy8@@sdudJ!)z;CPw~S*kA)I^t|(T8wCqGmqbH+BBp^AlW"
    b"<u}Y9=7MYq$;Hl{;;w+f_RII?*L;-YDU7zEkAzfqm~P~jMn014Az&hD!~#J*%}*$!aY#DzM4EKG#4ZNrXG2s^rQQ1b@P{p@2XR"
    b"B&oMJ@vln#;nvs6T<<DS?gt$xtKGvZnb<04PN1_S_XxD&rN;ycoSQarM85+rTjK3t{%G1q2NV-c;_jq3gfZX+zt|>K*$xeQNr3"
    b"7h#BcyBIq3DW^SW2<lj5Vty0p47YN2?iK<M+8HSU5H7!o{*HQr%XTDp;Hx-)U{#>@`}AtZgs%-lO#JVB%Z9@f81-ipFPcF@=O8"
    b"0Zb^lZlQ2S=a~%z9n965<==nah$kcs7>GmQ=sZ~W6jL;3Zh*$m@6#EKDUlz5g&l^*rD`8TEbXigNSITso!+xgWv-LrPhVK`cS$"
    b"#Qg}e)pVdAO)17k^7YD+mKN(wNV)on%(Z=RJlu|D-9iP=aql%ecj+hk=Mf4&I~g1smIHb`#qtVO()kTg(OUS($NMy`QP4Bk~j+"
    b"_hWeCQ1_!ZyOlh^Ex-XqUk;-2|;f74brhStVIPh8_jlPzIe1vT4Kh%@6cU~(Gprsb+FVr(POFeYf!FjmeQ!^3{q>c$W0)gQ~(_"
    b"nj!<}k$q(W}v;m|yDrNXdh|(<D1T1E~HJq@cxCHBO-~pAsPM}?;4_)~tg1Mk+2n|ySd1+2YDr9#95#0DDJlqcFeIn|PnY6xQ5#"
    b"63Tg(3}2FPRW5>&#W~23O*#0oFdQc}`9fa?E6^QPFuT3n^p$*>P(xaN68CTcXVE0~j)S(--bd!7o2XM2?@`IuOeuR%gJrl=r(`"
    b"kQIbk^2kwZd1I_ASlZkvRQ-is0v~*<;a>{Xy}f`eF=LA-_oX3}B7eEFV?Cu<dY7-lDO5uy*yx5^P-Btb*-K;ukW?q)A#u1btis"
    b"^Y?&a@fE?UXxAPwzeP<&!{aM<3dr7JKz=8wc(GYa^(Xz9xXqT|v#e@_T?sbb%`diP-66>*Aei8b6mZ-O{_bAFAt5xhZA$~kHvY"
    b"MI!It`u54`dVcNoYq6xTLt$ovt54j#aWkQy{z}yV0fW2j$Gku$^@&}Q@t!?Y*`@8`;m0>?y;O-t>CW|`8>mcrGf>LaOvv^B0cN"
    b"hSptK4Ety^9C=vJ&OZaksvApsk&yHUT+smlA<^C&}qPmZa(jgy#(*m3P_xm%H+r#>O!{FwD;dIg3eLwq82brEbk36F*<vx*rlk"
    b"KPI69euTM|*+ndsdip+J4W9&8nsb?!|bOSARs)-UbcNcX)I>pL;qv<w}DGQ&s^PMZ2$tId{{&EL^*{LKH-TOB)ZKAP(V+T6dWN"
    b"IGqhV&e30gk39L#Z^b_+MEc@?;Fc}r?XDYyKr{(lVjr0M)Kl!rrE|`A0uM_9q&@2G0(^f_`)N_0!dU=YH31wzYtx{sv22jym^F"
    b"(^O2VpHWUh>3Z_8~+=7Hb|nFVfR1B;9Aukj?(aQcu%E~pHzq$)(Gwjz&`nqqTnzug*R_&($mUqhA7>Rm#9Jr?zvNvdKEKm}CU?"
    b"M6u^VOX8e+Ll30T^!)6DR1w}27?C45?4)jm(kiC=ID@^X$M>a+u8P{fC{UT|4GwKY`-UBze`;7)4pswZv!AxSwCeO6)nA0ANOc"
    b"{ITup#DKl|q1JPR9RZR+kR6EDTKFn(jD!q~!!IdiVNqx9l5$w{{2@zIqq@LibhI}7JDO!^_f~}aQb-YYmlW)LU^~`$~q<+rN>J"
    b"Z<+ftqdmgt<PXOB*BWEAGkDY+|S%Fbo2u-Uje>64^Wkh9q$QLU#=wABcnj-Ba(NEBOVb5V&-f;)c0~L18Zd$p(C9iK*1XZD*UH"
    b"?_p@Frnw+VAc563;_6x<nRyj(M)+da^_|8jQ34muk(!m47ZXv+>2#$JQZ{s#iIzE{#~ve%6MCyKI>K#uvA3}wnJ6x{u}g@nDfO"
    b"*_O3hpnT&&}<@v-w=L*1Lhhdr@UGG?RnlLI8iG8uOVi4M%f{0f9g^f;{;{i6&MO`Kq0x9<K|xhbP{nl0pwohb(XFoG}}mU#_yT"
    b"tf-63W+2{p?{|f!)xKa*?>`hC^+&ByFJ~?*_e1jCvB6>ng-))JM%>M@w2|5rOb>BB6EMOS%(N6>KmYVpZ4h1rNm}eOP=Fr44%^"
    b"tt`9Ze;%mz~Z<15S7e}h&X6ri+`!Rr>@)2rr1su%ilP*v7!xOJy;Lh5c@&fNh#AeoAC+FVyX~jp(R3aHRU2*nL7Oe$g6*g^*9S"
    b"_wgCkRuaQx)Abeaphu({yra!Xd483-M*f0{7ts7VnUp+P><s&GXwUfz~4ZzR%OZ&Bst*eXm*hxse=~LLHxOW|yIA*O*t&b&<)R"
    b"(b?~Ap>mb>v;g^kxpQgR)^M*WaG4CYZfT-r&2!7@R(OVcp({Er+Aw>Xj!7%S(PA_+9MO!>q-Zp)zQ3~$D9|&_OOdcN9Mq8!%y`"
    b"RX-cFno3aQxlvDQ<7z((14yYP7UjV8&aU5)m)px&bhzvJ(xG%UwU$!qBDMT3ySz#+15J@#mlELOezGbUg!xZUTS&cL(>H8BrpE"
    b"Ry0$2RdmDyk%>7iqU-KW)Si_L24jNy)4x`n4mB0PBxS~RpgPyE3?xGp;X&YXZJ+51<_jb0gE-#f8v|U(abQvqykx<lBtT`vn+n"
    b"p85P1<>QuG*9G>%noGecO^AvVPN)*l*rj4`F!v=DZrf{#zM||DoVvMPIa_pY+FG&?h2DU*QfhgSi8OuAnGS@5tQ8J>ln5a-qk>"
    b"}Q;_a2c9CBJL%ooa1&zlVZ3=AHWbjaBER+{b5>!tar8a?WHGt$s<gYkJjW|7ivPHiAFn)1R3Hu^2K&CCXw#VAb@uv|H%@B3!q^"
    b"PQD-e)NJi;h|cHZA9aK-3Y70zD&mMThA{F+<tU!RnYRpNZCAG#=L&Z~x|s<NCVv*SJ54eRfi2~84v^BMSNBI+9)QPJ4hV-<y+p"
    b"K$<6u$Cdw!NR*aFc;-Exg`0O#Be=O|^GYIjehN*Q-!WLt`oRNA{YkGzT`l&Do}L;rHt`Dj*^nav^@Ur^teM%?Rr$8Cwyj|}fMP"
    b"63og2%C`W_Ay0M81QNkia7{VYqqmw{!4!H-N_C^u$jDl@bgbJPP^!624}kh#_qu6-|bU$sqFy?-spH7=*K>Ah6&eohEgrO@sHq"
    b"YpAuAYFVwt9XJa=?lVvc`vcyE43i==o`WY<*adwo|C1m+>$;NAB*T=p;<K`B|-6GFy=P~hoiiSLL`X2eVVPy=;b89cvzt&MfMN"
    b")+J*ld4PgNa(SL{mFCO(r2O7pUFE9y=m+5<gMW1%rse5;J8{ehH7*A{2;88@;kq%+QHK*>Z|X<~vpCuVA6v+D2e*x$kH{IM_<~"
    b"Z9Tq>6Iri$|59VwY`Z9zvdpc#3~Y=i%2Y?N3=h-f^vV$MW(Zt@WM8FT4pSFWSI51UcW#;_j<|?~ZS>idQN;L-b*~n{8~9=?eTQ"
    b"kIglA4!eut-xG;TChIwdpB#h4crzzam;Qhi{w#}M7TiZ0peND9MaXYeCkW{<VsdJE~4Tf<kS10K^)_G#wOy`}lF$NRn0{iE|-S"
    b"j9YVt1wY*`))|O^$)DE1Wh0^;OxozMFhs~C;oiej#}Lk19-$*l>XaFLwS=J9=`$_?TaPEcD5SiiB4^?Ojo4`eMa}=Mso#7)zf9"
    b"-ff~hH-r6Y8q3jb$B2l1Fnr$K~z9Ow5dw{)}L>FgZ>>{ui_CZ}<XywY1xp1kvh@GR^%h1dpZkC)FTk(3o0t=Y|l$=HyoNab;<7"
    b";41J2K;<zoFUe6~fDt?{cQ;n6!*NA_C4-{)1vjjcz@w^Cl8-V*Vl0$Vltffv_lNh=h-faO+=$-j%G!#-TdW3NG72lDBkp^+UW_"
    b"myLZdTElz3dGqA$$Hdf2jQ1r{V$ABVFr1$grL&0f(^$ANu~H;a4YvQwCt(!xleb~;`&KZ+A=XS|Yd2Ma^gU~&CRNA0K>76=rTs"
    b"8?-U8Cj+>s7sTmfHsHEWT>1Y~!ttOCHcnIz8zpJ(xi2}SUg5xhNQiyCVfE|TBX%n^aNRFA0OYXNE9=Ll9`nc_g8A0upYAWVeJ4"
    b"Q%RQNuJPrlB%*DmrptOcI4N#6lK>pLHW7?eD7?<z*cLzERQVP+qwUZH@-L2#NXgyEk)L8P?4n-6{2?*Za}HK7c$r=0KR46{EL)"
    b"uj(fG^nI1}>Y=xxnF0qEn3NMv9Qw?uMwGDm_$d#mjdY8-*3DrX-+Fa1XoP$2h<40M5t<bCSmJag{1HjM=lDug6;)(J~I??jerM"
    b"M&4rv~5i6utL=G}pg&25;s&yi`LLc+lx@?hljQ?+|u)*@U|&u?Dxlu~3<REO{PE^#aA*>>s~_7Hm>AL`vnvU!8I@SZL0@yfyZF"
    b"BN*P0p=hm1POML_$w9%$3}s@q<}EM7CyG>AKxl&oU~(H0W0Q;WGY21*`yv9>#CKY5Ba3x}FH4X{kC|iOD!fnT_}On;RZnEVxVB"
    b"8KX~I@7;JJD_8*Zl3UvNz#dz$~FVqW6i(nNA8ECRivvh<3$dpF3xOIZ0nCxz~_6+3-Ti0hVR48;J{lKy@dl97x^FsMXF@e2_=U"
    b"oHqFK7IsEgdcNC<PMjUF=#^7P$4~aW`aG*+$;Q-KA+TWO46DZlZzPZw-Lm{!_oG?@3_V4zUrt-l@~j$jF@w1Pc>gR&63&FAwv!"
    b"xi><Em1T{i{<V(q<dmRG$8O_rQaKDcX{mTSpmaJ{_lQDvq=LtHSN#kh-U>GDq3$F5}@6gdMxg%?|LLJk9V4f^L(P+;-u0AedOM"
    b"|t9**rPi&KLPSlXm7>ZzDg<_X;uoxTUpi7Eh_?96c^N^li>s%Z4>~ll37zxTemuVf}OT<FWU3UqvpqFS+tR)9zOI9OdIkQ~~eA"
    b"d$KEikN%i`-aGhoco=*b<HB`TgVs&tGvTA2V31IaBUn}vBeg2s@E*b|oKx9vBV;e?sqi0yuL@SXKk`HU$H0y%8TbSAOX`JXk|O"
    b"u=j<rQUFK)@8Pjs#|e-~=gP;FLwX3+O8G4y$JF~Ks9D?Ijf_QBtKOEz$4q2H>98lLphPxeZofSw?aMq%c_hu?pGqo#)UUpaeh#"
    b"J?($`#-Y2-j#;mx0;l6k3-E7za0a)T;Qn%Jv0AufUg2SS1OrZzn}(L<5hUD8j+)2Nk(eK?jCY&k&d|+p16j!hdy+pt3)kNov8_"
    b"0?Q$8{LL(;8RebD}R>wZ(BqJ(ZHT@UA@tf7##%~)kI=^__mY+WKozN}&oHIetGCANCJqDvXkF$SX8Qy`k7Z+?r&Q$)Zs=kt%OV"
    b"6g1(WBnumO7-qvuZzV>2{BPQDXYZ&o}}#ff1QD%ds)z%QdAgm#^gty$XYM3G5{|WFUFMlvdTGlq#v>yz|qI;;ZyNJAhdRE=<gd"
    b"4Uls~R7!n9FLeqE&{tc>!BOFyg*_-vuCyv|8rJwuYxtVfb&^ytMYmpFrM!CfXx!$8*o&TeGMaiReE=_DM0M6(#EdOs3#t*qY=6"
    b"TZA>^`lN9^o8=|wr_TNsR|Gupu3DbhoBu8{;mH;pHF?@Ixad!v1_;5!ns7wxbIDS{Bw3RGml*tKN+ZoSKFgT9nOb^XJwoJ}mOY"
    b"^bN%%E$nYWqjENVQ#<g5&ZcwEg<%aC0ZU&gH20!F1NQ;k()iylO`+f2w4urDmS{DrigYRqZhuFV%fgIFp<fNv4fZj)aV>{*7|1"
    b"Dj)o{k;#4hXA2wMyNyqdJ%R7Oe^0HyH_wo^rN*I^0g6<dN8;!;+s`vf-e$Q+<&XC0Gli4B1-1`3_Jhq6z<WO_<hvFMy*`67`i>"
    b"rI0%ESasZSgx|%TChAorbv7WnI2#V#Gm8K%F4fA%LKDzvx&Oy3tRpx4ThK$|66f#RuR90ijurXL&3TN1Dku;}_yXnEOVL=AO_M"
    b"+MC}Lfm^b&?|c3JTO<#awtzF?yc#T-vw=m&Th6O(p!Xf7A_*~R?`fFVP|$e_pB`)g*%KM>Y5>ybf}(T=<DK*pS*Hi8xx_}7!RR"
    b"`7J{R)}K4`vH0vxE$+KR1UvNMY~Y>eTC()p!nVFYrR6(L(9p4)i4aw^Rh5*~tg95KfyFKEWncJnA=1#VVK;iKS~+XIa$bUmAyU"
    b"mfMG-xOj+BW10i`o6O-ALCv^t|}9X5$exh1dZ{`;CLyS$Hq$!3eaze%9&<BuS{B6HCYJxwe?XX2Ud$qnZ=X}8q_o@m)wrm=0WA"
    b"TghUC8+xvOs>W!}Fh>o+sctmgnv3@mMchl<=avZ5_tX`-x9XVG`li&XQIRs7*=+aU|eC%Zyjpg6!M#<q`d&z|n)XHy7V_8@J=V"
    b"Jv^TFklbSV@S;`m;Tzga?y!cK7QWE!~8<cH`{R;ZOM2DM0qYv>#71r!{!}8?*{odTb17(@J+v%2TA1gPf-yI|CRyGr~HiDq^!Y"
    b"DNM1&?@@4uPvb5tOI(w?$da5+$GFrUA5q4>mX(4B{f^mV+w}-l8Ukw;2zAyul7K5*z9bk*HY)?}v$7<RYHgJzfb!ml8&a8lS3~"
    b";M*q~AKqHd@+yH4$NOgV^l^MnW}dBVB1S?n%-6iUUslCIx_i3f8r5V^A*sPmEqmw>RfyZS5GG4v9<X`HO{=pJZ2)Fv-9_?gnNl"
    b"c0lfDL~?G)409!P2d5&z#PuVuO!G3ZZO&88?pkhfgtUo(K%bu|4g(?Y`zmk4TOS(dVs1fK;`VtyrxZHb~s96Q2?|5>$&2$5rQq"
    b"-Bu8q=K_HfrINTwcg8?jLJjG!muwO%3UvCyTP6FoFA^CefB^ITnZpuawpv^U#i73ydPSy-~7sA8#Vm~K@XUz~$sP#FLBH*LoDG"
    b"nUSBFXipCg==ZS})~b^+3skVQfpz-~~n$yK@en@tH5;iLOdIEGVcF)trv{sq_WEI5skgZHG8(?>mAqn`jAg(rP2Up_tV%@iof>"
    b"Px<97RNPod2u(Qu4;p2P?*"
)
RIM = (
    b"c-lPO3z8(e%`4!o)CMLZCFOJf8#6wrkAKI#_RMrw<wK%K5CH#u=X1W_eZ9xH*Y*2%-_Nm*@0!<fU%z{N&pGn%$Nc>p*Ep_we%F"
    b"!zn|?OG`QB^J<2t_Izw0}%`5wo&zGEK0abL&#toMGt?-*Y`U|sKf<s;tnz2}`j`^`1a?|bHNtY?hlo%4CF>s@dD*+0Gac#d4;l"
    b"h0r0^B(tD_xI$VM=tT5@A&Rq)BWA&Z(Qd%-|IZ`A;)|C{>|sT&vSh%*MHu>{Oxle$9>LcJ)i5j&Y91A=js)lckcPgXHAzkRzCW"
    b"A#`(?Xyz}w@#yFpA&Ut?>^Y9D#^6$wVzAJxP`M&jCx%+z^zuftmD?F|_o;<AYTlwbP+8Fcgz2{5wpP38JgU_{}@4Ec?JH3WCkN"
    b"AF8?q=ni&-eWD^z-v??(@zsT{GXC=YO2v@4YW?FISnjc>K<FtapBI9>SB$%1!2)@($j2o%5H+e~et{@#NCh@4d!(p2xBBZDZt{"
    b"k8!NrRemaeapd3Ek&n3UD^Kcre_0vh$t%c`nP1*YzW2U!VR_S69-NQAp7VG{9@+U@r#GAxled14-q-VGx#VT%gU-C8k>|9=d*1"
    b"WN>-6U<kMLZ109lB?e~(9f+%vzC)zfE@o4L*}Py1TEzwdgEa~|*eetBzmR?O{L^>uq|GmrAf+L*`4i#UDWeC9ddyy5)9m$mVYn"
    b"U#?X%tC#x<9z1G$NE%XxU%lD4`%M~^E&4IJf-|#o=`W!T)D4%*dkdN>pb()zkI}*+jI#lSC~bU?ekoDfmsWABw1Yf_N=1!H}Ze"
    b"Et6b2`hRNbw`KMe~URxgT`sJZzReRfOjyKo&<=@9V*E_7_tjT=lJiV;k)4#l$Jn#I@vGQZ@<tB0sd5F1%JeK^#z4G}s;OtZU@{"
    b";fTL|#x{^1nIyMEzs#(4xwI^MbN0X1?j__L^N4`MY(#w!_L=`tk<y*3b3J>&@-u(c}Zh^ULL1^L<(0Z|3&a%3FR`E-kP2H}ekc"
    b"f$ZiipXcZH&nIi)$|v?IXF*@r$R?Xv@2)7zGMj1oks%1=<&Iq6o2{|@zw!HW(Yg9B+t`;T?&MRmi@eJr1g)&ryt6lfAwP5dva-"
    b"LCi%8H)(DC{`)%;MFNOpOiTpo2d`N*B-HO-ahku{$UnN^j4&PQeC-`R^<((WP)F1Nfa*nHuafRwlYX4B;t&b<0WqbvV;&fMNDv"
    b"gP+}>paY(Ytq)d@{sc(*`3x?7ILm2uO>H}C!f8XIKA%EdJ+!urv%OH__ZFPGe7X;ewKipC6K$!UCi8e-bl9i_X-fh^M4ZQ1^vg"
    b"K?y|~5J!aNN9%uH!X-DNcuiVy|wUi(9H~AvZ;p^fVR(-xG;V!pqQ5<5$JwyPjWptseXC+LDg;{&qFS)(r&H6|P`7Flo5#v@DV|"
    b"G#^>B>norVuvo?Dp)hY(y8BO_aw!-YnkP7?Oh{-)bf1U~_oo7i{s7Cpm4n{6+3z<cr>HvD2625X<(=-{c{RJhx3DF5bDl@0X36"
    b"m6;PD8~^nP$I8>se<d8AJ|W9B%QMd@i^87FW5}XAo-8%%IRP`PBFp{F@wI+4(QV}AWDU5xEZ!Vw*$5tVB1evpUsgx%(R<I+OQg"
    b"y#CQ?7Sz+A%Z7ZS&FDrO6Q*X<jZ?YkV3jb*pv+PleOJ9F&`8;OzmIEUEuq-<?>kSCtKkw4Eov&4vmpVtwZB|4U1nG@|=`Iny~d"
    b"0qDC^*ZMMP3LmHFXxX{vh#pE)||Z#+iYxy=9lkqv@hS9MVdXCqjx44B>xcqzUe;StonR$UV2vZ>kDqrFrRwQ{7e@1bshO1xx4&"
    b"*E<7<O$BA<xcm0Y_S)+ZJje&VvS-bbs^drkCZzAz8TTqm?6|>ft&GYlfle*jq;Um#a{1L^DnXD!6HQ#q9Abeu9Q0b&dM96Pj`R"
    b"jCa=DxFhX71K5&DuEL`^dwe{rm)-yq3hwta`~rwpSKPj)mOR(FJ%~flm(itktVWQQ~5*IZx*8>-65`Bl+Y!j+~8I-`Q3PPG_D("
    b"j_NB9Hjg#`m1pXh%d^SZn)j89{^gA%d_VqX*rv9T93Wez?_lMZlcwZ?atJzU6Ficz<u(%*-es$P9!A!%)6~vQ=8@mXYI=NZ{#~"
    b"Y*y_>k4^?fvFx|~vpCYRWfIG3N#TbQy%S){Bl&pP`$(LRqcD=!-}C$^{aOP-J~{t`eACunk?EcYZAPXg4M%>qvcLN5ATJ-Bi#F"
    b"App~&~-5q#_|=Xe9ZdITFj3B^5%2#x#{fE&rxiF|MJSSh!O#oOUS_~t;m08k>>s6ey%)3nN!Z;JhrSFYb+~KSQQBqp|b-8i5!h"
    b"h8vQv3MlLB~T-uv7Z2E*Ndt%x3c@{ZhUKb`VJqd*g@L6nk_eFxlo41m+VAUmt<l!fb+47^8lb^Z0`#jz|Ycp#s8!ypHawKcYAD"
    b"vveRdM!o;OE!xU;Z&!!OAZu7MwrtZ60}@IlTn1KD5>R=*b?E(&pdRD_PF7&&7I=@}4Ctc5o$c&(~fOsK>#TgEtR5hlFoQ$UJiK"
    b"OBS0bpIDiEH!Cs6U6xHQN4UybdW9Bgt{0pA>>ifrm!&g&+imS-*<R0lJSRWwn7;FdF8`IF^VkBHI_AyNPxQ_IpA{haNi09zhRe"
    b"<|nJhv6A_vU#$qhEY^ZKtZ-<jwA+AJ!8EaOL|WF2LtWl1E=UCs|HFAwT*tjj1a^+Y1lop?5-bXhvNoJ5@D`H9l!_@%(g(bR&#S"
    b"{Z%d$@-myjo^0<^8a@56c7^g<$PBbpdI1)=3XTyPmlS;i|qY8>m&Em4C}KE5?<u+d18qZpT(2&=}K;tAIS60<IL-@()06);1c$"
    b"AwaQQoJ^O5b5?^w%S&1{jW{w>oqzpMAMd6%R`P)R2(}T~Fdw&ULPS4vCRs)Sjt~{?tp!8?CQ9j;oObF;hx)fb`rwL@DUb2KcWo"
    b"3RWuTr*@Ysi=973J67?w@?haP|xt=#da}=EN2h^AGMjFVKM_`N?UokX-7j?BN`=-d$dGKkl@d9ziLOAYV6g!X}{aqf;zShL@+3"
    b"Wt8nCkmrQE+`7ajaV!fk1@M<8FH~h2C7noU$kWYR^r4cfEE5OPki|SsLiLGN<^|=c<th|7B1K+_O3xXTP?dAzaI%OlSq0fIc|="
    b")(ORaJ@wQM%s9g{yRMzd0qe4Ty&33yM!)!|fK=P$`qo_ey#Y^1D)98HO!NlkLt<=tG$sT_|2X`X97PpzB}Pn63}Iu%-37>6=t`"
    b"T1N#B53X~x9&JgOv%g7v5>Hrz}V9E6AKf-lRafsPj6^|0up%hG%ePA#^Hg>z7i83xm6;X%Tt?Y&q`t&`ICV-B(j6mhj$;Bqi8B"
    b"D@0{ckXGNdKnbJCIWjV|wNO{}2{p_GefVkD`Id*b{$Qu$c^3=0&9)U4;vWu9*O0W>JoTqzDXv!}nH%jI9`ljYK-<i#x1SPva=U"
    b"?7PE+9F;*lTE54*80u5Xo&itWNm?EWnDfmA#U;F(!w5UiZqiWD~fdSJLT$CAVHcmi%Ux=cfiQNRow-Cz+pDZ=`J7dpxhv7Rwza"
    b"s!o4#$t3gmq+Us060RMB5T4(w{Pz(;i8Lf9h?{ui_EHDW{A!){%We?Pq+HUbT=DQMzJfshm^1d4BAxcuDUDLe<Oya)CX<zNURF"
    b"*ban71i%qHRUu(Yz?&kX?NUF0`fO1J9IvPsT#J1+g4;NZEx&C3!<L|A!35d}4J(}q+JE=d~dv031kfO2_Ux!33HijV|lGmpNJt"
    b"GGgrp=|8@+Pja%Aq3g~Pd9${@q$A*gQNi2lF3e!2qnA;#ED*6E|+lr!X&J;uVL_27yhohF*e6!vfp1WFJUQF?N?+Xf!HaTsDFs"
    b">Ew7S#G!CXx`ZZrwn`H|ou6<1u6WNAf^u5KkK1ainQanAmKu3vumpIc<ku~>Or*~>}XORm?sP@;{7mZyxG*U(?Jn~i&)$?9+Ir"
    b")Ozk@uRi<WoeYGKB8@94ex6c2BN6+fk01!{88N6AG+uDAw3dbqE*9X0xl$X1|ALkj0hbV>SKGrf>*kE!yi@zn`eDVsgMI{N?0<"
    b"w~Zz@`Dyz+9|_s?BJWXr#NI0Klm+x=D=4h9=bcASAwU=IC|24CkEcsnN`R~*i_{j*iPU!iDoXf~=Hxu>nFz4T4jN*OhdaC0bF<"
    b"kRi3rJSb7Da*^PVLZ2b@JLKAys?31_E3Ayj95T{7#DfR<O49p5w~ht=UhrdCj`=Wxp<=V?e2#BlezAbh#+mNCi86p2q!+(#4vA"
    b"X(oz!xL&Qi%hgo9i`3$kUfxv%b7CYenXaKLXlVlAeE`h;If)VBjV+O0S;wmdDBNz1PSE@*RVUYm{Tg|u|u76&!@C5%lQS6J$vB"
    b"+GhbCJtRgvus@(TDP1HPjtF~sIVIE)3k_5LKMCEd?9uu##d*@_{ilB@qnb09z<ae@r^X-Q+TX~zkmZK=YC*hh_W{zl~;c#He!y"
    b"S)sncNpJ`N)Sh)z7Us7fuT;>nizFZ#%1{=~vb<RB=3A&xKW$>xpD%ldabV%71dQ9({#!i6Tf~L%^F1TgH?<2Y7vK<0F;nSs)={"
    b"Y$_gp3moG!&aT;8j$q@b*2zNo!0K6Sqa~=VnAe@ib~Y_~0d9_o*8)4$g$r<>?U=8+9NSs8s>JUuiuiik*~t0o+*1zY&)Nm1=NZ"
    b"Erk5AX&Rs8nie_!{wHJ^XU+nfqS6_~K2IK03pis1sKx5LF!y;FkQyHd?h2m()Tm<@1$6wJs66e&-(lns}sn8VMH2w*1=O2snlP"
    b"PI}_s}$sOt!|7Yg`;TpHO{shK*mr}*+!1nWO<3!qrvBs1LQb*CD0;l?mxc(>KICqJfS?=Tz;NSc1ad{;vW1wm*CKvFyzlMb^m%"
    b"oLZtKPMQg>};}C1qlO;`ANRpz_{PI!5^)MAzaw-DFq%qL9lv+2e$4i(1<)>+KZp&A^YWwe}Qu0jC`N8wDz%*U}?fKZOoc#2m{>"
    b">x3i$mI7j}SfK&!^}1JsUNaiWJ3#0H0b7^G;k%;LV-q<Z)a)LVp70-Aet)x_BiXc^N9a9H)6|qfq}+Oyw<0Pak>la2~gs$}d|t"
    b"1q5UqkdV{I<l?mq9)CzyGZhGlFlXwY91Z!|7hqD9NoK4?lLea3y=74eXHDjl3nc^7=uqoO;_QZ;ekqKyyb~{>hrhhZJZhn~Rp6"
    b"9L-V*%Zr#uzp?9(TK;RC}!FyPjS%z432Ppa3E3T8|t+#K+P(g-HG(*e%P=Do!GUYJC|oAj=dw|q`WsLc=Pmc`+uNSv6>{|ii{u"
    b"ol}~4m?wJ*kbDju=(#S(JY9RnyY6@w`&fvytp1RKP8>b^ZeC1r_G-mI9huq_Pqrmo%IqsTQ3LX(ts<5vwF#=Hev$C%$45o^t_y"
    b"W#SapFN?=ZPgha_%2anCSTf4<#63QRp3;=jotU0>#@?pf6lKyV;clM4`K8eR?AD#3k1;_$QWbtJ|{;~z6DKD%E2y;s2ld(F@v*"
    b"&WV&Xio_0Ha;X?nf)<hJoe`$gZ+nrQlh7Vt@>A^a`dVF0mY5n)Q}!Fr~_q1*lX==uBD;zEMEmJ!t)G6DZBWochnk`b4IjirMvV"
    b"Q&6czmzeB08*FTRE7zFP<AWi6=U+Dpt~|WRyBnq5fxLE)c0zb^#L1|CitQ!K%QkuJ)(7;SEu1^@(jL`<@-;X7JHKv@3sU14O|6"
    b"=3A!mL!TKUQ5<SJS@d4C7&O{dByD7^pmEcSD@T0+#>h?C0~D(<|}yi+Y9DQ^Bj7|Gi!ma0ktqrS<=9rcQsWzBo{v-qR1kkBsCe"
    b"Zb@SttAdCc)ndM7bD0+g?2g1Q{<1vf)f^~A&@1N1=N}t)bH0)g^IGEXHDI=?VMAH$w_d*6>oh%k3Pl6tJj%WF@)zV@GN5JWOjk"
    b"VJhi2cTuX;G)w6RI=pbUn(*tX<(^pgZoXgI_RV4IuZ~>fc9uX@+CAk~WS6u<FPIS9k9E=}SQue7+)G{^a&w0qqKpH8iv(~bApd"
    b"y}`QY@PW$dfP3x9N(B3L5tL0JYpJu}BEaz7c`*^T~&^+Y+bRg~@|G+;GA{{>}Dtx5eJ_-juwyS>72C$0Eqfm3b$^<|rL)Q4OyY"
    b"X7uX3oe&%_l5=0cTzZuSA(n1WE;EPI6nnDl|FYL%xl0QiDbLynl6FF~SxLzdjr#<Z-ua*hR^*MOczk8(UTstILtpee+O_qlvLA"
    b"Mz;%Z^6w{j<;??%hLec4d*gp~b#l6HMkr|iJK=x3M9_r8DGe8Saq0neO!e@K6i2cY$v`8DB1tICF)t(tYql)6Ik17a93t6a$~O"
    b"lrg{QgiYrH^^BA12_PY5SSN)CSgQbm}(g*m%}@u*Ttz^5>OpiKPN(tA_)JwTk#3H5W769CAEM{FKDXM?^UDb8@{zSP2#J?@QAi"
    b"LVtP64+h|E$+WKt|rFH@7NZo|1q@6mZLTcXcZ#jZrz>yozH9<Uct@^odpQgk-aZ^{yo>o3RSrbn64HjUC<SnNJ{w0hr3FP$_5*"
    b"`AzKI5S<ymkvaG5N93yKWEQQNpjSJ{uX_zb)suNzBv4eG9?$$>J{Lp{T7}e5j7H?=S^^($8f2DzoLiCXLX%J^>e3ftm6UR{QT3"
    b"yf*UP*y?yZoR&L|-2mOJw5$32{>5DO+ZF%mz2XUE+gh@xGxT=g6`N@7m<l{G=Lgp6;qZOJRcq|q!%4=7iy>9i-0l&c&&jL(fSZ"
    b"kV;@&4G`+D+b>pMcTdQ#-dU;rK%D>j|V2v-L#lUqx@nOKk`>egU^3M~1)l?yZlci(DN2eI@9SdonAhc7cA&F5^F`B<$4FLhutX"
    b"_eRmdCjJBPqQD5?U2ow11QG=yhy#PLvft#BMQ>FDaX~o5gJ2-RO0%|#&W(T*-J^6`1QjC(ArY#_UvEo0(;>)THQJjv;1VtUX%v"
    b"IgB#M?GV5r^#4Ni+$SH?#PR^Elson%{t%=p1TrroGV>dO-3wL?lW}bew;iqk(gP_C)yy@NNQ?k;Jqd9+4PAw!6?kXohb1R9dYy"
    b"~X|i$G`R)>`{Op9{fC!BxV_(mB>DO=8p1;w^v#dy>cKg$~53OBv7}fo^X8*~i^K&>d_wZ!15mt9GFi<<Gi<KW7#o1=A;IOM=<J"
    b"m3e?n0=HL|h<s1|1V?$k?t;46%HP$-*WGCAY;0mI1B2weqH>FcS35|i-d(ehMy{UTy4SNrA!lakLRq$shnyqX6UkHIjrlV?3q4"
    b"ENb=HdlIiewDw;JklGUUgTcl*~zEu<XNNJtiwPfEIWqPq=H?{zmyehoEK{+i&U$B5&WObj6S%V)t?bl~OT$qsIn4>S%hBXRx!5"
    b"zpC}tk}tWy?6O7u<Fj8QqRQE8zmzLmhF<@TsXmXICOzd&hu-7Qm?3cBGdV^hn-_h|E8_Jp7VJO%au8Fp(dzpce7QQLQ>r<KH%T"
    b"KJZpXOTvv|ErGj+9Lk%UFoy`qWq@A<e3~+dk(052W9?hrH7=G&EEcbk;R%ptm1m{an%(f}LCwY2~jht3+t<ef5*SipJKnc#PKN"
    b"io4m64tQ2zytf+Q6I1nE*mW1Ob2LjZf)D-n$<9&t*+rj#kkS*r%V|q!AhGv<uV+w&T-IJl08mRg?Wx?jY(&w+0*mye0X(bSZPK"
    b"y5ofjwdI}K^2MKrr(H95U~$gtp=IIc8*GoP;Tzd+jLjNar7~*cPra6sXgsvpYT`!JQG?x0i-A|kLUPC{ezMi_V6XBx5(H!}`(0"
    b"k}IPHbE_`-U2*H`j-H;cSB>9crJmPX-;9122$r2SODtfD(TZF5Do4m|b`mv6v$kDUdi;JNW%vg6(!8jel0HJzF)YM=oQ*aPCs)"
    b"&*OhcrX7RXXX92E(QqR?eAyJUa&7bxok;!+8@0N{SWi$*E0T6qYm5vxWoNQ^p_5l{#)Mf0daD`sGKiFa1MRknxPBy=AY35{BJ8"
    b">Ue`u;F5ul1fTeSAtE;@Ke1eYo)M(H9k$<(NCdVsD$ZOlXz-icKeU_^WL|n_O)ppK99txqNrg?MM28WV6<chQDej1=Sm(SM+P@"
    b"rJ6?<&y#R4Dn=Qd5?U)WpXTbm+i8U6c8q(qXa~o;5dybm$iWZ8!L%;f;?}!c4<Pc{+j|R7vl<yc}^&KOd<pYtyc_K$58?@|`Wc"
    b"f2dckDyPZW?k_A+GuyeIsFZX?1JcRz+BxFig2=z4t&=>y<*3fN`r_t!qf0AHeU_IgrvVvVkUrpADN)jb@<Ug{Vga1;Gd1@-hvj"
    b"`w<bymzKXW^(W%rNjvdDrq0>mHAio%j`lix*KN&JJZ%!Xw(au1%nG_InJc#$t|nOBHndBg7jq&*~*ix3?3i9TH(ZWevHSeQ*&j"
    b"#7-F^dB3@otD}qce!y3hLr5@dCKh->@enEn?cFqd_KPAhv+<f&nt6LOe%Z3I9>oW>}C{3%Nxr(>|>G`-e(Wv!#@IRMHJju9gu-"
    b"7gJXImpK5Zm+F{N!Yr3ywDTi&q6|8+o&{OmTc_x>1JH!hvLKRcV$;e7Zv(Z06RoUhE&J(d`Q42R!IJY(szH>edVJ#(7Pu``Kfa"
    b"`QAZ)I%*OZt7w#ul!YF0AqZ)!^5|16{Q(nQUvE<hQ&hRmS5q+Xz;vAXB2O^?@;ZwGt~=JJ<U=3;pfZRoRlKenkF&;M1P;ca{_L"
    b"eMP)=hEJ4x@hl0>2_n!KFL4;)wS(?B3Kqjh3(^*!Edx~OQq&}bERjS?)(SSkXuM^(Ija}o20ok9yX8}U^TtBI069O+G2D(eyyW"
    b"qA9Dosb>G(N2bpIZ>pS_yW*PBQ7b<;)Hrp%@*8wU-8Jr6kX(+N7zPliYDpvn*DH4GVUnZ3J5nIrMU(v?IYE!ZtZNgjzGUYr9Ca"
    b"XuU36le>5qxK;1D(NJ-Id_(v><{Eh;+aLFe9BQNOaj35mhonlDLQYtF%*dtfahK=&Em$`rDdLT;HQ0(_1|hc2dSD>UqtkL8)C6"
    b"+HQA3@8l?2~ISaxo-LOE!f#G=lK_ZbOR<Vs71uvjii{^fd)vdGSB}Db7#i|ogdH4Ng#81;6D`Yg|l!ufld}XmZ&~W*n2x7=jp0"
    b"DlPYss;q4fJ|gqBwl`R8udVz!Z4O-g7f%=Jm&@b%r0={0dKXQ-ZX+QF52)b^%K75;@Lx>QXo7{=OSqPo%(#xtw8*Fp#!`_5w7N"
    b"2(3{xkUJiTTk$8reaTh29ggm=jAKWS?k_4+KESHRoRoE*U(b2GT8lN`SzHL`2IuVpI_fTGFDAvvs!6^L&v<O$taN0@R^4Z5Wxy"
    b"Dm!Bit}#TVEv$nyCgnm-6(XGzUDwB^vt(k(OIR>Bg*g#UNzxz5d*PFR$W!HlptY>_ObC1Q}v92m`5ZMOYcmSDDK3!eweu1ufu2"
    b"tI7p%?D4&fK@F?Msv8E{^C;{Kp~J0Z7@th&BWGA8X-x#Y?h-GC`UVz<bVf^wkWWZ&cg8+JeQNWxyV;xg>u1xoV8MZ?K4~Z>cHq"
    b"B{z_hM0)?jf?1+6Av&cf$GKN~>Vkvp_R1(j7uUAnnEBGxc`Kag%z~u3u+(F<iX<4(7_4KuTsQoBC+H%G04i^s`n3&f;3W}qIA9"
    b"X-`eu}Bx4mgwp`S+|NNz%JD4+|MO*~mFtrY>g_s?w=d^}}bB_p3Ir)i57{g78g{>WBG^CShOxn(&vv`V@iuC!Qd2U=r>|ii7df"
    b"KYU660%6H37tPJJyGMr{bU4^YQSVD%teHS6^`QpP0mu~{Wqat_jJ5*-vA?swk2jIWR)jJqbN(ui`ts7eR(aa=J6VL^ySeeYly4"
    b"iTl}71iW)Df#bJD&}2YA1@524A8V=E>C;DF>pSNXV)*14!X9Jv#sn2H)dzDFBu&XMb-`V1-mgTmGWgr=h@P+r8RG|1TkD^$t9M"
    b"*}>{765swF~{?i6{P<Ds&hdRcEZ4jkSZV^i4h4PvY|W!C3{)%*vFU3sEiCe00l6x8Gh}mq$w)Fzf8Jk|2wzVtH8*oXt~RCJfHS"
    b"haq!Djf14>fcApl$J}e8s#zFeM<l)_QszP;f!Wuq^^zL`rkgufLxsQYU5EUF~yNw*eE?!PDt>>q<)w|9I?34<h0IyGUlHw;FNg"
    b"xND-~r+GlF(pI$`IO62QlG%q;`a3PsrNy+-<2tcV{Iu-EYbpU}}Pze(*m{);v<pE-jBr8i2@$PTuUZa?t9Q(*dDdqZXmo7VcLL"
    b"gArSfU!~nqho}u6$@h)Hf0UY|+kt$q!{7zjp%~2yo2pZ?&lgzrr(>Ka@aR*}?FljXSzr}9lN&-uUx7TQ`-1XbD!XJ!^cX|&mP>"
    b"T8PsyD~Y-O$<D5tqWo$jnkSw?=p8P2*(-}0%>R(y%xqhOmXY*ZVu^k?SoQXdoN0XEYnR_=LRrHrPwJupr35xXC8kG8PnHQ%o~v"
    b"qVaLz1))Ay)fGScQhPlTY>)k?5DlF$=Q+uvk_;ywCKe8OM^uNFKO%{cgc^Czbt!OpR6P&9iA+cr}UUn=Ef*r26+oVL-KfNnn+7"
    b"4Wh(jg0+t+PU@*zjpPuRwK(B=}P>OD0--@rOB~iY-RBWGCTdE==9H{T_h01-nx8!p_joESpKH>4C;hS2tuXb8H!+=Op^K56sUT"
    b"{uBi~yrq`3NV_iOPC}!o(K5QtZN)LMVF%4-LF*!RGoe$AUEOF3+P)s_QQ6gnaa+iX9-`c0*u}GGpPvS#m%;G#^z8TG_;-9u(2i"
    b"+x8a;Y<`)}X2FiLE2p-cP4!`}uO9L?l?L9?L;XUP5jSU#qZ}UkETox@HDy22U_f-TE<W`(!Hd*sxcpI^?JFUtGDL+10%A$KXuG"
    b"H4IcpEEJ^S^i*&qQNpbX(i%ky%2<b;>55lJpj_uZlP5i%Si_ZFjSLO)PCTSF|9+*jUH;`fK_^Y7FkzfpG}L}#fzxDwiEFXVcb3"
    b"sOSvceH$dHZb>Kw`%=g8?<UWMfZ`GGz%P0B8gySaCg;N4>{7r)w`?V+clonX;#`Hy`#jF=;u6C)gN?(Z(BnDum*J>sAYdQ6)38"
    b"E>t8|*|N7W^|JGers&;TQnYYp}rT=Uwyr`od>a9iSgIjddXO3#!BoC6iycKCt>&F|xv~fzW$g2BF8Yvwd^p=hHbM`|QWpUkGWo"
    b"_qm%+-FXdm(ZiRlMOt;}!O(N=Uljw$UH-gtHJnrOSgRP$A`X!7>#9AebM;SnHv%9`sttA__b0Rap<r7R2ox%$)$`cIAOiQVIM4"
    b"8O^QBu9V&g#%+aZ1vdw{N<Tmd$-S$1+cU~H0DfeIqQ1;vh?GAdEvER>CK_;7<NvU!P;l<@qqT&7NtkvQVw5QjDZ?kSfGaSxatU"
    b"@z^D1jVx;C|5pSSW$hjwzZ_7&9AWsv8n2hJX<Hcz|!$o$4Wkq#=uu7XpE4$`QK>Owoj<i0dS21$?YkQ3ym+3rQlvrfq%qJ@b2+"
    b"sL;B*tvIm@Z=i;NfHl425kn)(B=yM<=mM4&kiS2)ggg3XpTbPY~?}|8dtVpMfpO9(h^@V`*#wBAU7;};&SY17Y>Eqj~EP(6WUw"
    b"~{aNsUqUZeU3n(+rN{LIRNqE%D@hHi+vNN*?oF9%?!1R}8`cOUGO$xK?X<G!muj(TU!=rL#FS<c_7SB`O!zXMe5bZ{r43da)l#"
    b"G1+u#oLhocaU?004%u)(9x$>EfJaUi`Hqb*+?dUkNSRYOfa3d2OOfj;JhAo#TaraERZUO!msJYWq=K0+yaFx!zLLQKB5+5&{SM"
    b"eOJ`=uizZsMp8C`<pdFyAn?avF4=xby`QnU*g2!Fh6UwbNzPT{DLB7kXNVn7yE1;`hf9+LE@#fDSm1|1Me|Px(NAo5<keo+hmv"
    b";4e->=AT_sUk8x-Y8lb}eKsCz?`v$B<_H#7s#gqqj}Y>v=ua|gi&!$6eP=ZvcLf6c>H2!eL$tB?LWjxT`@-2%}Qil8I!H=#!4Y"
    b"q&M-T<d9nl~w<+uE`-`t-XD9FWBw3%g!8-XjAQuA=#2oB`BR0!wz_AF-!X?uX@xIAxE-HlKo$;f6qcj>yHRbFav1T6_T5kM)+("
    b"p*QGlqX@z|KHXFW4cTEqP1LT-q?Sr(ZbL>X59q|zyovaylRj#dp%U8-9?ad9Kd$nd(@wRJ=!5$6^|JrIR`C}8xfeHZZYm>Ly*!"
    b";wvyQp;c9=t<)SRGjSbiIEbBL3G`un#QpBF!t7NajW@Mw-ZK0c;8bh*w*U^7L2ye5)Ob2rr8kfkaQg5?3^D-QV}Cpi0T+1;g8O"
    b"VqLfir{-Des~>2CG$)(CMiGRbwQ>0Kk)YUVOQ7da;mWW4`3Wqw57CcC$;#Tow@gtYNrFZ`h&I2gFs(ZYCO}xjRylZ=xLa-?z~B"
    b"$!&aQi4Ggn2?#dl#hIy6nnOE|zQ5WG^<0F(7$puMGr5Jj=wNIWkukC4f||Er7__vR`QPInt~Wzq@|`;kUE=Vqz!e$V!!i7QFHJ"
    b"j@sH>VtRVTiTXl1h3^%ww<N05YyaVS=MTaYD65XvbCP#z;Rt3d|Wx^SGZT*aaW4xr40;z)Y5;;t8OcMt}>%^lRniwU{~McL+>k"
    b"{MJXnQ1#P1dA6RzTs!ayBy90vRE2=7J;1pLKPn;ro3d)LOGwJ%wfG00jt&?0F(?tONmCW#ippo2b-Bcmx`CXW{KuZ|EhQ_g*zV"
    b"c%y^HWe85fCOjg+FRs-H{`2PaolD{W7mv;9!;drPfLi`YL-qXX^w>U0!n!oD}Y7_5As#gtcmD7qTImcw_M8TseHJED?@?={+$M"
    b"Az3X2^Cfidzbbjr5H4q``)bS`PetHThJ!hSg6gOU0?(pp*MqXtR^tWAkUgE%m;S3lu9rsY3TI^Rpz--{(>jm0tq&ji_1f@e?%G"
    b"*=C2e9e{DyQywSuaA6ne5SK1Y|}U~@e6SfQhWIt`9D@2_?#FF&5IrLT}9fQqqY(IIbqHQI1=wAlvW^(qRy*@I6>pub{(nh6BO_"
    b"^sMOhr+(vC}n|G0pROH(^YQY`ZRZ=8rKCp0uQcd{HRBcVj0)$Q<ks~SnV%c=cNi*zEd+6hwUlwP3MR#-Ho+L<_wFF<A7yPEn6g"
    b"kNG?M!c(ZDE0(x*8*hqu?1s92tk<Pptv_G5ps59Uh-Ww`!YI!SchD>g@1|`#@*Tw2_Ns5q@4HSar?Do9N9&Ewgw$if|jptPw#)"
    b"o50x8bs&7Uy=IK~Q{m-np(qu9&R_)K)2oqx>F9WRm%N^Gn4^;sZ>1={$=Qxy6=U60U-%+4rpGg%wY`H0X&A$tEBr6@^x{-(eB;"
    b"iE{WLJ;G~8<w9vDlX)v`ls92{;bOfG4@Xxib#HNu=cs85VDr1HPl1>hB^fx@uQl^Zi9B&Qq0p&L+v3PkOAv=1F(;hKU*1TRFVh"
    b"kpCT)Y0s0x>!WZ6PG{a8kiQk?>*8dycL^HO(J8DO;}l~c^NNB+}2v)i&*3$&yXusaXFMXf(Sk}Z)(H(*pOAg>_HKz~JTtx*1`q"
    b"0#tj;o(+elO+6OUug8IfK|mm?~+I&Z&a!3&Jpa2D+$S|TeDOYxN!591Tf62q))4WwFoDUq3<R_0cu-k+c|grOBe(}bagErEEga"
    b"2Y7y|G`9KS!9%b}dw+{PRuwPTJW-4Vjy#sq_lrH!{@8>M+R~Lm`#asKarV|u+3$kB3Gl=V`YOp~5SGn~rddj~fLphsy!`qxd_T"
    b"*PPkLm=}OK;aFZOV9S!*o(!QiNXZkEv`+GCYV)G0ve#3iJy>00wj;$*B9)kGYT=dUkAoF;w5Ni^_J!oxFO4j~<35=v5n{Z6=lA"
    b"MI2xH2o^&*>CYq@RKXWE0es(ilO!0@q_5K33*aQ`A|>e#iGNmJk}15!s@i`#B~miU=v$JM=(ad$9kfT^-R@(-OU#Oo{{5^(zg!"
    b"vuWSyx>w6b=9UD+pa73LHN@wLX@z-g;v+6AA>Syh`jSGl&zP_kCJ5FII*9l-B~;$B)x8sE&jetzP_ZO5+G>t|`P84W*-%U0J*Z"
    b"TZvgBMPzD%C?%+vRYjFFYjG~FtW6+7)fYufRac`G)N84_9C)8H1=DlNEwb_wa$=`+PMA5=^s`rS<xOijv0Vmo?JP37DtJ_N?iw"
    b">1JzbuHAC_K{un_8=n7mvv&9TJt>;G3sTxCJ3XKx_?-n>;`<z&IeqpvSsM7VQkwb|l%46(pVuhp9<qxS9J)1-rcg{OPC?8)<+p"
    b"dDlWTm_*7{zQ39+lT6fT9zTbCya-3{#_tF$=@L1hIKnw|%Lf!QrNKH$Ya>lv?`z3Sg9ofot-Qd^QVDa|QtRtGCImefqSelvT*Q"
    b"t=MxzF6=&eAXsm-iQ|2}V?#h_6(C-HntP)diZ%2?LegJ#s7!zQ0QO<RQ7_f32GYWzPQi0oC1)ETXmJm&L7z>rLaQ5}v^eppK~`"
    b"0EGe`C)N|&pN(B)WBi>o_d+5D;f|Ki^rESf${63pUDiC}s0X`H(g#u3oTf0q{Am-n6<-zA9nO6jkS-Cc@pK3Yljj|-3nWZf}})"
    b"!KNZCXy&pK_ZAe-NdE545z%#%=i142i6kM?HA&>>o*4hlTjf<b8dSjzU9nbe3W!9HQX<xVZTD2aFsE^l>-<Day@I(cRI3Z?QF{"
    b"GkycxkrC=Qv$WsPz#mF8qrDD7E!{J@`7RoD$3T<g?IkFmCm35*z2J%gAxy>I=o4n4BDuZABxCG<u0~GHj=R9&KB=-p;(FX(!X%"
    b"saMo+Q($HkU@*@Mn2lxIS3EUtL%v0(?u3IuwdNUn}KRL#iLu4UI<1=wgpkb7ad;NxJWX7O76i4aV;)4C}#Afbbr}x~?k?y|-MZ"
    b"d$2xV)t~V@IO@(gi=R54@3A%e8epn?&W(D1Bpx>{ch-dv?Eo!P3gdS(|IzF#o0q24m28w-Egkb!Srpf=niKz<Et#H~+E!x*|K%"
    b"xuK`eK+Ry*2R!GNok0G{%#hjVI=YJVf9<iV#zNN}K5a9eo~08F?vwSF-YJ)#<&P;WgR)arqPMfa9>eQsOBmyo4KI6p*75GSW6r"
    b"xX1bd`-Gm@@&qYvK-%^%y`v60G3l<Bo)G4+_hWf^yq=KO(UFf^{g3HCjN7}dn$vHq!ryPy~<}<*79#L5Q@or0+{IJ@$#>hRcO|"
    b"TyMzswE70g+`P$B|gBm~FDW6mHWlD9SzF2SB6wSC%xzMsM6zqi8?2Ze{UX&1uR<puw>Og}xo!4aF`)|AzCMEY~)|^Ui3<udX#K"
    b"hezqLRP<N^QZUtEwV36psy=L3zt14)H3$v0@6LZBd0tQYXaa%lgYT1IUqovEu!*X2W~7Izpg$YrNUq^q$+0jz;&ZvyW3jj;{)C"
    b";?d^4W1PM2tS%q0Mg>GTUFtXcAb22jg9Tc(syYH#&Mn+qPax#hc8e7YJt};j#a=H>#qyLB{L^-O+eyV2tWyrE+MpQtqlDbla)9"
    b"I7{hVz!Uo8WcMr*yT$Zh~((r(8*LRL*cYBwZ*M#wz>Ym{P`4f#WbIl>d#K=l-u_jCd$=d*3Rap-%!=eGEpO^LVluDbE9lsflq@"
    b"y=BRWC4U}=|W|})~o#59_gAp?D@VP3&-||wAjlzwxP5;VSdGdpW-XiHlVX-V^H|xsaTXt-&Y&jA4|2n=4{1<N~YObxpDqgnvj+"
    b"cK?C!+3RHB7k3^u_jT(7Q-E&<o4W<|GwVr!l(SubOo${p(GQ9w>GHSNxqF2C}<17cHyBk?N=fv1PT>R<2YSWNwlN5fWrTnZ`7l"
    b"V4PT($PFbt*kLk~9ptADY`$v(QJeESbeVTLh_D49pQ2z|r~dh)=vYs;);Uc=4~R&48`F1>AN=tF2i6JHJF@#jjLA(SJ5akm5+;"
    b"f3?+-%{k?MxIX}v_v~Aw7evn<NJI7i`Noz47h~_X%So`^M&{bq7mNkOap*ma=Ywq@Y=vC&QRalr50P4HuZ`KP={~D0`N#DL5eX"
    b"4M`^$3R(cpaA+7cl~i?l8%HD!FH?>S7!0tgOVBDpMD<fs|!;6y`G=*VbhcacfJI?fFcpW6ove9|PihO`o%tniZ<+sl()V)u|&="
    b"Bn$Dsn03%hYA$5dbM*(<Z2+@>Q$>BEA5AZM!!DSwon6{YaDZ-ZZW2lA$JB`vmwY6reAtC??9cW^a3B~>eJe+8mVz*MLFTLFzOz"
    b"9BU<JfO0lNaP^{4lvgEaS?*b^w@!?e6<~{r$Rw<lKpl=vg5=nWO9A&YMfJ?nUfH{8EiT@-mz0{F4Qgmws+<19!86&f@qyygaQ="
    b"Q>lU`GC6zXwkOY}6mek2Ztn77N--m{<^`O?+&nfyE+80`skE<p!n)7^)r6EPoq}I!2Q-dBd^2Yk}cM4ZZ6t$M%rF<X1lr4z9q?"
    b"Br<m4U9#DCZv%s)`%3Wpm545l)<-Wh=VKWlk^D30yBIm>XI8F`3$ABIXmXa3UtW{+6Yt?DHVX6A7@8GfKBQP~w&gxJr$tTG+N>"
    b"b446~xZqN8mbIrM1ftN=4Q<}T57rIelpD$6CEx~8QWl*mZ0Qa<rBYUny3Ih6!-;{%n8@;xkd^&l4v>*c(SV_fb|^Ksl69y{%ap"
    b"85dXD0KT9aI7sv@;o#6vZk#LI{2|U17@gZ4{)pqC=~lp_}uH=@(?c!{`PITwl*mnt3RfIRxy90bH4->VFv(x*)64`B*g2(&#7p"
    b"$Y`?1<t)o4Gw|v<#%Er-cbAK$bbb=1QPAkJi=&lWT87D~w>hLj(I+OJ}RN90C4(2RxIaMxUJr;Q&2#z=Q&i8w8N_2Kep~?nii^"
    b"?HpGC4ad9VM^QlwrDr*IEm>1*ar4@M87i6LK)13VI^&TJRI23dg(dTCxVf;?yx*W#=e&R_)9mH7gkWfTH|LFKhy0nPQq=m4(mR"
    b"-_@DxDLZg0A#uU3I;Ix9;?`YroU*v&<>%P3_vPNq%<?T;Pg~yf0Lg!?<0R$SeiuO4V^jJ`03T|U8~GgnsfI(ksiZqcJFt*UslU"
    b"yccu-rw>H!=u+RsJFrNNH)l6z=`7KYrcNdfBYxw8kH6?u{*Prk|5uNKNBJ=jfK0bXCGv(~dcqBtY3A~X_lI4C_Lq7VK#uZ2<`u"
    b"yDTeb9H1!%`*wq)!VFMgs}?CYE;z4`)C&)jb%@%w#U;Ju!<Y{L|Qa!WmlN$EHdMRl>=?l;`tF2>YS{`M7(dSO|*GxaI@-=zDzl"
    b"2501C&RV3}KSAq=821F8KAHNxYq(EKz1hhXsOmO)MH|I``ur9Nt0G?yZo|=~YM4K#A@BC?Jl4{gJeQmH5cBFOUQB>HEBMFW!*U"
    b"p{HI)&tgWocWJhk}!7GR4->lC_+bTHWLg>lC~tHx<2g7QG$f(f%guuM;avX43p{P$yN-3MgB@qV20BLk<RdoDQhE0`OK9saKr{"
    b"ofdTS^Qn_yGX&k?Iv20KAKI?a-nqa*C9~4fz67N$VJKCHT1Ak_=h+z(X-J2EsWD)o+&5J2M~_zv{Y5cLcHKTwoiFdTi;$jkday"
    b"3`ruiotpn_z-@PefW+7A}j(mW`)!b?_X+;A~QKl%r(ICc8zpS?zJ5reg&!>^Y3A2Rt3`_xN9q-;frUa@NKTf-t9LQqppJ#cAV@"
    b"k1<2VGN)z$Mf6eG)r`L1w~CzXOx!pQ>Z-w2lHpA!Q3B8ce$(h{0O`53Jco@vvd4KQBUO|oVIr080JlPd$1KQDz5f6L%c~PyyA8"
    b"LSeX-$F@9n=!*PV-;05*ZC>xc!wVF)$M{8{ASjmFgw+FMQrIptG4bcUUechGXfu#=Vvb;Ypn&M-3#4aY;7{aIwTeG7S$CH|UTb"
    b"z9xitCpsvmmyu6*H;Ks>{Vw%{H3NwcB)WTbUbUcR~;#;_wXK9FC-|uARQ<!*KjIeNR%t?shv!k%+0Qb)tU;$0)sP3?ly0P~hSz"
    b"Rh+Z9`uyRxOxh%bGEz}-)HT=Ly7~98z&Qy1FztTmHxA@?ZeGq+Uo87))h+XFWMtP`3%a`3JAgD|aG-T03sSswh1Xp3u(VVwj~Y"
    b"ez8>H&w@~bN!3)*&qh<jE|?KwK``5tZt12iW9^Bf_q<{?!qvAU6PS42V(g?Lg>wH%|j)&%0n61|#5HYlL}W46j{JM@FPO2L&pd"
    b"wYM$ZM#|8x4nw!$pp3++}n8vCO%-+nO9I_c*xJ%CawHnm`<zM;9$tJRYJ89ffl5P@r`!N<lT(+Kn2JEt=-51v5{)MTm-;2KZ{s"
    b"x(l=!Uwb!V<4;z@1CmrDIA=x0AD<UPcI)R!E=AD6%LYrvIC+k$&jDSr^sgPDN8IN#zX8Q~@;tUj6I*+fhq7nfZz*V|U^^L2}yY"
    b"BS4{%8s$v(DSE9W~vh!}6>}*}sziX&-Om+3(x7sPz`BM_@-r)Yz#6@6^_+^{aXicpPsGwdN&_m*trj!`cUxd23;`9Y9oPog6Cj"
    b"<ziW5Z0zL^r~IgY;yk+vD&1tRfs|UCj-&b|Fa*TI<zYPTKAW9e1|rn#<rE<VBf7t=pq`B=io0X%eLn661rePlMdHKb3fh+c0Pd"
    b"B%s@y_|wJo`6m*o82d2AcL4HABUi>gIgJ>BJ`=~TZgq<PIZ6OxCpE~&iOJcOg1evkdwtTvV+4@yi6t5sOs%p<HNfgeS;4V|0^z"
    b"q|a8cN^=C%}uMbJ41*fiT;gUgvyu_O1=eSptt_D?V_W9Y)LYer{<OSS{t{TuYQFzAF~~313QC9P{Si-zy!sU51#K{VfD+ACmm1"
    b"I4FVEUCE78ajIv)xSy?;@z3R>ckyC(IY+Ae%<@}Z^p|N|i_6gYLD@Xj<s&qU;GFEIDgz8G2D<Spx?9{X737rY`L35A0N>S+4R>"
    b"24XSKkn~4kcYfBxW-RP<QgG2@f#?84qks1G|%7I?xIXL;uQ-x%03z6qf-awe9SflJ?%THxf8YsMlF91!)J32L#!17VQq<^<UJy"
    b"HE9ENe3iT0<+_mZ)E8)%bhU`t1Fp6~43J{gxiNd|?ZHDEG`2}{2@Fr2P|F6EjUA40$LWusm^$p;n$ZNoMi+o`QWrzjlp&f-V-N"
    b"1Ik!QyOZ7q9N5Z;0DNY&OPYx-(7US=3;pwBp}u_^&LE9{=V7l@hj9e<zk{;Fxxx=I>)`}<~OjdD%UW@bBD{N7m%&F$z)afK{@l"
    b"(}D?HN)O|4F5y`QlG`9>G$l;zfRKPlzXizkIl6Ef&E(B*>*pjb>6rK^_RgFHBo%ErT2I-nhn80DT_aBMi#2;OCoZR@>48&;mjR"
    b"Z9jv(T&azEwb&V^J$+?|MWyyv})H4FSb8J;=wp6_YqygJUl3$}<i|*;$CKLjiZkBomthmXlmDiU``<5&t-ZCq#XC+t|gX*lGr6"
    b"tlFmmOLnf|G1&x3MP?_J|X-a;X_>8Lt&teIV<K8_QwTu%%mZa;MXHMG?H}jC0jf?b$+Q!n{$KMux%Jce^f(X2=|gVUYA@U;t0~"
    b"X0?2FF3zeBf>*6PM*hYx+cg7Ii+~zM_2C>+Eow|)b~0fkO8fy{h>NdUz&xA$Sob;|{JZH5|2-iC0QwmtrUrGy&5mKn`_YA8l{a"
    b")^i=yoKvyv!f1Vycylot3!@0tnWKCeon?rqLzf>1eMS!G8H3o?Ow4?84u)R#UX#8Wx#Q8udHPDIj~^W0{vtDM+pTe+^;f}$;S)"
    b"^F_yIYxoG_ghS)!gKg!$7OBrFS)i84X%TLYE%gmGI?$%yA;bs#xzU?Vfber8w$eFfsM|+r#9?0k@Iv%2b$D$o+$L~=mka`+-^R"
    b"OKyVOtCzo*#{4T2hs=ORcou@wYGo(if4EBNBTCwHb1-*QBd2-hNrlkcc3L^Jc`atQePlul@jGxM&&bA_+g?R!M=D(*ME@c77KS"
    b"y)%I?kPSCp9X?d@oF%WeeQf#?JT^I#eAGg*~yB@7i;hRvBQ2T(u+uG-z-9s@Izr-}*t#-w6l!3CbBYxrU{!CC@Hk-2Bq%%1{HI"
    b"y*l7fS<oU*L)bB2Q}|2Y2h^k?jnZ|tPY8o{q(CO-c5x?6vTR6GFGC)%0nV~Tmp{Jk?Umn&V5nzO@6P&QK(rYVJO)sejD+Koqil"
    b"H-xyaQyISy|viG3wF+p~Q=5ZL!@l}p03RbJI0ak{A*Pkm6?pVm4Z0#UBl@rO`r8#qlnG2^Nk!G~)(N~%VH=!3~7u{(r}rc0*Gk"
    b"cvZyO<6?qGw+HH`UR2Pf2*DJ*$rg}U8)NHQe<RrK?Yg~m(z&^5@VUPTYsy0v)Z)w{#f%`zkDFrbk=ZIspU)tIy5O>n;4@kHd<0"
    b"X!c*Qc*9wt`(TO!wLm<O>NNGxdsI_7VQz|Qd8H997mAgt8$uq8rIXzUrHQlL!UK7~6tQAT4RUgZ>yRdb@mwVSVa8mxulypzG70"
    b"*)}tQQo15$RuT6(RJ=@ST0DYElxbEhRYj5H|;K)&mk`GdmhKM@%hOh21^5l>M$AU-Hkd$DN5KPX{<*?430Wc=%cy&G0K7Kq^}c"
    b"p}*-h=hmi3RiK_cYI>HN4)E^kDQBo6`9j)NMdN2`Y5~-*ZOOJeD)Iyz{n)+g$XugLAxC-@*|nQyyNzo9Y@q4vDtk9Iyx?;^){b"
    b"p@2+Uv4_9({=y(@8%;!-gfqtbp7Td_H|Rk_wvbu>%~SzwvbiFrS8$vYjSMk)VTS-y%0@8Z`r@a}n=R|zrTKsZR-rh0cS9M7y~8"
    b"`s&vRQ-CjFVW9-2*iOpFq0t_I=vlXxBh%wM%_z{tZg3-2BXna>X{S+L#I0iDePvlBFtG;oxsO4vyvSIpNeY=!>?lEb(|&f?2Nh"
    b"XB;C0$WslNii`Bayi)D_nyH(^J4Rq|r)TRBUqt6t^pUvN~IVA!ekK1t^Deh7DYA{<4AY~1lVSoXSxu>SAv7KqX0CO)|6?FI;WJ"
    b"QDr0x^JGV;iy6RE4v75>c81TUv-u4vb2><onscKN%aJgRAo?A?}C_7lLK27D@&~6?a4!V{vbN!BTO9Ksq3850N`7SyEd4yJ?hc"
    b"Guo-&F5gX~(C*~zXji@E8(YecQ84$jSsxNhbtJ76MyB=#$43k+Z3WF}l`Dcg5-fN2tIBIUNlG3t`w!YqZYX_EG~%nLZDkB1ln%"
    b"-RZTdk&uR6qTsG>7O%4vBzf04>ssWdk-uZ#nHvRTEyM~rd9xL`=i4dr{J&!_?8*{yvwcGPC&*-{&LL+35a_UP*L)V^9*=~_{d7"
    b"-Lmsj9qKsfurpso~6j+C53U!nWz@F3VV&rZ9pVX&<(vSB*8y@s3$A<&AI%QKg=QTu7y+?Z6&$aNb{>#4bQw6t48+#se178toM("
    b"<6gP1V>aR7+=lsf>H9Bxz+t34FfNY*^xQ;J%4spOlizn+GcXeIs*j@%$+OPo(+bX$`bQIH~+FfOdlM@Gz7bmYs^Fzt@+ey4?ux"
    b"u%!|7ty;QbE=3-_wCZcjrMjMV%GvV~2In)3*m4)r3>^`5aYQ)-hVYO}}!Y9lXS4<em);pH#YDB-{t*wo>lZz!@8!P+`m11QUQD"
    b"VTT1_Y*oANKK~|o%3dBrQO^1hh+2HWB+fg(Xy+952W1?#M81i5$R=!*aI(!0RtLq{a1!#ncUeCkZuh+Tb$n_OL`X-}*8P+1OdH"
    b"8VQJ3bb@?dNxyml^#WA{70b}{g#iur8r{e_}ZqlH3R6N~HGGeX*JoSO-*7clnZ(YZ%Ge<cJyrH|~j@D&##qOsWLF6(v0Sw}hnk"
    b"#IoB-^L-HqUGp)$CfypT}!43z4dkD!p$t#tmO7^%pTFm)KaZR?JQd_HzC1t7Ssw+RR%w;-wAktAPRemlW~1YctKTl)FFr3ov#u"
    b"NhR~rEMfQyM$j(HSZs33${A2)6StKwb$Xv(nkoiIXxci>vV;R-=R1fhmrPbZ6muauuAX;EE+t{aF1yucty^KadB<77PYBCr*I-"
    b"+G(TwKHc@>b^`TDwY+!W(1oe3m;<!BUP+l%x4pjaWST?htX=ONY+!NYcicb|y@6^!{pyhEP^-#%;Pl7O55cRD5%F%;z~f77`aQ"
    b"*%jDnfpZ^rUUT=O8(W?43{N@~(Jlg~{ju)BoL=#R@M(KAbKtdP#J9Ybze#zH^M`=Er&Tdac4}i}2spd#f<^G%bGwk^ghHNbpHC"
    b"i}H_xY^=1z1lnFiES`ab47{&gwM>sQZVB0Pc|8g1+;5*QHmPrQ)Wna0yJm6<KlK=yWL<nk8Q>@E68|8vy9!Suqpmw+%sQdG~FV"
    b"O&rdlSc_4jz4ge0(HyUkIs4bHone5;)JB-&ry_Nix`27@%2O*Wq|4?V5iY%-!T5wUp2+JG_Gzrwm4P22phMSw2Zwy21h6gJ6`|"
    b"0sY7@9f`HPVb^O*UlIx@|az2TYY_;YowT_aAe}BVa@ge4@>BoPS8dkK_VYDW+#?Ec~-x_Kbeqp^m%Sw1F_*Edh9Xl**_;n)p+u"
    b"?aE7iwJt&E7AbB<JbG*{!k~U=AEl_B9}Otx5|>YEv9TqlFucIWL;!8ls65h@fX{qq4go2Zr5UCC{7W_0=a94A+rcU+3T%f>Ko|"
    b"0bRxNhOaSxEHQ<6@a^dJHFkdfAf_QGG4ZY9KjrZK)yV5>p<Z#X{E06DeYZEgCw<V^)`e&C*t?ik)-Q$(f&Q#QD_WJWgW_9vSEx"
    b"`rtBU)mmm!>jYtC1RT!)y;4{47&Itbs@+c2Y?Rj%gPQB{O2&$%_*0A+B@pherAxlG%K)-i+s*}+YtF5UFzB!v7MIFDa-<zkpp*"
    b"Zh*A*pXk`lB+Gcxu^Dh+q$9uzzz85{Kg7$&RX|(@cXYqc``l>wXbt#84vI22p!tE=_5=I&f);}Fmu*w;Ev5Eth4I&s?%}Me?~R"
    b"FI}nJ-an!d^B3r9{uG*HF{*_`^pS_Dfqe-!|<cXd9*hv;|=SnGCq&UQbX6+!k)VcC&u<gKTofB5>q-Qu32dzsnT7wUHqZdtikb"
    b"mUsP=OK%E{@7$&prOvo#N1Bd)n!{@`2i|AnMm}UyM5Y#Ta3@fba7c4GcbfyA>L>*Z>^W3}4%VqVq+bT4v^TY%55sDP`$db0vvq"
    b"IX8weK(*$z8wrL%jwW8U)UAVuUIBjqL!3~UU^cZo8k-PGpK#-T-C(==n*ZP@%Hgr0;EyrZ!TUaI3f^+pu3wFg&%@^x@3zz(%ZY"
    b"j2o~fDTcoiYUeY}3pS+fE$dpoT%d+&ks=lw9-1>Sk70u*Gk_QA=ss^|wEg9h4HqFw#CYAAP0=m2@;;*xTM5!;X8#w{QWx@oB-&"
    b"(SuPIxhn}c5Oqpt5yz2snwNn)djMX6Tx;(_F!P0_VLzd0LX(MIvbriB5~?H<~BIpChOcX-Yvw@^&z)x&Dd7ar?>+J{PtMB_AFM"
    b"f6>VQR+7#BIUs?<bU}CGBxn@oHnGaPN-iblkMaau*gt0Q+%IgP_t|Ac21Lj)dHB-ZF+(c)+nu<c_c-s0f2ABCEUih&4Vc>_d?_"
    b"m{I&KO!T26|rB?<rP&^^V(^-y;RjGQN(@ep=X#^=)9{c-HUn+uT;HUSZ*C4{1*)bt3*zW=4%qadw=hs40e`=_24$Q2vw~wQ81h"
    b"_JFubrMkDw((sn$UZ4=TFXpjOwy;>c>rTc>k!vxqt24R^N}fIOxSqb9#;YcL_ZZ=d{RntEU=9nEZx570ok{hjxMwe!ojyp39EV"
    b"hTdn_%=X8q<DskFuy)mGaZrn|o;k>54K{YpN!fwVkUhZfb?^sa3r<8f-un$x3p;UwQi82|avoMlrVrA(I7yvp>YOTIeW(g2U@s"
    b"lHB>VsRngu6j*Ie4}GfWKv6#(kdagN~Eg^DqmBty1qOzDmCj1pn)9J*ty~hZjf3a&8!jZ%X&rI)U#|hir)8?S6qy^V@enX*G-h"
    b"=-r24odSQJ$FEl;_03EMzfF702rfa@f|6yj8Mig`i+q0)R&pmjhSIh=x)TU8)RmY~okSndy3?qmy8G(HEGLyCQzRR7_uaQb~^R"
    b"EvtpzCWgQ53zi_Sgnr9a~x)s5~Mt<mzO|&Y0?40pRXgn+J1PI;LanPAP7|RTI@}D`uxAw;|1nThAUugK(f%HZ^J$7WD6<_Sx4K"
    b"@Vaq?^p|L}?2gL5j_Sl`2OR#Zde3}7{k|IIn5Cv($7sFlgL})j6o560lC8hB(g&UYN=ee!>3SE@CURIo`9Bv}9!je-;A_^#9s4"
    b"VhCcEnCtnoH5SuB?y4<Xef0xov=Y@4k|o#FN&#Pinqe{P>=0PU)#w_~o_Uz9muOQI0YpX64C4GH=I2Ax=C+)cxL{TuoHQ}<z(3"
    b"j9tXuFc>%=*zp>gWGn6cbBt*`Kc`fwZmPovU{ZyAAyN~$2^;{uk#vIfbIW|_TVr-7Ta^rZPbl`XbXU;joH!PGAhH{L}-MAr}R|"
    b"55~ZP=CD@Q!|52`Nw_BebUdI%EJ5=kw(;6=<f4yzAkNRbqRmqfHQ;ZBvNBG@?f4C_bIX3p-nY;6VtE)ZNp0#mZjTzhLfeRR&Eq"
    b"W2h&bruKoqdOaX<1wizU(#@>r0P$lh5yt^wkCJ&<*pbgvR<dZN6fcy!$!p$O>5mBd!k6t=n7);M+N)J={)5tol<vVS<(2{p=-V"
    b"&fd$fzp&4!yn^RQ2_P~+r)2@CI_?r-5dN^xBI&rXn;fBCGKSY8hCbBB5Iw(KH|V1yLTYo0Uu~y3=QQqS{cguL^r|H~pyS(qpKZ"
    b"{o(9WMZh=~Ws*AaA}R@IsrJzVO4Iu#$G_gP&+<LK%dxtO^fnj96RaZa_cEyT_lC|4vK6DCHHh8#g&uQ&R1CIg@UuReZx$i#4OB"
    b"}r92saau`N9Sc7SkvWKcRWEV7fp)yDhK<nM`j)xK5cPc_y=}JM*xXSM?26&?k$oPmoIp=6UddwwbmsUt#5!V{47nTrw0)Q2eYS"
    b"&IqS4i^%}9gJ#GJnPja{Ds0)r!9lzO$UR;!3BS1O}l{eZ`QLKTr3`_1E&UI}Gwjqc*$Xx7@;8aJR7XiiBXYy@ETP?9_d%GRY`p"
    b"K{U)9A`ow8#=9s0TKd@2%1U<$U#X{@NK3u<YUWt9%Dn*2m83H!E#l^<!(?dfzUA*^W_1drRIpc;G~wwRoxmgh5RGIZ=q($fVb^"
    b"H>^shL{$;zPQ(e<K$J=JHiZNRXCrp-jREkdO?&<~`QWN7;jN=Gt1VgP1c?>ceA);y*Q0F<+QV~u#Fqm$P3L>dKHEMOU=71bKSZ"
    b"1Q36=f%?J=ChqFBt_Z}!;Jv1heZs_`pIr2c*?-0wI{)?l6R^?R6vY2&GEdbCTtG()5x>xaq2L7#LH>02(R#nY()ZQof)O?5YBd"
    b")0<>d&Y5or0Rk8skG01YTpieILxo3ncIOojf3iwbK*!dH2pdjj`e;|=0+p^2&D7sTpjps4&fiTj$Q(Eah1RF$O*>OS~Xb1nyLl"
    b"YS5dyfs!2L(PE%fl&XqX(IP>>7nX{(qYx|wfp0-aVM&CX?k)P+e=U5&zQCMMD2ZuRp>b`*E&1OTCSDgcyT>^#wv4dWfg(Voawn"
    b"6P3omo`bh`D!rl*V_Ja|wkvd2ik|`I;RxSKVFv1Hw}WcD1GLaDTQfI;J!FoW}p(G?a7G13!~5yB*JtaA0j>^s+6@|Kg=T`T+&%"
    b"F#(f;uIpyZ4)o}R2;x#ro1cu}1K0q*?!PIIHvS*V<_H@l)0A#ng6Q3oxhH!cO=<ca#J#oc%|Xx2seCnM_5{7UsMhkY8jH?`Jkc"
    b"3Chb+(Z_rVfB&kLhS>gb7xGxMxatU5(}xZ-uTb~(p)3E9=ygQM@wTG5*%X{#&JTau(8Q4L(DurPVr&b~z>-1oq4yY}?kd%ISjH"
    b"JK{3@i*SPeCb-i;)lu$c`Mg+8A@iG)}LiNoz$hWGkiK^{-%L@JC&*f<v%fi&(%>P<m?9mcAA3?9R_Y+sNDSD^oNeJS2QnbkYq*"
    b"+P)UD#ZR1!tX+yHd*YLZ#<F1y9SA8WN_Rj9k{5d+{?x~lbvyD4H%;)Qj1%FY4$ip1H-`7G@e4ikoPRr3$fk2-X*J)AQoxz~F3r"
    b"|7RShb?5)Sekwo9B#{<Ybm<{RZT!P$IM=)lt3hjNZ|Zdgv;Cz0GM>jot&dSjYHF<)i=Sl*eaw_I9dM?e6QF_ia)pzSiBD5Z6;@"
    b"`R1{Bin+PZ=#b;-e98HA2%qK*62a>50%Sh`OaUVfRt+yG;Z@ihh4{5~I{W45YHaeeUC#PP?CCsDM<I~cz?jH4JE)YX&n#1fX)f"
    b"+=Rp;;Cqd`~UM%&NGS0%O1AGxWXe+`7Pp)Q^d2JbZCIl8w|b8grzMx4%=RHT9Ys5OF8>MduDF3C8j`Ys;Zgzf4eN6kN3>sjSi5"
    b"0SezBwtsnU1}bMqL@_l?NRBJU>7O!;<{+wp2xXKz9=<1u*txGPi5rwHmF-dJ)fBTPb8f~0~8d#y%;*V_&7R&GjElMMqFh~sDHn"
    b"Tzg?YZV_TiNHq~(gRXc5pqlK=L9R*fvq;AI&`uKG!3ey@k0Z?W9D7?lpp**IJVHutCaW*m>)$odo_2{;^-`bA;>g(dZJ&m)~*w"
    b"t3ZS+(51?FP3x)^oRx<RXm7I&pvnCVb%mbAs=xnV+>`IXn2OMp9QPtEkb;!JEyInRcd5`{+7|N5?yMmS2%D;hh8nnsRPQu5o%b"
    b"EcjG6M$whrEPVyfV7WT4)E0dps|NJ{svRQ+awe8Uf-OfcI_j2FNqpH(q?S5$v%|hY+yh`!kk_~aphojC6J~T)I5J#Sc1t`@5Lr"
    b"E*fVpxSq{i~lS3PL?l6oa|<wkHQDRW%v#bb0ZrV{PmFgtUfw?+kWPfc%><ke*|YOa+cX6vhM_`<dYNuI6afxCW98-R~zeP_6S)"
    b"*eh?yW6vFTa=?jT?ues4MR8^#3Y#(HD7C4^D!FIx@9`!xMQR&97#db)md<|1!t9>@{psWh0EULPw`X|!7~ODU75C|rOXiB>$x3"
    b"Swff&Oz;d#^9T421)rR%e`li%5Pki+htz-LJsyuTK2m{~o?W78l>BvdlGc6;K%1`uS%Xw^LGT?jrxL#k8s}38eu)c{PK1xZ>MK"
    b"793)jU#1vScy6OA2&@UC3VvpVTnK{t|&?B!F$(;cez!CoA%XVSp&NHB>2*-<rH~@8aSwF-V5SGk8_BOO<O_S^F?YJwks4w>T@3"
    b"cjBvXMJ9jv{&tla4TxfA$8UAU)Sjk!Z__QBtXJ;^VYW5i%ZrhN-0HDnYDwP3+bYx6I0eAQv#+Mkh1O)tR-#V#tnQXLhl;EgTW#"
    b"y0t6a^YD_-poJN<jTanq*sR9IS-jsDaLxLhN9YJ1*$2W$t<wI@Ne8?4DY%HKCK@+OLTn|WUqkQ(ibX1BnLbvn3V6iP@+DU^b_y"
    b"8~ZkMIef2{K(&+GZ2t6Uy04i-}>`5<La@tufQrPksqTzS)J92%;8KUl(*N}v0OeApLbLPMv^hKpuvZ{4?0qKl)Vi5DDeS5(Rjg"
    b"Qc4CRslPx11#fiXr^mo81n<=!)$%DNQVF?aOo$U=eL`j_t)!CE4z~exi+L*CpDZ^`aT6&9}w#B}E{`Hx@ZAw456>1bV&_?N$hs"
    b"vJ!E&yL1t7(Ocp0W-XJYIEpYPX0)K7Y;&Zg0fO^%=0+uT3b0lb_`*AERTak8LFeey~^RYDv%Q8e;059{5?ih~~yd=gD8`LG((v"
    b"uTUGBYFlGC9P2&iZk6;q|L_mZzD`A9DMN*X`p{k_@n(K?)oNOL#EpY3xfsD`xGJ}|=NADIR(S!%n%Q<HRc%4dV^d!0wy*t?3EL"
    b"^!tHIvGVmjlbV~pD)b!2o^t?frL?{iNACSmFP$WF|p%6V<xGF(SFmB-tOCcG~_m{}PLO1)8(4z-)X6t0aEzOE__c+7s==X;>kW"
    b"L?|1X?1$*+j8rz6_X#<K>WH77&_py%^Ga(!3AH<<uK`MGovbds>$TnhAyrq!FCv5O|9DYa9gx8tNOc|(gP~^;+2{1Ml?T7Fa0%"
    b";zN+zAJ!V-LV=M66wFLmx)1>-3({K&UD-A;b(6*}OnE}ELinm$eeF2oc_tmnxE6pCzVfpbIKKSJPHvnC8;o!swKkGpBl3w>5Gs"
    b"toW3Vn4eGp894PtR4G94V59tghaV=Pev*QcpiW+1cB%sbzc%(x`fh#6`sq{e6+%9HZPJq#w9ud}$oP6}VIkI||14HJc^>*7M$!"
    b"BQ7Bwo6xyMV2`Wb$X9_AB_5wteYt;XYz)tZCD|VJDu7@#_*avIy6fxjby685YL6oL;2QPXf7?*GOJx~<y#y56x4hc7?eq`S!ob"
    b"3dkU|Tm#<Kimjt>6)`QXJCWp_~owrtz2aCH%Kdo)4Eg>+^pK=G3MKIErg#nEpMb1ViCv(uDBw+a_)rKcCb3;n8q7)t(itX8LQg"
    b"51cAtZwQjPIy!qC$n&c!_(=2D!z`CBqQn|`*ujr^5##>+JCrum7eqBFjUwfNbS1qaPMOevvR*ow#{8J6$>t@f6YRDZ6Pdijs4!"
    b"~=)|)1_TcBC8DLZkRojAl8?xX4t2z4Dt~6>D<u(CG=Y}F#Q)jM*3O;{7LnS&=x0W@;7TorZs;Zif=!8SO&OI-Abn3)|n6tXZFj"
    b"2&=me+{o3AROO+4QuCR-odp{hpddcC=k1KwVIPKuWr^lU5!lSsiEzRAs9ZyR@fo&9J{pF5fCt<l1!hLe0^hdgGzkXybMoNoP6z"
    b">r_g1d#qv$HQ5Ec!t0{2nsnVYHo@j3>wW7pF_1YcQo3p})oDJRSwu_QsjhRUJXoq%8+^ru)vp_<sg>wco@o7b%qQT4%748!N<i"
    b"F7xA-tKB)>bYV=EHMzA)~0;Qdp*7(iXXnbd~IthvQsF(!_8+Of=eY9mY4dw(@rtOd|p%Yg#8+EsU<|7{-!twyDKD>LL#up0D#j"
    b"6Fx^r&jv^@2-H1?DgKVOASzyW8^Ey91J{3UTXh#@*k@LE>+y$jE+W^oe`2UQ<ZNYU^5PYb;{#SlJ10CD-Wqf4)bX+t;&#*QIUM"
    b"iOJU*W)CbVOs45u-+s}4q&XS@NvzZQhB(S2}uC5jC+G8=fuUU#9oY_HiRaJ2ezdQOFjEC7VIzUnhtKrI1;Vab?uyK}605s$jM@"
    b"OlrJ3F9raL;I*ysE1sATe!gT-yMs69ssu?UwP~X6ws^MzaH$qbfU!8Fs9S$$HeB+>UCONtM@ewWG{02kKKzXyYFqD?fs3b$YWg"
    b"uC*?{YQ|oHq;i9BumeT@)kzC<LF;wbd>bk=p60(yG-aC2vp|qAH<M~u8sB9fsrE#i`RtiN#kh~Yb+ewU>(z4@dqVST$`_>s_un"
    b"?`0ju9xIg;#9+Et5)Uaq}GQDX>6U%Vu|rgpi_U$xq1V0OF%2NP6-a#^;w*#o&kh}5t^o54x!NW|s`cMIVA*rRVLB09n7sqbT%H"
    b"qPb)tY7xzpKow?lzz498?mQ%?(k=xEHORy_H=g4KdH_??y#qJ2|XierebI|$3=^MYtg#ubK@AVt*G%{j*Vka+k^ZYNN4}Z5iws"
    b"meaUT9a};<TZN+w{59?K;A^X*t%AwAu0HdbPg}OScrh@XxjxyC%?}++YH}AsFbDJ=!_@Ane=@%$)E7#czo={Zd%Np-7c-0;Sg{"
    b"@AWoMIZjIz3_gZy#4J+UDBO3+I+kdqW$j(kv_hI?!qoOLNi)<b;E*Tsg_8xOR0g4Y&i{LwtCOrl}XlCM_LTiB@&<a?X#rEr<T?"
    b"x4d?d(Lu_lV%;^M{N44QLCvH7>vRWwHGQ-1*p2d0mxp?flQpi64gCsQde9vs4^qDVv##x|Xl^s6WSIT4Z4zV{Eh5d(NYH@pb;S"
    b"F<$De%Lm>PWhHxL>q0IQ-S)x0-nv-V#gKr^Vnj&9a7bnbIaQB;$mf=_|CE}@X(TgM>;CsE)llZmPOwf!ByZ491rYLuFdV>3FbS"
    b"A|A2hJ{#nRdadipl2N}sw+Ns1|WC*s*W)hO}Et9g<0>DJ9}>K0!HASoz(c~0$QtIr<19ZFIH)=-u%M&&;8cOVz60GY=i|6CKY*"
    b"S?CjCbxYj!TwHp-1@3xETLBU4hEI(q_UsY?z@HQj48T5$MS5c;|y}!yyxH}FDF}#+igf~}PB&)4f4ePhw@u0bOt<~I>?p)<P6H"
    b"~PFRmw5@ZW`FJ#|(G0O|92yBJvE$tExMk9XvqOj`UZXXvyEz5lg70KT;6{O&Ys%&lS0^znNgjgB_=h0REQXQ!i7QA4ozO!o2{z"
    b">^4g`>F`BqN_lvoh^Hd!THJ9fvd9nFNOk0AwbbShcESbQsBg7@q_GC*g+QU(IihiZxgc6ghB0X0s}q~*E)^x+$#qqP4d^lCqsN"
    b"wPMIULjo@>o<>NA`$(_PPW(p7a-ScRQR1D!&Az?VBa6%?YoI$G<u#eyJ~w^2}QrS^4mTL3&n6p}6I#e;T90YazU0^}tBs|xYc("
    b"`b%(P_c=sSm>h*1T_r5dG<S0D-Vr#Ee^EFv3tah+MaEl;`#o~t6Oyx;aSzNtc7IoJbECuFuL`qRR~ta*<8{tT=na#xc5*)b7w="
    b"fLw$Kj#2pf6Lp}Nsv_u5W^H!4USly+$&#I0u$gd9G(qaTSjEd`Ud}fVno+^sk0s2fCEP0fknc`Guw#?^RbY@$yJ!l1l>%zBYb~"
    b"KVvdK^LC67HYUr-~8sXYoo-xg>Hb_+gvGznvrUukNgDnqhTypzI_JDQHdhYMqTm53s1&>$7Wnb8~Vp?9^*nv>!C{Q|^mj%@<0|"
    b"vkICYnsdsl$r+-Ce=rHoc2Tr&AI(%PyxWw7T1SF_woy_CFtU8zN;nAyh3L`hslG@&xW6sWx;?5F`b|MF>udynsL9Ie@P^s$?6)"
    b"U=Vs~ckzvw*<$<hF^No%xo^we1GaY1>H)?y3^vm56vU?2CMx^8{~qd8fKEOC!0V5IV^UB@0{lf>vVc9kq)R_`Nc;i6e?HK|2?r"
    b"aKL@MM`IPh`t6pv<5*?b_7u&o<J>rhrhd{4i(BhhxH>I#e78i^a*i0tDw%hEGnuctC|P)_my(}GQ=|UK`0X)3$QYE88wC|&%B5"
    b"eQvB$^;f9o}9)+hZY|=QhVHEalgK=-3qt*jYcs{_~Z;b*Rbvf5FdU(Nh`TzoFg;l10tFo9zU8b2Fdga>{{cHxv5~zMMvuxk1gO"
    b"Gk5XWZoLsCC7qn!7r&gl8S~%*Pi)F^5=uU4<A%Ez?M4*@@}OX#tcid-?^;Dk7`9b7VUy@IziVGr<YsJ*!hSHP8CJ>h%-JEmVH9"
    b"-UtosiO#dN3?LIYH(TjKmy5d5<Jxg&p_ohTOz7wjy@6lr2a}>K2g4bu2;lIyP6W2D@M<X{A|-W`;oLR%LEmBBep_INX|6}LSDu"
    b"F5*r9e}w}w|G9G#nDK>Y_d17|<n1#Jbjv15?RcXd8!$95j_T6OPRluaya6BKS}X2;lbJk<uP9<5JjPMg7E+!yxi+vDpuEBE2ab"
    b"k@a$Lj!_!nY#pU9e=3%^fxk9e^68A+qSI6?|daK=9h_>uR0f>%;qK#>K-MWuy1}!0i)%uz1dkkczuHI;`&k+MOtV4Age*G`p6e"
    b"p=VEK;xfFtjW>Q#5iF)k0UAA3jo}1=^fI{_$ZeO^QPNS*G-9dv!>1>au@}yXKI>qn0?r@ZmEs;rVVCX38Q_%`$to&kaA{9b8U#"
    b"sq6RSgGo!<cLN{oAViP1AaI)pu<>=F)lF=*r_YJI@fzpN50(AK6bCHAtFgn_r$5CpP+DG!Dun57yXb7q*H+wE^tQh>g$M9_v0~"
    b"MzjtZU7a+dmyS%8zE@Q(<SIy2|A2nm;FV&HO$dVLF*~|mi=>Rmrx{s?_HyT3cH4aFL%LB@DbtAzeileQifrzA3)~1tMNZ-uxg9"
    b"3iYWKz%u0QdchQPxg@NLtz<GN73bxncIJs+>mB}E#+i-WX#|5U~{AbXZ-gLSi*nXw;*WV8D%Cl#x$+?ivKSlc77W|1`gJUnpAZ"
    b"MDQ6&VwB<ZH@Zwm*fY=T}4kz_43g0C6u(FB<cTyS%tg-Ds=!D6#ru!LGe}I5y3mb2%hy<w>V67w2IXNc^faEMh4WoQR7p;z1>O"
    b"84V{u%gE(FUhu`lK2mZGU3%q=On|VIZ)*sGZgeL=wzQ$<OCktfM!m7<2etP98{3s8YB~VJ=jE6y>$Y@7f3o`Z933Vs{$ae*)S{"
    b"9dFikS5lBCLlp{(Q3sXvUl+_Mdy&2pJNWocG$|o2$b^Cd`u-*uJW|>Xk@Crkw_5l3bz~SjP$ZbUJ#6pf%)5|K{2@t)1+wg`x7P"
    b"ftTKqk!;6P-(+-c#x&#F6Je`Bne`}aql<V9>;{9Yshz5^&{0k4@mD1tV1pX&N(b<PkL|uH9Cabh&313K@}JQeY*AM4AVBX_UO5"
    b"nZKpVPPQ{LBqejR<Ny!%Y70JE7#a}|~CJnGY?Y-WUJB@#Ncj?x~nsH6-Ve?4(_rXEij%*CH(ZB8E6Iim`oofud7J=jqZ7pQhh0"
    b"|4oq|0&RCwc0Ro`OQ^h<z}hC_NPd;!sZ`+3ZAzig1@ewlKu6II4kHF50;+&SX~q@Gh@#ap)fJ${ANqUPw#m<L#byQPXC-6lOcV"
    b"3YdVY_S}ce!hR#4K+{~woa*eC1biPY_(YU%-N4c3hYs$BdmsNe4B1UeGIJP<5<Xe4Br5XE=Ug(};uApPmRJ?RnQp!A^>pOnJtd"
    b"y84hVV@hd;OWm0nkTjkVjQEvxYjT3$3?j-I&z0voDzU!mBWOJHTn}x$G<+_*hXyCvv%quXcS|Yrh)B8gus66rvK1W?kD-zcPxG"
    b"S$GNS;1eS5Q9ctPD>FZM07;m<kdjt;2tP7$<Jg?2dT!O>4<n3T5Y1`lly7_IyJ>dTWbZ4+jraT=mEasb{}m6bwg?uK$w&T?)*4"
    b"!ZLfj64UQm(j`je2GGd0j{tNRn+m#uOBmFED!UBI6;u)8|N27LDZje>e+$G>&RAVo{9KA$aAmV9=UbhUth{!gumo!D6lIHLH-d"
    b"(ITmVaJr}YYM3y&<A(<y*0|&mgrQ9m_E2@72vO$hrabNo?xi6$q3KnRl~W?c9ZKu(Iv4R)yXy<d#+B#=8G`))mSRQ=_U-QirTR"
    b"H?e8=?O0}gj-qW?dJ??Jv4h)6q^UO-AQ%s5VY__4)deDEdwrmiyiyP#%O)gkd?c7Z~$W_jc+Nr%TE_(a>sRtH~qS161CqGeDVM"
    b"K~o;Pb#JbfS1J90u52bYfj+E!1U`{-S8sSbI9NE&)39rWg+@c<Z@sYVdVmL`M&_>+f0ME^aCMVR-Z&WmHyV3&)#^1;tZIan-G%"
    b"cfz`a4`lgHL@ub2<tX2!#eDTE#K1%XuJ-!0FjG34K<&9tCUC$oTunrgW4n^c4(_Ywv6WhlI+v?eI|<K9@mGSrHfGb=)$w0H^S$"
    b"^yy^^uo@)yOcZ_3xI5CBOvMz%Wo62a)a?NoX{1ED+F;cf}R`D%3@EKsc8Il8y24ErDF#jCv*zO8g2P6=eRxmzT}+_L);tqL_6W"
    b"eoZ5{P2HTum}iW%fD;SN~=CVc{-}f6%Gic1iiCHk@^uQ9@gbxSq1;_K5Jvhb{AoK3Mdzm(rDlItnud_Lci+x`E<aRUvAIHX606"
    b"by40Cj-&X0#tmQepHl97S@vXHeUS!XJdLy^$BiAg^L0em*?f4=e_~-^+N^v2zO6$?V0<!2?GUImW#>En_E5xWL%vUBY8m&~5BN"
    b"l6Ql-{CHXI-3FfiUFk(0egjVlj6I&agk{J4IZzm}Nrg^v_P=CW0>B{%m{vyR!l=`hb=wt1P>xGd%%>ICigzDkQ=6j-TDs`~f@M"
    b"l)Su7I3B0O+n{3y^=Nau#I&}XVE<Q9OsM&6$B<Kldg3r52fxd>Gx_sbHI3BZ>$p+EHhYO8pK0IRMxhEfw2HfK8b5P>YfN0}i8*"
    b"cW_6Aqq`|)bLahs0nt-D5R%l&jV-)g&n-t7UEcTh4Cfo>pTW!>w(J-(6ASaW1<I7Sx8=l48G(+BE&U;fpP5=IkF-vh`gULd7j9"
    b"X#->9#3L;nsJ0-`*llMB^}+yZ&6Thq}+zL;P3ZmMBPn)KI+D33T|hI@=FqbrV-D-J%IEAD?Hmgv8<KK7E~hCvgYb^4H~*q*ZFS"
    b"?2WNq8Gj9+*J7@&X_Ux{wT#*JAg<c@Ow_S9yR2{LU;X!0vk2laP?GN_;-J~AXW;5C$30m~(M`6Ju)kFZJ6?^T()?<%p7#%8iYw"
    b"Ue{W+l}LVPz5he+Umyv(b9u?Dz{~K{`REb3d+qw^RZ@^S7)Y4EQ?zoA`30ZFiC!<C?oO=Wbc*@i#uI6#I@DSOw#q$jsajcV`Wy"
    b"q+M+o&`6fJLh0TGXZUo9m`A-+VUKXbE%1J7P4{#xZ};QfxonH!?}g2;x~=h48w7}9rmKiv>>%DwF<i}iwR!n{P#SLQbqBNoNEH"
    b"clnWY(GT}^htF2nId>~{W9O=_X(r%YfSm0zeUQl!7%W^3VB8@pBqjE&U*&kL^dltpUP(|9@nX<J!2hnr0OWf{hNe4PjI+a6y>G"
    b"p76|8G8pXzwKkyd8E*C_1vSAT(v#7S!WHCJ)o-!siQV%wPE0-cvV5cwrJaZz*UN;7AdF<_N>L(w=EM!C!kkwAZ|h=I7j+yxEK="
    b"2s_S_DR=se#ZQX3mW6sH%LqDG1Xso5Kv~W7)uk?GJ>>y@IuA3Ro{au`={@?7@{Gb0fxc?^@@3B1Ry9b=`c*XN;e6TSz-a8>SZ>"
    b"AZvC&vBE#MP@M&0E(>17u1Nu8z3#xI2~9JMHkmtD}wuZ!@2mNyBm8GI!X-7|~T%HQbc14plCg_0d7MhXvP$l=f8XgtJfW`VaDO"
    b"Tcw7oqs^ncw&nzMf7Fxu=xi!{-*c0c3;q&rDBo(^Oo&=SW9_Du4z3AVp+*U-uFNoC!%~kL#aCSS;dJ2KaofAa!Le!DvljSY(N3"
    b"tI(~lZOa~G489RT~U(M~sXa#szO>C<H2I@dY`m2rEz+G0aGJIh_`P`eICEejj6_qG?NVjmr^=o?G3FzdzSn0jR3(-H$4w0-R<M"
    b"hq5a&v(&-vK)NKXNxuvWrKEAV;+p$*mSqx=uGTu53i<y=P*JF2UUBk2!R~3C%megwn6V6BY=~yvn41hYrZ||E{o=6Qe)*PUx#R"
    b"LtM_k6&z&agz%oP^InwJcEAC~LqX<}?>1eH+-&q%&+BsN6c^w8Z*{B5*I*#t?^g=zuvLd9wV0=}sZ7Mq=<2y^)XB;vNT3#)|M>"
    b"|G)HuC8EJ}RQS>VE0e!nmD<d)ZySs}oZ`Lzp;hs_K5)V)(FnRBYQUj!p|l@-E}GzLQe8icHovEf-tsAHiCC?@6N5t^MI@YvT62"
    b"N?FxDRV=o7T=_1=;N5xiaEH5NY|b*FO~1o#>uC9{X>>kTa<GS-cYK<bO#Qn|;nwdTYqMjKXZeP9zVq23h*Fzl&%G^Me^oPqJa2"
    b"RmhrU|YE90a*Tz9N$3S;%gHXY|SL2r20@Ur&8Q0i@g3Ux!9L`|IAGUe)N^Ar4@qu!XmHW|%oD>~3gb1e;|maD#7T=k56JL=8RZ"
    b"3qEvqvK^0{LC$At<w&1qj!kb0qRCu6;;5K_$^@IvY3yO!^;V@WSj#mIXZ~57O%(M(MW`Pd=E;6d?-b#GY3s#*0Gn}V~RT(V$}7"
    b"opwm}=hTfS{Ia^PCnUueUoI=WAI<Rr4No{`QY%bDa)8=xsCh4@;CWIu!*DShIA1|_S_8YZ4peCAiYx=kPF-+O-r|o(?6d8R7(~"
    b")S2glL(2eCiem8z@}1#B7HHogcM=J(2cFyS#hUY)7|sS)p{Wh``lF5!}0B0}Fi4O(xXTQonN&nT6EIri90?44bCpeCB~aR_$gS"
    b"vp=I!tTp!N{D4kMQTCoZ_T9Zgvb(>U5e7TNbcd`-6SFp*JZeE6^6#Suy*b?NO=98!3k{Gah(h;=N3wj-#s1eIc)-xU4v6Oi!cV"
    b"bH8NyymwT85ka^L)v(aY7qpm*L{595YC^4pl*JxfC3VAUzIMQ(nHS5K=|%RIF*i)<938cS5#^45g6B>IP__$cS0QUUz3dgIgH)"
    b"@#;4leafl_pmxf0O+-bzh3k}5;PrHQq9qp!0j$~ZS77AZ;Yqb2AzcXnQ1HoHr$EIV|K7ndw?%B?o)rAs!q`t@3{$@2(k9bWYFL"
    b"CnPj!Aq>T*cgju3rTc8Z5ex;W@vjfVivnV}6`(uygAywf;Hg}IyUz2YZ3zh>UvFB|#NVT;Xq8@MEXlYE0#Dl#{)Ulf|jcPqNj4"
    b"0WD6j*!w_aS9XLs>J^-cX=-80FDf$$GM0sx0NM!n?j#Z&e~SX*N;Q0iY^{&%zkxW%S?d4C;R}JCVA%?oVqFh?3_&xs5iE%1G;p"
    b")Ar0}mjc>2<@41up<}y2jh{mQtabRgr@kKrs5b5RxXLQrJao7{cME;&b9dE>w4&M89pXmsnib<7HMS#*P(HOtp~f@1>Hv+Hnew"
    b"(;mt0Dr2_QtXt47lfuw^6@29AM$oMRN>?VCP(mWkuDT~{*rV%=rBj6bs2)0X$B+NaE*+AjXf!<V7e3w`ZzUL8tz)t>FO?^OgE%"
    b"u2P{h_O0O7%cW-Cs5DTLu&4xNkx?`g?=X5blRR-5dRpib^c}DKlJvV$~TdE?(R#PFh#$K113CH2=!<zX}r~(12f#+$Og=}dP!w"
    b"bfC>m*j7iLxQ1)Tk0q`mbFk8c@f>eP=?P)4P6P>A%Ym8nykzS5uk4oS8ATY5kM!NS@Iv~Jy%$4%Llymwb{icqZH@Ky0l-=9YrD"
    b"1~UxxPCGqYXWb=C-+Hz=m)0wxl@sYR$*>qC2%&vmHqB7-iT}U-gGlrlSj1MI4k_)}n6fU#rArKyu!j{y>?j{38TzFH5J=G_6M+"
    b"ew7bFATANw=AF3VSG`cy*6mwZs`k6o3qUv5tced;^%_^kt17l@JAk$MK#5q_?OFjCYgGlBK56HOP+JkrtUAG)H2!p|(^)m-Qx#"
    b"4{*a)v#EpRrCjSgD6z8&*Xc}Hi1X&*hE<lDw4P}1ZZ2#aCewJ)!^T=AZ=Qe+pJ5X<&9v!q0RqLUmdLtF5xA8IFwy>;u&_x-P@J"
    b"Ij$INs=IX6~90NwlDX;Slc6sYG6KQrm8X{+|5*FVJ7A+<KTN;=IZ&A%$e}_d%PMb31eZna<3Di=L@%WoeLPQ=`0;sj1oq(@izJ"
    b"(0cdaz<`%P2jc_W#_ZgJXudX>!T*MW6GjP%?(VYc8ri{M80*0E$O?6f8p5=21?wVFjt6GdtS;xyr>%NEnij4rN4)4yI#G$8x{J"
    b"vQFD%Q_^pCCv<%j-yMpU^SY<pKtk-eXwWMtm{{42rYj;Ef{Cd?G&y^T_uWJ*9kKyuX6uU97<#N31>J2!HcQ!|MH<7$%98*92?R"
    b"kHnE6HlEyx@5bW$T$EcXeeK1bUpBRq=S>s|DO(TK?Qs=nrX#ecCbUIF!&Y7bpvq`aD2daf4Gno$CrHsLnMK*Nq;1`j*oz38g|U"
    b"H~$j-j`W$r~b!*@{LMHYzCqI@?{Vz-qvu(~{a<d+;eQp_!<YCm*oMhH=)mOvn{kNr>_$T+9ReL|fiTsCQX5?E%Ixs%gq7@t%rv"
    b"1AwWqZEbY3HtDv<#~+M?Sy<+88620WX{JjG8QZP(%rw`{=2Fnv^DjWwBAERgb211e5e*M62B&Uq%O8?*)<8JSWSE7_@3evORd9"
    b"5MTI*R2>tg0V1<rY-jN}d?kZN{m<gtt2g^253Ydn5;<ci6M;VE$aZ6NSid}JxmT<P2r%M?*TeXpKSb&d+N7Z)d2HF1(|J)F-N9"
    b"Jt*!~5#jJH}8==5-eyfBo+0fLBwnyM;d900LyXZW&9$EbhPb9<O3nl6O>Hst;L7$DiKa=$C3vK#@{g`Lr~j2dX?xmcm8;MQKIx"
    b"uU%vDA=fLcvO=8(o+MaKBsGVRHrTv5ugm}YFYQ1DJvqjI;lr-PZr}eGZqWqSJbO&qGM~4niQ_ud3pj?S^4}d~VShL8)v3GB)Xz"
    b"04n~$<6^DH(&Uf4R`Nr963wmp+J=Ugr-z+`a~syfu3;zwAP-vkWs2f6Rx%9IfUxMf9jdWn-hTf^T4$2TCBC$3;uj=4F~+j@S_b"
    b"!M(V)-86PtueJFVH=)EfM-PhP;x8K^nu%*>#2Oe!6^PZLPdVn3P_*|vTu}^h>Z}%F!lw{@bISDQFVNO>6Jc%I%J)0fs^O!U95k"
    b"gRgS%k>is`{B#jTbSGMdhipnOayEVmpMd?5F*msO<1v6-z6F7#BR}MIJ9o0V{$(pk|HdhNAcGRa>l&h>M;ecnp;WxlRWbPJ*hG"
    b"}Yzp9(bI!1p-5!xy}gM#8YsnBI4SsVmxqt(4VU_&+43H>C=1hu_+wC9f*}*r7Ztn$ECP8F9w>L6=_|QqpBmEtsv9`7Br`fXmtG"
    b"vq!R&pCxwELK`{Dmk<y1dHxbG-=@K&e6?065h^NvMj0nR$WWhXQ^#{+gJ0gU%7W1Jtcq9qkY~b5#S@okFn5$+J4q9~0Hnr<TAq"
    b"^1NdF_~6o<E783sx1%_C!4t(gkFT)FDrK-0|Poa!>kw$V8|wrL&OaxxkhwMP}biZDOSlzx5}FEf2u21F8$iD^xc)1F}|d>pSO<"
    b"R8+|nl$9!L<-k^>3G98U=E!jYA0igcgn~s^b|3dFo<>7zFLCs@RMa@VV()rHYvVX+J(z*(^q^X9w~{F?AOQZ=pr|8VXIC?6=|t"
    b"x`DMeZS7f&3ix?cfA>U>BWL#2Vi#%8JfGzlg)hdX4rb%nEL)p2sK{+G6pC}+EcTj`;nyiG_<Vz%`mRo>J6KH4z61@2|tv)9><c"
    b"b`27U9hrP={;lQRiblYOfyNI_cOIw}>nu=cbkOg52Yunw>=Ke=1`{$YNQUcwP#eGZB}T7$4EY_>{3x>NAECBi3F3g#m&Sy611j"
    b"_XxyeOc7T|5{-!)>h}?HmyYY0^qi$3o;Vdaau(zW;X<4_L-Y^mpu^j`)7M-9yNdTnxS4+un@9h@mhx^EXj_FVO1EQ-B1y<_{rb"
    b"KA5WZ!0&)uS~h1KlA-wp=^rN!Mug>35c9b-aRN&3aMPB@(Psor^QnQ(<Hr+usw=HAm9=*|XGeYQt1)~=@A0?%?<8^h&Z(17?4="
    b"7%ZpFsIeAWb87u_N?pmy3fgl+3Wrh&M{Q2>GOWi=yB1ao;Cz)trt6>BXS=h7gPIpDVZ7|9n1opBZmw0N&Q?bE@$8!@Y~b5gs<J"
    b"N>=7BQlp@<oZi<5CWN`GqQ~>ZVM&`9rdUVlbQWeO6t5yXyG))o@W5EbM{p*y<xz`hVMWj+?RSLqMWZcWZZRZI!smWy3xWd*`$^"
    b"DW^Z?S)4=hJT8quUXxV^UoWTTN_wOn!hS(8Hf-?lQsMN^UKY<Y-0OVE8JG!5pmgRujpahOT%KUt$7!yLhkD_u_313DTd^XUf>Q"
    b"tTnx57$G7Mp2~107X>YV?P~!QXdK_U*%)2-o+y<g-!Jq2$wF^Z8D(cfF;Zft9Q#ir53Ye*wY7Sjm90rK3pv_m%?-yTkp|9ZT!r"
    b"nKmvrMcDj1U12V0yq!@K!P0&yRyp7v7Lq7PF^9;3x|5))#P>mSFw(+CUS&6<wghnEVH%bgV&*R&I{oFFX*2Z_^K-FE(gb)EkhA"
    b"JuwQk3+;2C3N#XVuBH~tS!gETocr8&ogp<Ux}qn#4YPhy}G*9jK5Se))Z1Dy2h<U+08VrZsV9EA8*NS*O2X@$)j!G2e#zK)MlP"
    b"_<7VKF+PjbmQa*EHod-!yOp-XC=KT(769}kWWdwN$A%h;0zih8F5LgkWz%f+%oYmxeO*VaX_qlGvC3lUrOt>d;R5a6*P13=k=)"
    b"@6D(7x>B29{p%dqN|b<n+(B@J*^U)CW7QrCd4~5iE0;3;7VEWR+0}K&bshA@DBZUr%Q*xgy(#pRV|BmfoXU;b_&eEVKHO#>$kt"
    b"Oy&kN-0AqsG+QnKNFZRS)21X91BhmueLbKrPfXr(sMMP_XkmqH<6*%17$vig`fks!UU0-2yl-UQyI+USN7pXc(oI*}a72=hmil"
    b"zNCzLXnxPb-A;CeZ<YvG?DRR9K#3;ZiH#L#hX_7ozg-&0$jIPY!aU=GJVo6WA#lM%Py-di1<(rs|M*<(rlB@m&ySZstOY)`?@z"
    b"z2@~M7LlJHPCGJ<`EusZNQ!5{GY`g%-EfYm)L^jOGrux+6B%aT-h#AlVPs6Fmjx>on*_K5S+AVsqZG>$9@K*;dU@BS%Hn-%s~`"
    b"UHcl^)OmfoS84PJZ&(YiN>|3o=t?jPFI}HyN8c2|O7oYu8vNSh^z&BI;-n#x?<;|J(JwoInx5URVvfC1JNWz_74-b_$|5ygTd^"
    b"xC*1m4NYh5P${#2)6O3ey{u9RyD>f$g3IrWhnrBL4R9JlD8w6#eAnOW6v$#K7eHS9Wa|`Hvcug=&o@T^iLf`kC==3MAYb0B_@W"
    b"Re&7jyq0&iy7RY*pmm3<S_JQgF*QH7UOR`*=l%f1?b6AMLW)BH@t4(OwDTHneAkXy+m%+}pUWWzy%X-2RO4wV09L66G_B>`_P5"
    b"HFEW^FDE{yG?OoSjQy(3v&T+e5rU8`X0=Zyoojy{D(btzH^O@;s7)Q8>ljyl5wu$Qj4U2JzV-8s|8n^L8g*45d}U8Q;eM=V7`v"
    b"_hRAB}fc&+v`d~Zg@Ml2%q*C3JOVi4c*LhOvN-kgaBoF{j2FBLN5wL(YQaQrtB#L`4I?U`7QWJQmi1}rP1Of2!rp|eJetaNfu?"
    b"))~EpmXsih@b)sR>e1aw7U}HM}1VCyY(t0_mTV}Ih^_MaqdAW4g>9Bw-%M1A)T7~&(D9M2EeJo0T`t{CA#sBk8tGNHYz0E<h_3"
    b")p$=eUu!VCHxZ6OOYRNu8N?-(28#$e%kG6tvS-t||#6H@^Opn|<l($WN-POJZ*H^uG6h6~fXQz>ThOY2>}N`-3;3(K%W0+Ay$~"
    b"l%T*tRc>V&Sms7seo0@B?Nj_jq@3b*uELc3IK|Id+E6`$+0t8HOki>~-YzPmkO;R1kNk*p<8n@0YhINRTZv>Igd%OW=r0xj>m6"
    b"#DObVDl482bO34QDX&lN||WbmCX<tl@_-5{F_Dq&&f^-zWg_W-87j9bBtCSA(xI4nT!qD)6lnqd>JPZEhgZ5@^ibTvfk(&F6}W"
    b"Vrac@!st2pbzcO4D?$HBTqXRyvN6yzLg!Y$#iJy(h`YCj!^u~-8GXAws?iK&77b%+75S4+2ZaN-+MU(V;Oml02TMxIF|H#M+O|"
    b"I7~9y(1@8}}dNltPsksDyH1O_ou)l1b@zU9!vHc&RcfTjeeTptV1-Cun*AWxa>+jX1s0e<UP1E89x{3PL39h^ctI`Qr=9NEU&T"
    b"z)mTgmoCf0}f<=h;Lp-9-s^v^gCOYOOjDtJL$1gujLcsbhTr@~-P+$qS_#nLZiYdxC&5S9h>EP)R9th1L*T<%UMEB41Rb3;f90"
    b"t9e1u_}-PqI2Qlz7k}t_+WHEmBfRQqPIB;$HRfO5%%-{NV==f$4zGKXKGsmZ=pJ^*JdOo1WFjg~-JGq#dEY0u2JX!fFgB0P)$K"
    b"+XV`ch=jpp)RL(=$0x8SXGDr~LcssA03c(2zAD2=&7omwz3al;o{+q{B)e>&n6fJ+&k562>T(=(D^y39A%G?_?}u^@&=xgLvB&"
    b"~aX3$~m1WMMwT!lP)O+besRh>Rm<pkYktMXfrX&D-Fw%)UC$K*h7~(ZhteqcYJ__8XtL91*k0X->rW~GPjmYSw%0_kll7LSc2^"
    b"mmD-8O+uMqis^;L1_6b0T0py!i+b!hGP0{|HSH_~c#OsOnr0@#-X&#|u6?ks#d#}kqysABfcQhq&jg0b9t&CxGeaGb8>FLv?80"
    b"=V0f-67aP&xE~NDbClX5YUXcjZvg+TQrlxxXNiw8vQwGiI`ecj!4N`iKpp-e#$uDvyXIQgdbbKsv}jAgCB@Lm(sQDi!vzWtJ00"
    b"zv-Y3q@N|I{*qJ!1^CHd4AF6L4+Z>{u@cE#pY%7Q8QAtE>W)Z-a(<3orhNPLH>yNo+@&fT0uc$Xx~53!(EO9J2?clM)F@QgkTc"
    b"<Dq`iud<md7gsOPOre~~AOG^}MOXh&>9qM<iqUVBOndf4;K(74^8m5!&3Jar}7SH)pRH4V!zMhC05DTqxb^rs}Pwl7ODbO#pLB"
    b"sV;Nd5v4S$BIp#Ysw(Ms~MAa$svTw>+D?uF<1NAFbiQLOe`(pXaH$?{A(_#<LX8J0hlMvH;FwGWqe1%UL#=Ymc@P<8M$!_X)$D"
    b"&i;1e3d!NL#JLFb{fg~O8tmvP9B(2Im>==~~-qv4);8Co~HLsCs*%9)U_Rj6}i~)shlaHkTH>I(ZxH}2F*bL3@O=NS2bjN_$<H"
    b"ftgCtgWEVQ#%onsEcczXa^IHgv*ok$(1!?!}u=KHa%V`BSo1bpi3Cf48>Ml7u?q*6`iG;0{aD@J1bRVt6`ce9nJo^ls7W$H=vS"
    b"C+GKCbEPpX6cosjRTj^)R%mU#tWc+gJ(CDKoz@@+Zypsz&ebRajnX8N`wwJmByp{2eimodFFqsSBvl_1UN1;XFedtaI?uC;@w<"
    b"*E6KgFQ=v4%E8nZ=WbvOYG;F3;Q$R~C8cRGMlevRN)b+%ghHB%>&Vg3U(K8I^k$@9E*3~L$5jLPQ5>sX5l{ZLmmD{wbsYzXzsk"
    b"+=irG_dK1pol4-GB9Zu-}g*|@F4%>J87}*-GA41ZdaLSmy1^RrE!tD0tlnmKB*FIt~}p8=Q8=NWpkX3PRTo2l3}JQ_eaJ=_Dd6"
    b"SmC+ST42<z@(H0D|bR#c#9fF3V7|r7k2bG`%MSGhF70g*O3FE-6e1=#`@CC4L|E{-?G|m*;A6#(r50Z_&1?hSPzwkQgziC8}>="
    b">@MmWb?=yTvbe9ty{idlWbY<rS~GcrI2q`(FMkt7FR?*8;<yB`Vk+yXl$pEhya}GOxtZsbwuU-tY=<c@VLOc0Ty;4>^%}PHU0T"
    b"Y?B&#Sw{Qi#FKGZICnNhfb$1OEa1mcgz<9bpEHU^Z7Ke=IXHt0>c-Wa0!^^RMZj(bN_!wouDovM2k*?`?pk1qR8NgUA*jR|73W"
    b"BPYlC9cpqRE3S;mSko}_45I3wn=VRLQhh*DZ}Oa>BkePHMpfIutl<8++A-QT9}6&&RSN_4!RKf&?|fKV1o6EOo(YThLYG3dAK#"
    b"U<pjrO^H}y1d)sflg3oUkZa&dk0+&F<M~7Ro<BjF88neAinrW#IO7KnRdQOnWOlUD)%o@fy^$OsPW``8ARQEH~jBKE2vF<XUIg"
    b"bbQj56lzqqprvZKN#rX7Nj0qIKW|aJQYFq6DFk^qZIjeJ+%O&;LMydIVEQ#2z6Y(Y&*R~pYm`Q1uwdApgui}GEgm|({LUqJd-h"
    b"i5vgKA*Q#92BqMTHSPW3z{vYSl~4utSZn#Yz4%lu&4vNW9CgJPR)5ftvY^P+#BgR#bc<5Bim<z5Fefd9-YXT3ZSuPkrkuNzD&*"
    b"oY?`brhWj(Ju*?8-rpbE*Q-z`w?54u4Z>Ivn<f{{hKP`q$?onbx5Q+~yod*}fYMEWD@tye!kC~~OPbn|bTs9+SEJbY?Jeiyuxe"
    b"<%$d>J*eMi{E8s0!~OA_PCxQYQSi`Oo8pWGQvcvTTxMWC6xzVrJwm)Zo{!91Ea0jgYU@_k9Ys$;~t72863M@-a}zZD(x6wFXMo"
    b"626nK3XPsAgCiL(=o2|bgn^3?mwn>Jffq#(RccTJyz$RuKb=LwKM6}_kCM%66CcfC5Tjz-Gw%4c0wFbK%aKtDd!lBPnx2A*ddH"
    b"QHoh}|pmYq>EcA-le_|BgRAdI%$H0Yl_BPAjb=;~E0!_oW^cuY9rIJF_tP@#+>(<QK2>G|CTFaLCCoymeM%zOQABD&>n{m?)(}"
    b"vV+shbLGPV}Bub&pzZ8}vLQFgh2d^V57=dvs(Ydkm$ypw=+G_TL9fqur58EliC-Y(S3vnx@=tl?ZwO$4{Y_#mar3=9{$s&KDe7"
    b"=vhNi)XbC?MQVF@vK3UJSudKY0x?AQU5VbOh*V3i!R(<F_ToQT&e{t*roeVB<-vuPy9&x71k_5-_)Gs&1i@>vJmMX1qy|BKM2#"
    b"d7j`-f>UcnmhKm6wv#$cGld|AX6`v}K9_(z(eCJNcQzL)&2LN%PiY=37GDHxF&UoY^EfQ1s__2Qb!waU{CwO=NO)y<mc;r<da6"
    b"1%XX$%cCk-DHb?r_-iE^b$U0HhI$Bo%ELz%^{1?3eC53*lLI?Ni$XeZFn*AsU{nHvCz-BCGK#JLZEMd77eY5ohd|%N)rRCH-d%"
    b"<v45IH#=LrqKxx22`>`=?8xyhii8pZYeuo*@_{El~gqC3`X)&mEF)8#M3ZmIQ6Eb_893SmJ_an;Z67fcju@t9v#w^V_69dLtU!"
    b"6gL>u;cGK1aG|;g{lgnRQyBVQCnj0sy20@)tr8b-$>8z~xfx^ro4C7LOXb0#Z*GZDXs4-b&0X2F6}CeI0SvQQQpXiOqvSKh9($"
    b"@l&*s^$a85Gv(KjCtQ}F2Fxr_E!@^hhkd29_ThTO?hG{c#UADBiO$$M;0!h{%>Yykv(-e;5UMxMikMTs^p4p{##pgA*^KLceS>"
    b"#&M8EGpr6O003yF*7EEw)oj1-yY!QN|hIWq%qpnX}TP5du`7l7)0l!BY56I<0TR6i$KTcxfp9UDl|DQ$H9{J;%58&#BT)4>))x"
    b"8zUR%bmc{x?{e(dkNMOEp6dG6mnQ7VjJ_Kv)&MV80s0-(q60uH>v0IQaOvw(!}vK+W0qZ{V4r>6BwPz?SX)~I0bNd{u06-wSL0"
    b"jO9x_u1k=Du^0NLyjG-tmlMh#027a^+Qr1#!Nz?ti`>+MWg?VgQuoQ||3l`T5G=(NOY4;0qSDr`VuXY`3g*?P2Cp~?xKP~N1W}"
    b"V><G6FMO+of$8cAa8FaLkrHKL87d&V=@*(WbcyLU4CAGL#p2Nh<gqX|0WlR4{RY?H{E!QB_U}qEI>NOgrsT4Ax4I^(HtxzptC@"
    b"tN^~OTLqVMsuMW>47HWAeB_UrltD_vX+z%t#ulPiPP!+NCMkXX>wkhzjO@SLex38e<SND2o@o^A<Sa7ei9l#(OfJCKNSBFtk4f"
    b"?dbms<<)9WBG9cy&-pgGMlE9-k7_c{dtF(x8%luG(#wOmROP%{g01B5f%*gL?wF#K<|_1$TK)}E7B^0e*iPo+*&x9(F^?t!?r+"
    b"%5%dzfn?_2}CwCBa0Adw<RTJw@l;c5Hx?^hp<^72cel0Ab?Hj6?>s-T#~Xd!Z4~ot|F~TI_|R^IdB%rsjhZF9on8ic)a!Qk%5l"
    b"r`^b+rT{`*$RgMRj6qDL7ftOi{+Y%th4Hwu!#lbB5l;i+?vIbdh`(cV|Pc2?(zvoa|iUA-LIg;Lb*P2S$h`r^p+CUNZ^E41M-a"
    b"+1uu-BDK>b|~dZe(qhFvwK8$|R?|rRz^YwWwRa-$YaFw}Ic=(krj1HSYwlMaU!Ywb8ZDGRat@i^gvT{-Uje9i8Nd-bl$cCmd7a"
    b"hmvS`P56gj?eKrP?2=e6YL;gpGuOn`CL1~<kkAxSytxQ%lFR!(M(@%%-k`znA)wV_?~R1C1nDG^!O`6bFL*3TQl6}6;}QbN{Ox"
    b"(vQc^ym>z23J*1i00TZ|C-0(28<n$s|D2v(&%&SBY{vZcLG;d``<5`!kH8t&pc?<vmPVI7m_`IJ|;C?PG(mRNr4pFs17<a4HoE"
    b"4XjD{!%PzwoHpbHtjf&*(fpyn2+zjv8=^}gS%o|6-3{%V$UY}1ght4)r;#4xiJ@;KFee^s3dtS;`I;Hpmhs0=gx4h0U=vI*Ia$"
    b"CcXmiRa_<p*+5YEfWpH%L-4YvqAtm`ZwnB$&4HW=-n){iEFXIW{+?fi^cHDQi1x}*mzbBpVD<er4!e@~(12Yl@Aj7-?V_1f5#3"
    b"jc;m|U`n&I0d?F1C`<=N^W@K+#N>XX@o6m3zGBGt<nt(w2t&u26J-m>jnF>Kg^R=}vBr02org)6P6HUR0vR8F1KUEKIXg#)IAu"
    b"h}~$Boh%`Zsk0I38x|IOORwQ8S-Abi@w+a6r@0S%Esz@!k)6a-%j(9L!)6pJaPL$&8|6_}UvplUT>iH>eM?t!IY4fx-$KjqI@1"
    b">^4Vvh?%$=M+BRw3iqUlTyu)nUlu$)-mi^E=X{mSs$vVPQ`l^3g8e+$@Ec6|S&ge(j74SrpdguQORZ1LtEnB=<4Nw4oV4|aghn"
    b"AG6Ms##XZK5-Xu#nc3M;UxRg{K&0=Z9;lauc}uf+tu@@vraxHfB<4;Z4T+)xwfIpif3S(H!)f&&uv?Pn!6frJ_hO?4no!mO2#s"
    b"ze-yV*2sO3elLd7G68ac6$*-k1zDYW$fxfry1RMd<!Yl1WPcP|+t6X5#vCJ6*=E6yG7HBdXYyL$xxjj}W(OF`$eWLPS3vl?b(c"
    b"|Bt*UpYUq&UYnBj1c^p3v=suSIfW=7Juercw+MTlP@{ZXD@mX`u}z`GprA!Q+~|K2~R&+*RZBmOX>CXIM2uA=arj{RXd==7tUX"
    b"sLSqAZtRnxZDbDa9nZ!spye)hK~$@_j3XN)wsK|v8gHA|kjRJFjVrVP^(*@Jo!x96Ex80&VmjRHUeIlifvM54MxrcQ+ur2Q57*"
    b"6S8bhujr_jpA&cZ#42Wd>nw6ujf-n!5f80I0*K4*4hjH?akzazhjL8A}EK98^l%K$Q-zFyDlYO>jDg+>RqjMP_(gM-QHUDA(dU"
    b"G&N?VMnX-rv<)U6{?^%njmYLf~DlXfA%a!n6-B82k&Hy&kTgF8qJ0ZUqKB`8IJR7sm2c)8)%D0przBRp5rQ&G)UKdx(iK#QnoB"
    b"j-WdMQF0m4)tP0wl(+`}DT9!#o$4GV~JB59a-}j=Pv@Rs^D0^vb&ZW7hwtZitC6Sb{`WS!)FF|9N%p&P;SLw#qOYi-MpEU>6DK"
    b"tHB^}HcI$^;Q&GIZS&h=bYN{2C9yR3?Ad6%w(ys~xMMRA!_3r;#S7I&!%C%x$I<E?2-b#TeFOZ6B1>_!<(ed&Fie#8!~%pceMy"
    b"6oOW$X#dpwvSR`ZvpL^@EZ<MkO(3UgiL-7t9eMUBBb%P-t60f4$vDjt{}qpJ&Lse`4ZRuTF(gk6J|QUbj%ZoZ;OO>fZMYS>uS#"
    b"$UxD@~~*vnH@X;f{lfCA{-ErZdDtb~m_6@~HSudt@%IlY(&0z6XA!rmX*nTDuT0}@)G&zx5%ENY5W0)c<J`HX-{<+1w~^=X2(+"
    b"Q3;8x3{AmeELc-(64NZfAIPfO6vX(w#^jfL+nWrih0Deoo}V-HO93mRG5S%zsF1;mVAg7A?o2LTP;lR_Z(Y0u%&ajefO?Qg4G!"
    b"JHo)MTYf0%yDi+Zei&W~h&IxzYslltd5Wutp3ouTllx~CER2oCLWteMe0E3m4se2ciR^pmf)pF(){yJ`%a$7K=bvDq1IVo#cQn"
    b"Rbs>J%~y4nn$unWI^-(_yuszOe>`C4E9EAh%Fg;|1=G{HTlAx8)<2RxBf(xwwHFY?fz<4A0-PhU7G0X9<u3mPKa|wIiU)wv?vw"
    b"A8Vt6q~*UqAt$qo$>u^W+}P!Nco_oB-EgCkmHKsk_*Q<Wctosnqww-(`xadqPbVyiFmc~k5hU4P?6;S=2vLp~g<yW5J1gljtir"
    b">2>f!MCQe`BE@+B-xj!?%7AH1jTZvB1yop?{Oe{#50(elVSacvwEQ`F<C@fNa8iJ^N~8vmd%ds_L*x70oqI~&to7uC%3<mk4f_"
    b"&NX;Tp97JDI#N|0MBwMPo`N^=YI;ztK?slZt6;-nf8tV3`-)*EDlc@N+e`gDkZ526{}i8CO7qA<ApFS4nJO>w=V6h#iO#^&4N<"
    b"E_>Q&v@F$v_wexc=69;m?n|W!c)*+$X$c3rMpvCtxF!+Ehb{fzg-R%|<HyHMFm+~#zUG1gn<>p14p_x`Mn12+%VLG*wjSNRtm7"
    b"|Bnw{Fd91ns1)S?SR>AtV6s5;t%nGysfU8+V>jDAe9ry21vZR~_rW#(@<zfI(MAC2fuJQ_j?N6yI9)JSj6=R@u)Le#?*-46p9k"
    b"!b=U*4vyj^l>mH}98@~_sug~ga(R=e-X$@5-{=^4NeOd{ef0rI(6XXBO~v`~nCcKa0INN~Hls!7DC0sds}C;(`PZlLP&cnr!LN"
    b"-=2xv^qv0Ic{X<anOQW;B{`FGE@=xJYZqX^qIK?KbGD%(;sq&L={6j+G1Bu0-)KmV4pm4X!?>lcH7o6DF#9Yaa2JyP}iV41=04"
    b"3i*Rmy{_HIw%pF$Qrwqb@>;Vu|}%wmA~q{7lQ|+3i|*|Ii>^dqr>;wz-gl_;xE1u?8t;E*TMpn#gNhqC!WxsGsuzeym?#1$0dI"
    b"<^tasc#)@yCymxB}#WQ>|Wg&nOhyKRmrcc+fD3Y%2m}Id$JN`T-racR#W#pa+v3MKpBM131@-t)oZ5?5z)AK5})iL3)64mXA$_"
    b"s+o+<9odd_}_6c>*K6<p4U>9J*{k4cu+4J$DO-rTz>;<NE_(8_uBUIbhHP-!VCFnMncuh5jzT`;AFX_4*7$L_Ca*99$_~<2~~I"
    b"#%9LWS>KC*!qc*IN^XJsapgd{gYCT<<kn>STw+==H_C7(9yP}`&9O1z;(sm2H*w>Q@`2g;3|ZL0^WXfJVYzKbseJ|n1xC~2+MQ"
    b"+KH2aY2%(H(fJw3ykTIm}*<-NlPeqe1a)p%=bDJY#%c-flHjyUD5+hvy2D2{=7W<JGR?c^YD3XW!N_Jcy9f$uU8TdGuGnixNYp"
    b")(t}|L#eB^<5+gytg4vAGseU5zgc5@SZ11iUn0k=!WP3M8JDvN7Ggv>ubtVEx{k1Iw*(Zf96Cs<M%HbbPqJ>CV)(`u|EoOr@MU"
    b"bDsorQD~9t;k8l%@IFAn!e`D5lShoV9Lmy6XoCHV1()f;S;Ctm$>FSGys}y&p47<M58KIDG>qOlRLcizw(?2h1&lz!kAbD4lio"
    b"Q{mj3DtX6=Xw~veD@0&;%!FdWj6>D!b2Ux$lT6a6?;}0NwvWmk@ni#I`11cf3luJtpMzLOIe^k(_*#m^SG$mL^&%_Ny}b9^|fr"
    b"WX(<c9ReO9h3%SGW^H!nlzgr5?jmt41k=#ajut#b8_)tuALSYMa;Rr5PCbJ#mg7_+2N6JM2cJ~HP+57hHeJ0MmG7;c5f21h>E#"
    b"J<gp2Olx<Eum>;`>LemlJ2Hw(>@zuZw}@)xn(sclI`a(R%5JOkOF@i95z+;Mlsgq9AF4JQy?I$|{%?+NJDX`{8}aELIS<mPRUM"
    b"g>Am{$w`j7~cXo47J9?<}cnShV;pBN)AXetc~fhlc2K?`no?@a@&2(J#%M@F`e{%TIj!HD90u&VruQD#jOp3^!$lCulBxIMgI}"
    b"|e}87ppsYh99ic|hf&dTh5WD`xN{QqUz7Speyw8abT}XnAUFynpp<4ERUaXAq7B_3=Sl}3;SRA)L8M7FHAxo+rtDJYD(MVs3Ro"
    b"nAJlGz(vBgWfOmDbHo%<i?M*0XtaoZbDm=NNMx`9#VA#_z#M9>;u7-Tv61cB6jCH_YDKXYdq$AUo%oX-jr-MR%BH+h9kJ^kOr~"
    b"t+}QvWIN9hr8#dX#*dM6+qssLqMi?8%6x82gJgi26EI;!!pww&E?C?8rXDxGbLFN)it;nKxHe_M#d$@}269Ro=sl4b=O6Uu%pH"
    b"|RdZ^=hM42$+qOF8;lDxU@8X{S%d?o!5k`u@FHwLC}==@VdpJEJ_3Y|Y%dzG<pox~L1r%BwsltYpC5m{*~GgFhOT-OZ{&)KeNj"
    b"zZlT#K#=;sk=zG_EnBsl{GBu$oa2=F(~vQK>JN>uS%LYE3b76Rwr+aa;ne@XW2x2z&Q$j!arpJnW#B5b?uYgWtd@__RiKf!)UB"
    b"CIu(n_VBaw8OX|R<>E1pel`V%=hu<rrJUS|=C@;@H4s@|r&M~Qwh>|b1P1+!yGL_?P9cC4O<mx#axKHiWE}vU`F$FXk?ko0**`"
    b"$1}*ej^hNG(=?uSFT~Y_o?9cWXB4ezz4XImNBQqH-*i?jTWwxXZvaJPwv`Ja|e^g^+nPdmm*r;$o7=%MM66YP1JrP0Bd;-uL~P"
    b"{WuhsGdEMTeekBAfK`q4+6<V|;ro_gCrf}QJ|O`(s$*b{5n1}g{uR{>Nl)w7-1$(PX{q0)8{=AnP%>pL2lXhHEm;WVf$}=X1GV"
    b"@=&#4OgXE28Kf?Y*{Z-HPzeGlWdJV-#k#1mVE1M>?wc{DoPi1W&F*0+{b-G6HPIAC%u#>uKfW@6?Lc2q|<feeV!^fg(xB25`Q#"
    b"!v`DcJYTGn+<4H(&~{5^=K^I#n~6!Xu*!s`?dao1|+jvQzdr0+UZIz1~f8~<l3~awQF!LvGGVD^NL#|QAqz~GLzQ(gcFgOy(P_"
    b"Y)p#HY5AEYvaCa-vrz`RYIwp@qJMJ(n!gHUjo~nED@ZTXpcdv1_`ZB0AP=7i=@%-%t?~;=F<q9F1YnWj9*X9JZ`4~LAX{QN>(a"
    b"Y-sn99%2^9<ToSg6&q57++C4~qp)pV28vpSDf0eOn8-<c7~FbCk87E15*yn`Wpt0Zc7y^+<&+6O+GH0<qTj@vs^~mPBQ3_*(Pg"
    b"0cP4)M7S?Bco7--XTI+7{29ubr{|ujvebJejinW{SRmYR9OrWRZk6;-n+d&Kd(b0FDjnY*OY{j0tn6Wdcc?@wqlYKE-a8(S6!)"
    b"cuB@>8os=#XiZZPKdd?vnqQ?k<m<x7CAC2#mHn72$`@)g?0L@J;P=hz9CD4$%01YLPiTK}qg-e#X?$pAW;x9}-W>#%sS+%F9nq"
    b"$oWlu<ey7Kbypf{sMzS3aBzxikJ+V-B$>xF3x}@t-REeoWj8<19p-~6@x+jfj7E^W7Pg*Vh$Q{nISHh&CjOZ?tGuky#1U5@n}z"
    b"tC>qF}17>(cI^egP(z<VLEJB2e5@b?&%LsbB(bSwkvbJuqY?clgpz2B7B62kQ+cI2v5t1P^CD~Jc{nR#kOD4+ZmUkrJYs84ryb"
    b"&J`<4vLV`xcyyQL;&}&1Nx7oL~DO6QpPmw~cJUTrfQgvo;tv+->VRzZcDJXJ9DZr8J;_=8Io#>pk*#6rg?c;Z~<uj`B4TKq?0G"
    b"7<bO?@2sP#Ugo<q+INS{Lgf41Ii%+(q>ef4W)1##jj0mSAl^c0eM>z2zL0ZDWqm0o@mHzF7QD9t;yY8<ls)De=g&;z%_;Ck^IY"
    b"0bQm1Ck)0nG3n0~H|gb%{=)@*tiwlpi*9s+JV#>9mZS9X066c%DsG;<#MT(Tg;u}GwD#*zg85<SeZOxG#s>yMV<_wgIIzJm336"
    b"LbbTyt1BP^0+BkC~eeS0E%l8`Zc@kntS*RUNA!A%lc8eF&m=nZDoRBk2|qDX{0IO(XPt|YYmKYHw7cuU1E$`$y3=Fp@AsLZFW)"
    b"xE4;fikh{zP^eV#4`JI=zbVW6*u7%M_sT-2A1QDqb48tXcAWkTSxX~#x6lc<*_ifhr0G>~nS|^PnD@EM<OATnZbxp~Ml7<wVbI"
    b"O}qi}c1oHm<$~XfdqD{hibRZ0Wl?|B1!FX9H9<SN1#X9g4;uOTeXP@+}i?-OcX8*X0;CtUb>$SLLbT7`!H4kyNW0FBwU)<0^R8"
    b"OAm0Nes|!3E=2OA(m^Lu2H4J!l{D&KURZI6c~thqu+H?l1!JHyRq|%aWLc?9@EFX=I{%t2iW&BsD?#HV()jA6GWgV&`#J1*s3R"
    b"oUY?C2SL_&9Gu^P^B9!Af@cN74~I;2WSGj>^U0I3yi+e$w0#Tw^G9OJhRf=;&O2alLcCbVWx|6XAhFel)xb#KmUyxt->bzxfIh"
    b"2X%vSH)w$r|3A#qA+Xla4m^_pY|oQ!hSu?<8ogM+4R$!b2N7#H%00$MBL>!I!%3pfsu_Z1cWc?2##}1(F(qNb<q~0h{ZO=|EnB"
    b"yxxBE(!Uy<oH;w;N%#+V=i*=MRN#9802E}L*X%$tx1ual&f#jaH1b%Ee7f0lx@{EZ*%PLy(JNQ`dtbt32{omk9NNBFP>b1xcJ)"
    b"ggm&NlJ;_)v+?@T#VK?Fw+Tje>_WXSSL{WibA08D^<B+EY^{AH|1ErVzPik;=dkB$a$%kaA0V0T@08!ad+LN`<C2GN<0}4X@hG"
    b"ExX7aBbx$S(QG%Uex}xV6Rz$FIv2qjZWuMRPr3kJPagrU0leeRoY$QCdItHWB-hAI+6*4jYrwG^E368|BVAhtf96vz@2x-{$vr"
    b"fym#s7DglOW1pVpRdSjw-e1L}{2qtSG%JCUG-4Uk#MjC8)w`B&}svSrRdZ<%0@eGQ66>9NnKNBMo*rtnE-*}^fSG7I(hudE1nZ"
    b"pnScsJRyWW_v)hv>W?f-f1{}APW920;S|^67H5k`N=6<!cvy8`D7}T@!_hA4nL;t_NeLBafyyJ)yBCAhModvHZDJDzDMx8qoL<"
    b"kboLRqEZjR`ErsV3@=~I!V51vMU`w_5MEQTUOctb5`;$0aIa~i>nAr>JbLuJ<HIOZRNhS*4qX=BE4W#xeFS*WSK0lMXJ$Qfbdx"
    b"sqz4k;D!$~o^oag3S9LwH*BE~&{rF~mB$dmr+od_#xoJBjxoKpwPp@F&Ev=Dik}j71k%Lr^aQi+p}edqrmwPBrBW(!(Ymn<NQ="
    b")PkFac8u>qzvJ~E<7lN8b}j!g2`+U8&GHqP$spuvQpsn|`d*nBZlw$VMALkBA&bkHD0U47buAXx(uwEBlYn4eS~|s=o$B=Rxj%"
    b"_|qef?@MlUEQaUDt*K`)4Vdkdu+vK4`;m=Na1<quhP+SAfOg#kjs!xjF%`8`)I6oh`9E31&;?|L`6k~xz+^EtBnkSYH>H8`xkx"
    b"uw(Ubw8Y@NNWgaQ?ZUqdflTi`iMA4(R{UH9H^`?_N32^qnL|4rs2K@Fx@i~n%5_WFpdY&zH7#L?2tpgvOYo(TUVIb+sz<@X9<R"
    b"K?qed8)zo-_PRe=g#WJ|Q%9Xi8G@V5ml0Za>^Z)vl(&$TT_&R%EreNrcW-cl9l><j1Op?gnvNg7;gzB&NV}z|s^%6f=1OL1+V`"
    b"zB=_%H#g<6||G$eVuv%y5>_>!jCqh{mgPWy5jr?LN;c(ID;ZaUxR6&W1Dj=|(N`Q)(r5lrDzO5l58J-f0@vJTGHoRZCRWoGU92"
    b"+6?%^vK=E8;0(ioAqgxTn??Id{AkuB4&W$E$wn9M;7FwKow7%VZ$Yr@gqA(bYftEHrNdg+?(91aMeY<l`B~3(@~8!7Z3HdHz-n"
    b"Yklssdp_Z@9HF=BCF?H0z?DGy`lO#BQ6euR~wSgb9d*j9Ud?pN!0mWp8ZZ~tKI`Xdli4I3%6-sLQi7gQFv(;e!idD(G<0KXz1d"
    b"%ssti)ta=DL54<%_|+p$7v_ET*Z8lo1Fotg6b~CkG&x&_rMQUeAhDO+`aGfO>;yPhU9Ud4SHN*K8S#cDk=NB$w=Tff&zBoYcrS"
    b"xo;K)=hbA14#nN6#Nf2!+ZyqSZbmij6^-GafwHj*5RjBE<<20@K5vM(Q6G%&7G{ynTBmJEt*ej#*H0W6(-~Kb+C%-<LUbi<f8v"
    b"9ODd0c{9s~WbyEjMt~cWiZiSu?xi0S3MY(&wvQMC34mpQz8`u-9JsCkogzEKPsrF-8C0EZUbU9^tJrw)@pg8`W`$IB~a`)|iD5"
    b"E8ne}B;lELJj2-LlKWm8n=mH;6HKxh9zbXnlG}i`TS4y=NX>e&X1y9$x!|uWTYDK}X`<Hh9rVCUCiXPROBDa_b7eQ>M0=sp!h`"
    b"XSt^NGrq^xUhC+$^={1Q^<_!>qJ*p_bGU2?v`=zrCe=l=hIJi0DM)0CQydLy*ZW5pC5g){sT&}|9wOSQ6|JhTWCoEll8sw_ZR$"
    b"wp5{#zQaR$-1Jw?hUK&rU?X>lMB=M-8O6!l>pDWg~$-{Mj4WMd#m$HyS^38dj@l{kC(+;#AJR^-J^%180o;LYo<FpU33rN3=q+"
    b"^tfD}QiGle6zGtNw_1ezid!;!{+^d|v*Vry(0ut}1fZEHY*I2Y=T~lpO16oqTU1sdRq6?m8i(4lc@7ld>lc7r~ZlUNKW#yxV%c"
    b"IW|JMI?>D{FZsLX#oaN<ix%Z3d|Jc9BGbc|iCQRDZ=;Nq~D7v3iGmk6Ko9GjcOxj=gTqhw9!Ln~Q7eRO=H=_Yr;n7RTY%s_tzl"
    b"{ftdiTjf*`XgEPoDQP@(T-w2MkuFIu)X@y9;3Ed^K0xLxR{-ITCGsx#uVQ#9G1R>H{@LMVfEXJZm8bfo)VqbnRX6ms!Z+MIJ2e"
    b"0$sKjjt{MuJJ>*TB$c}>|Q{qaUDrL>tTZ6yJCjx1eI6zj~NFmDcSB`^K7)%iK0*^>~m18I@XK0fD6eY&mh-n>imy~g*J8doJn?"
    b"rM-Ew3~yHCCbN)Zc2^<t@CF3zJ|EeaPH7c0XUriOe8&Pr|{awihN!J$gOtOOi2<mBE0g2OB4NF!|c+X<F#Bx(wZ;ueiTV(RdFz"
    b"BJ8a~La+R^180m8qU#ZKF_L+dwW@5cO(7|f3bJl0r;^>l`Q$?k(N7J=`E{B3djzJPjBBdZ(;zkyR=qX=kTX>XdGGU!KfId)@JI"
    b"zdndibYec_`T_7#nvptH$uUQMVY1v>$9c9?CTs%F)2x(#L``L$gOJztFbLp~#T$8Z}2hCKbt`D9xLW9O#ua=*rzilfxAy@uI6h"
    b"BpY!>9pCJUYV~9$HWhu|*^4s$;Iq^L#_Lwk+*wi}KBc}K4NVA`jWD+O^kj78*!z5;?-KAPz70PTbG*?dpAZ_Fs<NRtIKws|K{;"
    b"<6PJH0@4h@@&X*DodLzw<vE6OdgRL~}RMHPJFK_tj4v__<!0<plodMI%NzPjb!=BaRR@z)y^**z^}9uBagkncS0D)Mr<19{;gH"
    b"*mjFQoDh5rkO4McD=zPDj{3dTX~4anBvFkfvnyvrV`lJqG9vbuGw4I-H@^52>;5&GvJ%Q&Cb8PuR)uq4!px<;039MA<@4Rms2h"
    b"7!7b@HDAUzcUcbA=(gG^u8}MUYlx+z^?l@hCXci`htDgUeOYi^oy}flzvMNcr{-%<961G^As^GRVG&jvUEbjMugfZn(0eYu20t"
    b"<E9WzrDV4IQf~=VEryIl(q{%)-&M3Tv6`g@V(}xe=<tD?zS~f?;ywF~37)c#7|3avF8Qx=X#2^UmJDWaNq2F(<wbfGJ|q1JEC{"
    b"VytPnY}*tvuKmJ7XdHzX*{k3qA`*xYF9YLuE+~D7w!Y?KS$+(?TMb^aL2fOKt)jS5T<{N0J@!$EUHKJnnMi94nh2gv?tI@&9u_"
    b"tQbl=5+qP%nOo`scK<?N#d`l_6}-03x_nB#y^U{}~yXdXY@YMS5ooO!l3z!sc+ol0`8ur*lrCMxIPV)9tMxl-P(|9+Cal@U&vI"
    b"F1_i64Cd}pwyH2mp!uunC-){=h$7!VS%w@oIY}kQrq7Q56%tDH+7o)65sOPT)PjFT#WR@4X&YlTbTv4$xK*|=2w-N6L?x{zPms"
    b"1oh~77u6?7r<C+U3c%QoH?cc--RoNZ2O6E8Ud)iC;sPD|WjzDV#aa<+5Mj|BDvku$C8%eyrBb3QxcIbKyzrTQKw9H5=lJGE|rh"
    b"5!@*PjZBxrRBibivD2#<Ukv9g_v?{?-8Be+eT5{C9?3)xCL!sx$e5q1V-cbhW<mp}v!uXzyWo&f??$#G$b7a8;~U?13vo^ny1E"
    b"DmB_cTiENqzziD_sbI!qr%)I?*7mlB*&zkbR{wAELe_+}U_Jk3Reu)fy<kc7;H75$3BL&E+89l0lAgI>UNU?xeExyPWI-YZre|"
    b"5Ug$uEd3Eu%}gj<0w*Zo-XAK=a-=Hc$|No2x9Dmw?-hgQQ*&*uoewWp6Tn<`w>F|?6qQ7`UlOjE6fNVmKEjy1t|d6yvqj_!yxi"
    b"Z5|pPf>>3mO{}A@%wR1uC7*<>AmV6*8*GDat^kHWP1=%^uH(ZpJ%eHE2$x>m$JO7=+ahL-DqGqBG-~=Z3xd6c;CxnN+pz7vHMT"
    b"<vFwH<v6h}1>ubW>mu}pBR{5;?aVD+`pM<|p?k4aG#@b&IXHWUf7eKs-7?$yt9(VZGKf7PMg2G*4HVoLG(x7Pq98))~NOgVds@"
    b"UOYfy&3<(xjEDr;jX|ynf59{e)c*H~#Y#mt3Vf`*)Hwr6~5it@Ozjc<n8={;<1`n##s9lIi9hLbMHgZ9liiR}Z1?i5diPS%WfJ"
    b"s#;}Q0J!|gC)EYvNf>rCZdMMH6!GrC-?sQLmY?s42X&UxMu=}5LYPkiDZH6t-fR(b$}feCKPZs`ReZ+{^5CN#f^@D+_MDp5>qt"
    b"*+9(0VxwHyb-JA{QYf!xrmf&RLd<4CDwN>w@=xws=iG@l>nu}E2Sb<7-^lZ{-+&&ToJ4Erk&aU2LTiPp!iHymUsc(#y6S7&G?*"
    b"I9zHrQ8%FX^MfeTr7P|WhYqSVb6DChiN}M&&y~npV6U4dX_N`4a7*$9EWUY%LiV_+!Hnbmy_P<PyU!r0EvsZ;hZjKO&4y~b{vy"
    b"Ku8iY@HgOJOYT7``5<D_r3YG2p3=iNapH$uNS%?L$i^$_={9^Y|3<<p<C;@n*hWP;gI_2Hqd>tC1r+8(vk+6Pu?4g2ktR2e0-u"
    b"@e0IA7nm15Z=LO5`#*jySqUA@^LAGUm5g|LY|5%g7CfN7;J6s0cHAT$ly>Ma=A)n0_hUD4|OY%96(8s*PID+%vWGvk6H0#imuf"
    b"R`6pjTkg_3MinfOkNkIrQ2@Cxm>=c<d5>x``7}4*6~59$LD9Sgq#zK;3aLa~TDo?G8jD}?X*Ao6#oaF=GTCqunRzY<n0{}j+ai"
    b"HmI_ZCVgV#|IThsKsLj|Ws;VdELDNFn3WGZ!@p%O&zE$lfs_`GhZpeVPmq176WN-fk{c~Ek$27k1MQ9m7A`$fDX+lHY|<C-e+E"
    b")Yo}YFydfTdE&wB7nm8BLg&;vM`t};gmsbv{6GuCEl`3+6HK!XjfO__MHmgFn4vdKIN_icA=~#cTY8Y72XRED6P*Hg8s!Emj`1"
    b"@<xb?TduuVM;$6e-K3PT(RZX7XXt1=cz(tU7>*RW_B@CpC-X}c7-q_wdsE~sF)yu4EwNY{KF>sgADxE=}FtbXY&n4k6zDqQUf_"
    b"7J9-a!)IDD1Qr+oZc-uh3GIoOmH$on^ONl}u!*R}ZCa>jc-{F`yLevDP1xr`G&dc|1T(`u5mM@A>Cf3{wf~H+v(;Nm{`C`7Qwf"
    b"iVOW#8Fz=q_gjinTNU<MBS|Pkd~rdou{2p;UySsI^RB6#7dYyD*>5BdrjHF~)8mXm>>Zsvn*cugS_UIS{Z;^n2KM_g+*+aGmY="
    b"FjZFP<|ixa;m`hLe&7n$vQTRBk#GBW6x@tEaI#MV~wn+fjwyBZv?g*&w4;~9oWrC^A7clB<$sK3wLl*~H7ABG6t+=!@a&&$e?^"
    b"Ru*k8z}^Xb^5}YFj~6Dsf{#wCTdHreeq_GBh1v{N$s#2P%p<!QB$v=NO`BbU%Q~H&Yqwbk5?<5@f~KN_TiB>UqH{khG*yL*_mV"
    b"CtHQ3^+r?xor2-SH@byXR?~Rej&WKRsJB`@WuW%_i82Q${4_(;;9ZYV>uOsCuzTM+E?RK}>rnVlmxl4V+X2gL*<HvGs7;>eJxX"
    b"QYZ4T&4s+qIMy>q59`vA3;Z?e{ZN#(l*D)rLyS)<D{cGH|A^+9pGfTwJl&NMYl&Z!_38rZ3>vI0N&8{_NNX1nh9m1jNcZ#<eG?"
    b"rZaS(qDxsw_fn@s#rA!l3~?|HU)5Da_ZD`gk|(LgV>=Qb#f=37F}a?{EXx>^Z`K#%V6zs4iH0X8_V|gMQItV24BcI8Ec&drs*a"
    b"-oue~_0WE)#rv2o&B+wI4=gnoGdF2z7sSE^PDrKiX@3eNnK11Fj|DxSup<yuG#qEAy*t4ViCQ;H=`x?D12K;NCQxILa3C-CM4;"
    b"@#YiS-Nqns^bn-YHYluB7M8_(Xk+Sig&&$YyrmrDKmFS+aSrX=)og>UHIEo$h+R=jGS^KMVN$noe2Qdse<+V8}Niz?6!{GWO!%"
    b"l3z-zfwIYE1;spkeQrkCkdDB_3Y9alZ6VU<IlpR!>`3P|XY36wW9ZDsAcYkl?qPoo%(eU0qbDuSvu`VXImtr`nx<7eMSS|EWp*"
    b"eBiTM8=cM@KT(WJ2?%)Jrinm}T0OVt><Zj_vBk8|d%9%Ozxp2Kb}V*Nc;+s5<B#bh0Fwl19FQ-pr@r;s8c$>PMJy)EJ(DCJ8!L"
    b"BCd7s=OJfPHeIF5b3-}x_dlkI?FH$;)2zx-a~C6WkIPdXm&PXQ6~X%$TG3l93mW>2(0aE(hrtCLTN}VdIcMQ6Lsiqo6SQXXnKi"
    b"p;W@BJPMW<8AZP}K_pvEwwA77$+Uo@}5qkg`vJL+YG2l6^tB+qpHm^ymrf^P(;VKHZ2N3N&uea&0Et4-KTJwc5w5a9^A<6K_Tf"
    b"4|g}E>+H0Z*fX|p>{_M5TBWq=3nkL6CAC(tBA%iKt%a@%|Cch_(igg={(6UwPA2BiHa?&j;u{8L#GbG-o1#7YPDuS2jC1sv1pz"
    b"Pd_G!}52=n@crEu%AjU(#k1GO9LOg+PamPG6!r$|L8^oOEBPm3xIcBd2x&{{ksq0YLkeS0x6@TIuc<d8~o2bEWU($HBq^zavK)"
    b"DZ91}Cz=qEFIDssy68h6{J_eF9A*=@uyUJ8RF0t=u4XCb>fhrYAqMDI%@YohM41Lq=aukomKEV<91;Pw~H1DjP(mH#ZaL2J13@"
    b"3CFFiq;uTmfm`4AZyYTg=bl6_`d)9|s<3j~6r6-_YmNv@T4N-?-mB^$aeMS?V7m=ppCG62)!AhD>shgQX5`<_iPhe7QEdaT@-v"
    b"z{ZB5zogniG+fx)%?l2*{r56-Ti*!2Z8!LBcn_IMKQPagf{!kYvYatCwY4J$<6xmLjCW}{+mMF(8dY`>_pR5k#$c$v4-M4w)CH"
    b"R<zfowZ;cI4s&iiyvXt<1YD$WYBBN0P~i~2rkxK$<c(ulGt=V>)=0!!}sKaNbmA<<qc!uDnsd>O_#`}xxrG$nmK24;l8O-Un{&"
    b"?7sfSZCO>V?D0$iBH7%r}1=r(G8K}&tUokrgop-i`-I+%N*{pV<he_C$SIabEE8d2HLr=iquUG+p+9X-F=%%h+X;mH0{PZd;0J"
    b"UGCWk))!K_$B)3bbLaAq(D0bIL5Cl6C35y3b`Qn=+`fxHOVseo9W55=YzEM3gct0<?F_wf@f1;ywc#2@3mpM#MdwUb?@cq7HOf"
    b"CJ~Uq(YpW4!*Q01XhZy)4sb7f_4|8YpEmM<n`N$5{jEvhsTm{iCe&6s^U&@?_fBQop&!HjJB4Malo2Yf>QPvorO+ULG$3Mfu@N"
    b"YRDNdqUz%ywn36iKQdt`ppz^`>xn)e)kvLD2#ukl8GvLYKE>c>0L^F1zCcU-R*ku}=T%QmmfvZLSE=Ew#`N1MyTv0vBI;@*VRL"
    b"%942vs#)FT|VWY9@al9H<UBOKQ_4X>`0WU^3L!w{*Gsf=;Tm2%1E*gq*-~VaCV)blI9~b*4_(JJZGmi7puCdaAKbV8^bZ75XZW"
    b"YrBK=zML<e`g53V)!6Ks@hKB79A^dZWI~k1VlBW2*pZ4Ddgt0!>In$Q{nNm`G|I(g~e%^Hb?VhgUFS^otW~;|KOFq%x%%4Iv=U"
    b"b?5vje%(q_#|T18FiyntdG6FW=d|ujKlBl+Am-)@Ag_2H8h@^~C#TST<}$UY*UROu7|<y7{$rWW)A**6rl(zq5>S!cr#a&MYH2"
    b"Vo47WVM%T~rhcCK;!wgXwe6F!Gvxa_OcQ#<#oz_H9$c~Tp-W7Y{XjBwk`iU}G5e<y%eJR!DI?L&O~>zl-;f75tISpRBy<##$C8"
    b"u}d7o%KK1+)_OM~_bN5wOl)RH$q+$*qKK{u7Z*QCAgalk<`d)0Pmnx(f%H;z5}D^h9?e%ng>X?&h}?l}hzWx9aNeg5eg*w(Mi^"
    b"{Jpqz3%W^ho9u$Vm8=pZOL}d@`aSYV=0m+36Sx&XQMjW({}Q1iZGVSb}&2~g~Hj6yh^{blwRB!F=E$L+?Q5wvHV}d5gx6}OTCZ"
    b"$aQyX&)@JT5;&FQPMOf0~3FxWYOAUV6<(I%JN9>`p`!KhNts~X-yIVH>wD&I8^Z7%&J)Pz$Hmph=B&UTrI9}<^Wh#@-nLNHloY"
    b"Ztk^=|QR3k^b&YS8SOM1QcL+~KoPx6`^yt`K@9OHns_$D2q!sItYxR^44i+S&i8gA=aYa;2{h|9^%2z(K$L4VkMzHNTSTDLe?+"
    b"?T@Sk3zY`(5Hj-qfpk?Y{<5>6y{+A5t`cNCR5k*VqXIUr=iRmw*8ls9u~R7HRO;5anye)t!MT?ocuky6C8bmCs!pexS5GR1ma="
    b"g3okcJAyM5OQ)rqcMf9+^l%N~dyyanG2eVvQ!&zDH4y2es#cWIVevOqpVRjPS%k|FSq?_74-{`r%whM(*Wdjj^;N`T;==!aoon"
    b"*apI{M{{m_w>Xsj->bAv(9I(4S>@;H$J0dDD%HqEK(0~X3o_!YN~cFZv@xLI`f%5JU4xm%uuh0?Xa&0?a3xGkM6>IK%j9HYxjW"
    b"AFMAA7^IM*k{rI~kHA@zQzVpNK_!>Qd4|C6)y_#*TGwY@;U>Z6qw+h6x+H<Lpj4hVdIZsQ0JEI!Q7{VsLD`8Y86rpC`YY7bY&Z"
    b"ZHxC=^5(vT7{T#w+|I7w?5I&ZCzD2~)kSW?&5mb4!-{Sts*-ZH!N6(Hel@j0NSb`vF+rw!Z+LgMxwZ<Sn&m>m~skNJf^kwuMIV"
    b"E=J{EV@PqGCLfgmGEf%cus>r;jf&Ihj<jM0O*(q5Mb6dUmwc6PX{clNT^`K)Z;$&p&q*|XGbX;9#@=s7gu&1)W^4&>XUuYr+vn"
    b"&PRWN(-P-}UA@Eh81oIx_577ZiKwV+$dje$WF0Fz>B#(QsffrZcabMo=@%M+39ZSt%_@61~u7+ZVP=oW7PhH)caC*#mR9&i2(F"
    b"U|TF%HY1iW!rzVtWJ{RTuHr#*^6Kub+t{q>A=6QwlsrvseQj7=Yya5c&5q8=|lJSbu9F5<|0W~87P&RmoZ~~*>_XhpJr;#8nc2"
    b"8#ISN&uJPVNo@^loxuIuuam3;<C$v5j@fsb$fQvt>In#=wbyXfaV*osw!DZhAX)$|yGEoJhMZyD|IEkgstxkYw#R1oj!*42WX%"
    b"C@t7N4+GVHOtonzp#w%2wL%spill-?4v$pJ}n1@+G*a>@nb}ZA<`V<F;LQTxi<Wk7rm1d(bmL*^Y&2U2unFqZXzKNbY229NU*N"
    b"hP=zCtySdT@S?Jr3hgLxCdUd(%9E%d{3Mm<(X_8QvOe_i1TDi+GVZm&woCX<c8<d%_pQ=l$w^rvl6+krt*EYXz-{#L#5(!kq~0"
    b"|4(7=kU>BxmUFR@!}kL}*$ced`<jlT9{h;)pfN9D?0&;OlI*r*FdCvc7Xm^_&XA;ApNJR;YV9&SyOTCyDCmhBK_JQVp;mCTEee"
    b"qf*6ShInIb?ec~6ptB{Y%IxwhL7?w@+%vE(IDDM*pdVVrAxKy`F^=2M0A>eI`}h#8tL;w4|lBp?J9Hue-vQ?NQ+=rjM})pi7ye"
    b"9956Ldxe`uirxi1-?sy&EkICNAm^@K`7Y*RyIT=0_2w@NJF0d}sb-+k2OhYB+M-SjO*fdN=lfrcwXd9k}A()}5GT%ofy61b2z8"
    b"mQ7I1)pDOormwuudZH*?`X*ceLk@tZ~bom*3Q0(>_1g+M0EFYcPGL%RMJ_<T3_-b{*Fb5!IB$oM&1<{5ZfcCq&ZHB_N}Pm@9!C"
    b"_zJIPLVjnXJpO>01_x{Va>(LCbGFO_>~Oq^hJWWCF#{MjQh-SJ5wtTcsDr=S2%%}&(<R3scDHSD%TB{X^sT>%G%k6fC!_OJBU}"
    b"<-reKC~Q}*&bIN*X3!8hFLfO>Mj+Rvas&1J2s>3Cat(s3}*K2HD>UpNQQ9gv2^QB#;Oom0aNPXl8NSb`YhyQ@NIEg6n-@WD3Xe"
    b"=-}97w-?cGHC-HfXxhgS?NY@ZxsA9&c}f*Ugl1TNNiAKcF1wd;|R14yrTJ<JHQzUl3K1Y(U)-OcqLhJgW_<Ulb<tJ;QO{=*m5`"
    b"D%~9u>+9TeX3V0yhlKjy`amr*{N6&_>nRF`Jo*7U2j;0AiDE_yXhrP86?@;fyzpP|DXvB<C2~CnOceTsyEP;|V!XNd0LN2T|HH"
    b"WU}G?79LZj!S4I-{9~in~GTLHdl5vRw)bzrM4CN!H0ZS?CW(w*x*O3&XowXSR^pO*1vbv$4=|ry+j8F}TTT;VbaB5`VwSZdTNu"
    b"^Rq+<KbWeISkvx?{Prvn(c}(nnP`f1{d+@jqAh3M5)WLjiUWP+La<_WO2l|)z^fwXMZB^|^<X1vWJcP`QF=<<`R7movS>BQIep"
    b"ev(QN4+ztX`9rPHVh9T-;oFIb;5*uxElx7-y0zedkwgwH;KcISAPX9u($g}23C3}8qrFJ8ivkGV>fRX7%p;}Pxgt?)vWzlL4!l"
    b"C`yQ1Qz=B9+Q7$dU7VRQWqvRT%|WU0O&N<pI=3_vONKgkn!x@1MWJEZHu2V2_)bK6<LEwe0MBXsH3dwHwo@;KQNp{;wcNqXjW!"
    b"l7**6~dx3v#*0)01$SUskBc`Jloi>7-jEep5*f>fl)9s#3ocBiQ%8u{I(Ddl&H4_Q_uku<9T<%J1zlfLmdWJsvcBa2AlL_dbd%"
    b"6RIB<g90*jztWHjFT})n`{J8Es+4vHXwRVCpS-9a3Rrcd&NY@l@rK%8~*`qfAtDhl7a_s}i&HD;7v@h#<wc*a@zx$izREl(1Y&"
    b"M#SYzm(E7CMu_K{I_gkKA&Fj!OenA7`y>^mopWUdd--e?WhSc3tgsZ|jBZ+*D`gHq+7X$Nb`io1TZKpo3Acow1s3n_3RUonDGu"
    b"GrlJ-ni8CKkrft9laQ9%H70aXhLOA~lvT6Y~@40e;1UMoC>`CDjj^t!r?@;TIyzRYApDg@jBUDiEr&<VH`VplO7L;y;Ilw+BfW"
    b"^dm_GGXtg5d3?-bEujGRgz_Y=F}WN8f!D9OWRZ7mnBjGI_yzQu7<$qA}0QO@#3g(^olBr65^cI)F6omK?k(?O_coS(8{HrnH;P"
    b"UU;OMjt(UA9w#O>Lv+*Arkxk~&r=lp30_xc!^*_T9zD`36q@oK?-SOLNCc@<|ztaY78<Ele1|>SmP#z7eWbJ)gxR~PvP7iq>2l"
    b"gHKOT2NT5lmw;Nw%9kI`-FP?4k>_oM~A#znZQQv&lC&3)Go1C_^H-z<T~shwhXfMY1;uqdmIXcW}fJ&@mxVz`^ZcUUrSIf0BSb"
    b"vMO8MQb-r^3dzGp`=R8hOSUuFjYbVe&L9R{Tp&u}6C{&736^U&G(Ah9I3+_h7C6hNCn5V@zcW0<(RaDT?AiCc#9p>1tZB;j9|w"
    b"}C4&{i3n>O+M<E6gA>K5C~t;`ls5RI~{%6*L~Pt+&*)>PQA&Wy0yYN&{WZqGW^;p?qu6)1iS7;t$*Mw={6x`7I$*gpEN-bh%MA"
    b"~N3OR;YI&I6d!H;)aS_Or;mNg;e*Q(c2bG$K0bDZ0nHhJ}D}4IVX3GjOUS0&>#8)$6&CrUImO1k#`PP&fjz)y==pIY?B)t_N0D"
    b"<KBJpA9s{Q$p6;4e0$idsYMBi~Q%sqzFJuU03Fa<qn^DsegmA6bca+m`kYhGS0pJL=<(6NHG5I-Gb+<_$nFh9`?sn2`U)+q}F-"
    b"#2P>Oq>e2{&8>>MRxI-xc8%x?Kj3>Fb7@XI84>)&8D;9-1d$=$72>xF#6Odvy$YaZB94)|4iq<M^wo-Y0S>6x$8K^R%Nln#OOL"
    b"whDmWVmDi)@oE-Ty)=aMI;-4>kotl>PNn>oTW)gcB_@Xv%KaVPrufu;>c3@@+nN;tKCDqeulO3T@WCx~o^iI&pwoD2WBXeN(F`"
    b"Yu&5Qm|T*poJy;BvW;+Ws;6f=A?q${KH`{{T8@pnX+<ll`)zc1Ga0<Jl%1L=k^%bzWRom?wkqbylI#ss^17i*=5c{4-%%RrJ9V"
    b"H|q);kv@zx3&Q+G-mA$o`d#b6qWV7JPi?w6QZawd}L^|{&Re1)lZ?x;SJ0(oTD?v^)Z$6nR)N&<@3&_I%xqxz5DpzIme$Z1ayS"
    b")a6AZ;ihrND6!aptLB3S#dDG}o++PE=^}tXcr*4oZVPWZEHh(FQF|)p@qJRYBB2Vrjh~XLrg`;>KGx2ex#Xa(k{WD!7jCIQrQ("
    b"%03-?){|;a3|Kb^e2@Co^=Z?`({Eg^VHIh~~n^FGiVcSH+J#X&K1$P29}D?!X;8sh-xRc89n*!)|awFpvm!#g=`CATCVv9g?P2"
    b"=x$BnSBTX9ha7?&@LqE@2KrM)F1&7cV0uPYl&W|cmTV>8nvzXaPOX$pJ;b(|kb7C-yJobWT&JT$y1r2I>SM;YP2UP6xJ6*<=CC"
    b"+mUu_{UUwRH{XtNh-F!tAP#NL+e(Fwgb;RvrViL7uxuPld`-|u&pZL|k7ie0tzm~XR5Mmi}N=a1X*v@OW6w~^KzfzYzrdQ6VH7"
    b"mHkyPWK(FJMK13Pkw6W@=-PNgRGs-DZ-ck;vDgzq1f9q1NM<ZYtn3ne$PwD(UIO*ze1F<Oj5y`jPP1wU)eiVv>iX%f2;5;7Lu&"
    b"C+2j96Mz#T(A8F@F8UZ337k}UE`IjI=vXs~6sF5u$a~s%AmP!B{l4k<l_A9vpqaj5vFuU|6z4>Y60G#KT__Ou!*ux&iePw~CuH"
    b"sJe<$OQoofUH(Or+I9377uP?!u+ZgVvb5m4p44BS|A1t;HY8`JD`#Cw7wS)|R3wq4gbF%^ph&Z2v2T_Hlln!=_Y1P%d2sBNH=p"
    b"IRR1c9TN%hgz_X7^(*ML*r!waNP%<{A2F>q3FU_WcL7lW(!vzBcP^aUBM>u`Pg75npxI$z0soFm?IAvfq5<`4f2#*JOW7;<LFe"
    b"DJG5##7o^-r-f}2U0d;Z`~po3^e!MT8+(#o{)NF(|yUXb1HT1U<e9CSrJB^vP<I`)i1wl;GDvJ`xwxqiZR%$|rk{aPoa5{j8|1"
    b"m*44X!|I`@+~KzkQLNHK>a1C!roX>jk|@}Slfh6)b18oLO9mn9*>M-Q<-er+~chq)P9#alIhIA7(x@9sDBN(ic4@-iBiip^HIm"
    b"-z6Y`apnzPmQ#2tggy4IZqNd0T%uyEG&$F&gvbQx($e@zzkWr+yK6}{VbwB0AE)2Ed_>45z6Vhaddb~!SLtQAC8dJNZwydBb)u"
    b"?<8agC}B=C4>761;Bb0L+ssha@E#1Br(+YbnJI!SI+S&2(rB7`)A_-`=HiA6l9iDJc=qX#0e>XJw>WM^=84k~J{AM3?ku1}TKP"
    b">#yy;)yGkZDYJJ6%ypaWW>zs4Fn7cVQZ;uXEgEMw&AU;^o7<}rMjy#UmgUfxI^iB$N||(LyG#yF(M)8gL{G6Kp1haas4TV`P!o"
    b"J5!w;<*F+f4=nmZ|w+1+9t_)m0@Mon%Lbyj(JJW08k_5kuk1k&}k;ab2^zyQJ4{KV}9B4pAH8e`NJg7nNowFs5ChFw~&QjSfvJ"
    b"2XIC6@Wj5k^087#OosYfY(<_%~8x1kPmS!SJMJ5%%SN%Rv)`mh!^%!X!Q9qTUaOn%t>Hg@KF?_BZ?&u*~01f{Kv%Lib}Bb<e;t"
    b"KAg=YKJ;T0YCA{LMw`7n!<)$9B;*ux)=rJ;(XchJT0i@8Jmh>&-@txUcA$=wuy2^pM`jVE66AmA<L*)uNuP6HZKc3!xe5n$8`G"
    b"VUM8Q@)6yP8i*b1B+dH%0~!<Us_gkuXr<5-Q~T#JP`_NMG+1&O#Nl^uCSd_@<TrWMoGOT9VQ<QC}5c4qfb%Bb(#^ymt$9lwi;J"
    b"O9u5SM{AuqD@P|`_dezL!<Yax@QxttE!$86VqyV<Ij*04d)~-f$+H(&409}}*$}s`R%fQK>CQZZ)!UuaVQ(p?TwgV4WJMBF><_"
    b"l-Hm$f0d)b-Ky_`m-hrhjENtL#gwxKNhu4GYz%iwg%0&OXuC@o8~u+(E2NPP_qOmut$TAVYr{yqCJ)f6k6ZM6CMA;#~V0A0w9B"
    b"f#NR^{_>ZCETP?QB0jpR5V~mq0}KRe{VELM#Ii+mm9e<k*V}F*6!zTL@xc}_U48Q+1_%7URWvZSp59>USD&~yQm5;?Q7=Vf2<u"
    b"+YnX*ZvcID&iZ_)=n#Xb@l)HEo3EEsdO%oflI#_P?(OD|BnN#6V-vP<?e-%NB`hG(XAI;_7VnoeGTL|yk7^o@w|5-@E+uXHwS9"
    b"MoJ!Xj7#OLx<^*0GpS$X)X4?>eOUEOS@b>ox1{GG(Pc$Mdx{qCSF*wxb2M3r!yt)Ij^9Ogh2G@^US)a7bt@r>{UdI)0Q<`j9PY"
    b"f6-FL6qgVEZBW)GLt>{<y{b)c?*eMOr%<_aLqUfx46+klb7uuq>-?ZkDTuekPVT;Y#Gm4ruDzaeQ(h%?*Ayen9AySr0cO2lB9f"
    b"WIB7h2=5Qg;>GBP&@=+o||cA}zkuY<cHw2cI;gl3R6SxAKR^5Qt(emFw*CsYezB^<vqH#OX;BX%<f>HqE%pDJ$vs29k#Sh`F7y"
    b"AEKQJoKmp+0I%p?VKNfZP;QU|0`$?!R`<3TLe2bi>;TnE<|v#jz_LI^7VB9X6R18JH)7$>WVLY?vtSm)o8=@2!TY^IC6PObF%~"
    b"SH!p@#&e_-~#I;MZw`kC0Zag}_)WY|i6y72`if$xdnQ7YH69r3kl_JY8P=JJ1se_OPumZs#%2GWAGq<Ju0ihs2uT7iRt>_R_sr"
    b"U(|c?m7Fx8sO63V8x=M<Tn9@eL>oB1``xdnK-zA$dFzztwDb@wp;&9AOXv2NAFmtPW7fKv;3eL}wYe90?*-iu<&E_Kq7_ScY*v"
    b"%n_sfij{D(%A?enq8aY-aQd~ju%nV`&9Gnz{DC2*zIV~^N(DGTNY;(<&05pAm@U4(OHYhJ!_A}faWUOG*AZc@{+Oef8JBLtxx0"
    b"NCwS_+q%fX}*E%SRQwH1bv`Ju|r2!FvKr9u4uTC(1GiOf*&I+LF5&1C5XC#GHU$W!u|Q<WIK)Xka|?}ZbKPU#m%ET6j&SsvFnz"
    b"E>-Ks_X9;F!i{jRA(9Z`y;EghjdMoz9VR+1hd{(AJ@om&y7TNe`etMBqF$$w7TDc8{F$D^()oLl_#cKH}UdidlJ8nKwY4EW4mp"
    b"nVaq#|&OH_SA5SSBu`gLwXzjwtS4NuT)y5PoPI4P2hjhCOQ)*H3Lr&5v*{6nfxrf%h<%w?YbO!U<-iAst#&%J+U$4U|NKDUaXn"
    b"b<9_LH<+;q)oUCfP%?(sgoL{u$)^h;J~93;@B3+FRQ}8bPu|d_OV>AN?bR7uLl{6jL|3T@}0pYU&eE>!WoCsg}b{VP)Epb|i4p"
    b"mPx9vQS-EhiM9m&?usM-;kFO#@!ZCP<xVp-VN7}^9N>!YKdK{JzVCa)4U?i3Q(gDtN#xD<kD4rU$S+@?fBBS5!Njo`%PF=5PB2"
    b"<UhxMyX8X?n=^PI;-%Vh*y6C1e}oSNX!vP87PJM3=X*n#TpWF_YRE*a&(uFchYK6m6Q)WbF4)zUa)#9G^s&i1sy!OJh|Z3V%}4"
    b"$0?3&KA~OPBE%Ppq@P;odv^pN(h@rbNB@rw+JN#k4-%D@w}xp1{@PZC`q|(8e<SSOQ-O34w7>S4!%7OHASmjMg?Bd5*r~J&tnT"
    b"j7}cUc3K8~ywm0&o_?A@YC5@iR6A=f_Gqe8rn;UowNcpR!<5B)TN%~@<2qI9g-Bw&{X)W2m4vRC)zWfA$3%6>$3!x3(8h{6Opr"
    b"D<r!tsqGv`l<3WirUXWFh}xHJs%v`q8B9t-qJ^>PM46m`#B^!66P6O)_G5L2l<=xVPHG7&*6B@|0&{sOqCcQ#|`fun(Rhe<^jo"
    b"n~s3n0XOVtbRJ_<p#sZf#wr>W#80_t=@g&Rf4V{mp3M21Iy5&ocXG^v@~ZzW5^GHslSks)7UwKqMkhMj8bK$-noJdXecbTEAsC"
    b"iC$I99ygr`8@6}9faNCgWlA45H1X#TgTK=Y%m39znY*nBu~hR)+Cw#r=N$iF`}a(}ZTOh5SW;A_*qvf$^8aBMw!A@1npR<Cc{H"
    b"}w}Kj2#)tqeMUVr*BWi+vKZRGXggTzqACJp71T^K&488r!`6A<f?pj>#r%IPWmH|dfnhPTi!jO*moq{t;!U9M<{kL^tM)PUqhm"
    b"*j88$l2lOR2IgHl!!G33<#dTvcu2bBsAjoQq*C9lP^z{hS%ORC!IJqWG=I}E)Tkilr^jB8>DvP$Y-Ue!c*U8vYBhyKBm!=urp("
    b"eB}&&6tZ#^s8|rbxx8CTDDmK`!$AC9z$}Db(i<$-uFJeN#N!OIa;|xTokdT$G}F@gn_d7xh{jT0>;Eg7KcrG~ZQ_h{b2?uyg!z"
    b"d24$2U_c@xE|M1o-)#-0(TB@>Ty5sDcW&Y>FS%@kH*vjH1PbH#hn-Kk@5Wtg%jE)R_hf-8za!M1X=<>uzicXQVeBU?wF0K!NG="
    b"6^wpVK%@y<TazU+AZqIwNcm+n8qBl$6Jk&w-GppO>5N~h~T{&S(}NK_ZNh`z`5)iqCP)@))3=&LY^Vt=2G`L!Kbivt)_fGgfUJ"
    b"rp`8!;D}Fz4&FP_J(!lLQ}r)@XcwnlE8eu1^vX9!6qkLznQ2HkN?&n4y{kxq*jEC5n{(bbAEQHXPD%4L+O$kOn)7vn88=--&t}"
    b"b1Hcx96$LRK+iwi23`(eon~jiC+Mx15e)v8V7GGabq1|Rg`XvQC9{XKvo?9#m&bCB3Q6jEE;3XqcRhv(wgjeIgg`2wZh_%eEi%"
    b"XZ#ZnJ2@iQXJyg=vp{<z$yNSYF<-OCETeg~P0KLXi@o;S?1PA$v*Eu>nIyeb#vHRPQ#R_L{Qnj(41cJPOa7I#;m>IicNl0AI`0"
    b"AvBr5DFkw+`@YVCb<{^n2n(>z6%Z`dv1wvgwpntmvPg4M>OE2PUf`H3l#9)iRQL>L!T0ZO1NgNdwA)k^)QB24-+4y2dscnhjAH"
    b"dlV#(-Mo<jGoeFQF8BmglJc59Jx(<8K4v9Mx&=NwJ_jbLElh~j4G*_fan49B3PWBxnE_A6|3HXyqb+y_+<VEb;0Uutk&;GxV7%"
    b"~Aw)eN8>eJ~r^DAWUevD_+*AY)>6;dKx&Ke-n2kVBObgyaWKgE;r+G4*Kn`y>=y~EVMZ9i>GS^m-y=~FeLEgsy^;q4hb5r;rUu"
    b"t9W51p_XNlpd9RI7xU$bu)St4Dk=@LldAHxvaLc0EW3>=&Z2XNbU>Dq;_7lwR97~(ri}NfZx8bJbc9RInLL{~_AT*2bKA|3QA9"
    b"#Gt8xrLZubYP&gSfXzJZ{Lox+Q;uo7rL^eoB0cdbx%SfESNoHWrOb>V>p{j=8JFuSK5)=brcp3Ru@uF0<)9BWDRxlq@!y&X0ZU"
    b"NU)RuofVzdZCfVtdP!#)qcn|sv0cLs9bTxRwaD!AieTxG@MXk)HK@(w`yAzpmxBY{|1(TLLR&L@1hBAk;w7_`YYgy?0A2Km(w}"
    b"#6Nr^(1&pfsc7flehR~9CP`<N22e&%<V+-5>E!(oxkmQTY^vD}yvj}M4KjhNU<r|f!Xj`_U<E}(7z(4)Vc&#O3aS0?sh9o!nS<"
    b"ZUZGr2(Vk6M{XD%~?8ZMfCSM?1gI-lBm3mT0^%DRn#V1(uxB7Cbl9$#@ccUpl{ff`k0E?F7Jg(kdI0E;uQ5(GCy}y+HRb*;gf4"
    b"@J&!iReI}szY{<XOmXqqsJDkd9p{nT|3lt*L`E<v078n(jFqtO|cUDhjX7ODKI{GCQYzwwP3R}k4bF|Q1PBhE+*T21g3cRgt#u"
    b"?Dchw$C4r3a|so~~LOyd{dcgI8lJRm3u5SqoVpc)Dv0#6SN6QRL7bediLD{(E<jWqM4-%yOt4ad*$ioy3~;dl9weJu_+ofRpaM"
    b"G2H4Tl(+S;?FYtWawiQv5r)?WL2}M+7+@XZIp!l#2W|NR`6>(ULd;##Z!BGTo$KVdes}8G$TbC&pW5$dT>O+)@;7$4%DX)N0y%"
    b"Lj@dOL8au=$l+CeOU{9BS2Q}{DFgk7d-%TkE6@9AzL=|xS$<8*1!u4w|qcxQB^-a4TlT~47gk#o<AebC5l(3;9VkCPwwOd4<$i"
    b"h1URm67TkQHQmMGAxEyErwJq@@dn=uEHHpdvsH<9)Au*Ti)_tYCQFD`w{POZ;H`_sT7jY5g>7&^x4paF13y~XY*EX+XMc+2gq<"
    b"uh|ZrByDg%IXTBf=!J!!j-9`=<!8Y#@<*ocftG6{au%p<p$+0eNW=_F36ubUp5@26E_RSVFs85cPHz?8G@QI{q3Br>YAGaw$cC"
    b"-2!#ulf!dG_5U;yyCuHA^rtCMM)r_MNUxb;g_F3Un2$(0qmmQor4B(YeD2UZa?O09%h96_Xa*hEpH%qc!ht2}$RRwDtL3Kx%<x"
    b"d&M=LNvLjD-uK%!1OS4DO65tQd@$i`(qQ38$ZV4C(v?u6q+v+24Ee=xxCQs3G@5EM^)1ijWVUgT3gAm$26BBBuXHzjJcp64KAm"
    b"_YUhyShZx-(4=7-v4V0Shi95kh?$fR%#nf7=qus|);_6!dd$(7Z|A4>2_30z7GnWB58df2Ao&9-$G3U=CaS%BmX+H8x1e*YqqJ"
    b"CtF~ugst(srC+NM`m1>%=^U>oo-TPw?|rhQiMr%yaVNWahSB>UiOH#;u1K8doV|rqFZrmX8T=>&9jLmnhw@rqY&&92u~|c^U9x"
    b"mY{|IS-Ydkx8&wA}oCWKTX|qPY%$qE}huOr^e@)pyYs5g0&Gfd}bpoHG`vMJFy=fF4(m2buaTIHk1~R^u9tej>MN4y8{<e9A$?"
    b"H37abqk3W-ZttV-1s9K1<Kd?PE0;UM6C?l#aFS*7uuIsDmsmvIV;q8wWht@K)58t0`X9r02L?zgyfY@@G4Q1?~Ml!%39WC`Qlf"
    b"09=?gYXVzs)jb_FZd=g|M3!YI{_`7<T(}h`u`k`g_}H8HGuf>LmZjZat|Wg_<s7<n_RID+BVsHgPn@dBn7^nmV<>toQ|lMfF5e"
    b"slc9s>sRUac(|DTQwSz=&1YnI1mHAzq03OXywvbB$6=h5fjeZ8#+j<fV)Zu45PK%7Rgu*Ri7T-sVxaoHMD%Ww&|zchJ;AFwdeA"
    b"bc-Pzyz@S@@@s<l{WKk-*P)IU-%HXR0f+4*BVT7@U<G&{2$s%i&;O1bfVn}uQ5cy;}1onrSbMSbPY3YsIP>D%|Tqd$s93rJ<~;"
    b"?Z2O!OSVEFhshZYk!g8r;9wf!U3Sdh?*MDcfm_&Gx(0cVGxp?g4dkG7)cS6q>kr9xyari{8Ry|l?p=5bitRJ+I5|Os@$=7$Z%("
    b"A@XYO~9f^_``JwJE8cwx5FLiI|hCYeC|;01I4C4U)*RH^22LMWtToXr8QBcN05I!F_C&{I!OayX~j?;T~J1j|IYjCwqLOhFV6t"
    b">ob8EN!Amp((5Hjja6iupN?T4G5*~GZjP;D>g~6dse*K;fH+I?wX&rRN&ZaH%5H|$?=;f~8JcZzT^n8Ph{i2HtpYWp-#_P&D$;"
    b"ptx~>7a$@l`?Lod=E?=A9jpU~&SsQKE^MHkDU8J8a;97e@BBQkv-O+TixuK4W(eH94>9FPiu{PQ^qcco&iDO>fC5hmUskMKNFP"
    b"|2O$JZuVFRK%e1ZCd<4$aAdMU{FWuJZmvaS<uQO4J|s#_x4^+gEhq;yPGhqfi@aZGXe`wxzxnPiK?icaZagUZ(Au?9$Lv6q-7("
    b"9>Q#f-5EZJ7oS#N|P|rfQxE`h-2F|fKVpJ^P@F-7E=+ZNY*#~^sJXYue5BRb5<c5zly;?`gY*4$W)1hr;&bOdjYOB7sJo4IL!h"
    b"e}zqGu;G8#_D?yfz??x3-V-{yTf5VDWVCd6`)FqA&hQ1dO$8Mw;bz{?S{g1~W<^R4DRon}4<pnhEZ_j2dvB%M<3?SN+Hw4ZaLn"
    b"g>NC>;i2$NC0<Tlzu`!@&jvPpH{WIaCvl;?VYGJbQ#<+`>v-O<_RchmJJV7}hk?^;%P!fDOCyq_38LqTI8%c~kWaNN-rB4#nkn"
    b"d=8rk-<?_z(42!EY}qB#Rp0+t?$A*y=IWT&RQLxLA8G>-w@7fSav@gY>;DPh`x`%EQ2%FL|~-2*4ctc5@}X>k1D5*Xl+P_HR7D"
    b"ffK~KKQo>N^|p^L#B-?M-5{)`^)sSMtD1Vo7KEz9)(D}A(ol4b5f;fIooi84ugWfojJ-<#xN+UcsjO7$XzCT%dn_MA8C>a2-D?"
    b"DceX@>o^TNbKaCkSdIkcop*6hy4I{m)1#9A+p*#K16C7+SHHvbWi5qP&P}yaX>qoX4-q+^aC+qs0GLl4jAyNeQdD8yAb$PF#2y"
    b"r66q5V59o@YAkGp^$Ex3%RKP+oUTqqVx_z7y|vTP&|3w3kjJkGTH!Fk)3v?<Fz}x6!lpbuCgtg$OP|3XhtLrQiUKUO8jNTx3$2"
    b"!Z^Qr5{vKbH*WM`HpGmaM!J54ic`ZO{oHZuG&Y>tf-*UA@-Gou@=RW#^emN}Xe1YYW9O(m?=7Fyo97(D?G71E-pVKV-Kcwd?|1"
    b"qh)6TO+{V4kgR#mxN)aTRBbNzu@sFAqsJo9f*uA^bF8xt&SGPS`@j77fhISRTG-5crWBmw?@w@z9gtFfdhcyx0u&eP0eFZAqt3"
    b"B{+WrChXbeJ*!txp`;GsAFH6fKl)6T~c?DyMhD#aV3HiM6Nwr>Shih5#n5(2C(mzRMYUv?R2_%udV*dW2gJ)j?3jmJ!4}dhF;H"
    b"RCggT|%ey$|aA%EhbhxD^GHDx$p><aUWtr%Z58vAc?q{9+K7*q=3f#+ByG=TJDM;HWPRs?bxctKMzK)bMa0o1G=mN6PbJ8naR9"
    b"Xu!JbcTNUeaW^3=>9o(M%~F-5`&JXFC5S>sA<P+aEU(KHQz(&DO?b$$jtT=~1@Nu^uI9J<4P}nlS4t3d~t2*qUg?o@&dKGp#gq"
    b"HP_W2W7Ra=JTs8H0qL32M}_y#Mtj@B^_$ihn??Y1FE>K3EV8^J6Hz?cntuH+X^g+pP$gB$WqxrtJ9XPXqY3)j6MNS&UX7CGa&2"
    b"dX)9*>DD_t5h-d1PA_mJT!%vP1+-wo;he^vK0>;;CaoJ4QuxW2ROkq_Lku}`3A7cZjEbNxBoTu$3Pi<v^o?%d`l7^%kFFB7db)"
    b"^9N77FWi6RgBBTeK4Xav3o_{iI^3ek&Rd7&q1+{5INMmjLtGg1bVMQ>b<wZF_olgB6T0KTaAKZ7QBr;mH_5v?Y6iikiU2p{JD7"
    b"wrQ71qAng1Se3eU^Tz12D@kq4k`svsBp7wmj|L~Df5xKVaCIa%-^M-FoE>;?Q>*x_l^Pm?(tVIZQuMhr}<$*}>WT$XLgC;-hRb"
    b"H>fheP%fG!u4xF90ZMb@_1js6@7mpqg<@lcxa~%b%T_$JX~q2r@2f03~xEm4f3%<=76RQ1@`H<BgykX6PsnJbp?{q{9Mc7I5`+"
    b"bZ_7uf*Rs7&VmejY)ie7Z>j*YFy1TxXlrqbWPfWG$ddPH@7CYnFY!My`Rmm"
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
    a, b, p, q = sos_box("1.017", "1.25", ".21", ".4", FIXP0, ".24")
    l, h, u, v = sos_box("1.017", "1.1", ".24", ".5", SMP0, ".25")
    require((a, q, F(1, 4)) == (l, u, v))
    require(sos_box("1.1", "1.25", ".24", ".5", SMP1, ".25") == (h, b, u, v))
    require(a - 1 <= p / (5 + 32 * p) and b == F(125, 100))
    require(sos_box("1.017", "1.25", ".20", ".30", NEXT, ".21") == (a, b, F(1, 5), p))
    low = F(3, 16)
    require(
        sos_box("1.017", "1.19", ".1875", ".277", RIM, ".20")
        == (a, F(119, 100), low, F(1, 5))
    )
    require(a - 1 <= low / (5 + 32 * low))
    require(2 * F(1, 5) + F(1000, 10000) == F(1, 2))
    require(
        F(13, 12) ** 12 < F(157, 60) and F(157, 60) / (1 + F(157, 60)) ** 2 > F(1, 5)
    )
    require(2 * low + F(1250, 10000) == F(1, 2))
    require(F(1, 4) * F(3, 4) == low and F(13, 12) ** 13 < 3)


if __name__ == "__main__":
    require(__debug__)
    validate()
    import sys

    require(sys.argv[1:] in ([], ["--outer"]))
    bridge(bool(sys.argv[1:]))
    print(json.dumps({"interval": ["1", "1"]}))
