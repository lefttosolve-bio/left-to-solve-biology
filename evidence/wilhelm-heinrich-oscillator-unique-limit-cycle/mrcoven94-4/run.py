"""All gains for 0 < p <= 3/16. See README for hypotheses and analytic steps.
A/B/C arithmetic from #432 via #591. Additional pulse estimate for mu <= 1/3,
shooting, determinant, weight and chord certificates below.
"""

if not __debug__:
    raise SystemExit(1)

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
        require(len(row) == len(targets))
        for target, z in zip(targets, row):
            N = slope_bound(A, L, b)
            A = F(target, 100)
            force_slope(N, L, u, b, A, F(z, 100))
        require(A == F(98, 100))


def check_pulse(narrow):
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
        if narrow:
            # The middle loss is at least 2 a_minus / 3.
            s = up(3 * n * D * s, 3 * n * D + 2 * a0) + up(t_top, n)
        else:
            s += up(t_top, n)
        t = up(t * n * D, n * D + a0) + up(z * r, n * D)
        return r, s, t

    # Upper bound for u at successive earlier mesh points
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
            if narrow and 3 * b0 >= a:
                # If 3*b0 == a the boundary point is in the previous closed cell.
                require(j > 0)
                continue
            count += 1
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
            if narrow:
                B = F(3, 2)
                if 3 * b < a0:
                    B = 1 / (1 - F(49, 50) * b / a0)
                require(1 <= B <= F(3, 2))
                budget = (F(343, 50) * F0 - 3) * R0 - F(1, 50)
            exp_min = exp_lower(budget)
            for r, s, t in vectors:
                cost = F(r + B * (7 * s + 49 * t), D)
                require(cost * R0**3 < exp_min)
    require(count == (30 if narrow else 78))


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


# Polynomial utilities from #591.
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


def check_coordinates():
    # Smith normalization and elimination of the two filters.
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
    # Two jets in (log X, v, a), the first homogeneous.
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
    same((L * v - N * a + W * g), 0)
    # Arbitrary minor column and the tangent.
    R, S, T = variables("RST")
    jet.update(R=S, S=T - S - p * R, T=x * R - T)
    det = T * v - S * a + R * g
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
    # q and U, the ratios of the three raw minors.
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

    # Reduce modulo the differentiated algebraic constraint, monic in v*N.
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
    # (D W^2/E)' + D W^2/E after clearing E^2 and cancelling W^2.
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
    # Low-gain ratio estimates.
    L = q + b
    Z = b * (m - v) - a
    same(diff(Z), x - c * Z)
    same(diff(Z - U) + c * (Z - U), L * U)
    same(diff(m - v - L) + b * (m - v - L), Z - U + (c - 2 * b + L) * L)
    same(diff(x) * U - x * u, x * ((v + s) * U - x))
    same(u * L - U * t, x * L - b * U * L - U * U)
    same(t, U - L * (c - b + L))


def check_weights():
    q, d, p, y, r, m = variables("qdpyrm")
    s = 1 + q

    def P0(z):
        return z * (1 + z) ** 2 + p * (1 + z)

    same(P0(q), s * (q * q + q + p))
    # The chord of P at -y and r.
    same(
        (r - q) * P0(-y) + (q + y) * P0(r) - (r + y) * P0(q),
        (r + y) * (q + y) * (r - q) * (2 - y + r + q),
    )
    k = d * d + d + p
    den = s * s + d * s + k
    same(P0(q) - P0(d), (q - d) * den)
    same(P0(d) - p, d * (1 + d) ** 2 + p * d)
    # -Theta' times den^3 for psi=1/den.
    same(
        3 * (2 * s + d) * den + 2 * s * den - 2 * s * (2 * s + d) ** 2,
        3 * d * s * s + (8 * k + d * d) * s + 3 * d * k,
    )
    a, u, K = F(3, 4), F(1, 10), F(3, 10)
    require(u * (1 + u) ** 2 > F(3, 16) * F(1, 2))
    require(u + u * u + F(3, 16) < K)
    same(s * s - 4 * a * (s - a), (s - 2 * a) ** 2)
    require(F(3, 2) / (8 * a) * (3 * u + (8 * K + u * u) / a + 3 * u * K / a**2) < 1)
    # High-gain reciprocal square. Its Theta vanishes identically.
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
    # K y = (1/A^2 + alpha)*left. Multiply the right endpoint
    # residual y G(r) by A^2 C^2, and y G'(-y) by A^3.
    alpha = variables("f")[0]
    same(
        r * (1 + alpha * A * A) * left * C * C
        - y * (1 + alpha * C * C) * right * A * A,
        r * left * C * C
        - y * right * A * A
        - alpha * A * A * C * C * (y * right - r * left),
    )
    same(
        A * (1 + alpha * A * A) * left
        - 2 * y * left
        - y * A * (1 + alpha * A * A) * P1,
        p * ((m - 1) * (1 - 3 * y) - 2 * y * y) + alpha * A**3 * (left - y * P1),
    )
    # Interpolation remainder of (P-pm)/s^2 after clearing (r+y) A^2 C^2 s^2.
    same(
        (r + y) * (P0(q) - p * m) * A * A * C * C
        + (r - q) * left * C * C * s * s
        - (q + y) * right * A * A * s * s,
        (r + y) * (q + y) * (r - q) * p * (m * (s * C + A * C + A * s) - A * s * C),
    )


def check_ranges():
    # Decay weights for the improved comparison.
    mu, nu = variables("un")
    same(
        1 - (1 - F(49, 50) * mu) * (1 + F(1, 50) * mu),
        F(48, 50) * mu + F(49, 2500) * mu**2,
    )
    same((1 + mu - nu) - (1 - nu), mu)
    require(2 + 2 * F(5, 2) * F(1, 7) < 3)
    # Decreasing b is equivalent to decreasing p for b <= 1/2.
    b, r = variables("br")
    same(F(3, 16) - b * (1 - b), (F(1, 4) - b) * (F(3, 4) - b))
    same(3 * (1 + r) ** 2 - 16 * r, (3 * r - 1) * (r - 3))
    require(0 < F(13, 100) < F(7, 50) < F(3, 20) < F(17, 100) < F(3, 16) < F(1, 5))
    require(F(17, 100) / (5 + 32 * F(17, 100)) == F(17, 1044))
    require(1 < 1 + F(3, 16) / (5 + 32 * F(3, 16)) < F(3, 2) < 7 * F(3, 4))
    require(F(1, 4) / F(3, 4) == F(1, 3))
    require(F(49, 50) * 7 == F(343, 50) > 6)
    require(F(3, 2) / 100 < 1 - F(49, 50))
    require(1 / (1 - F(49, 50) / 3) < F(3, 2))
    require(1 - F(49, 50) / 3 >= F(2, 3))
    require(exp_bounds(F(3))[0] > 20)


if __name__ == "__main__":
    check_coordinates()
    check_shooting()
    check_variation()
    check_weights()
    check_ranges()
    check_identity()
    check_strip()
    check_wedge()
    check_boxes()
    check_slope(F(7))
    check_pulse(False)
    check_pulse(True)
    print(json.dumps({"interval": ["1", "1"]}))
