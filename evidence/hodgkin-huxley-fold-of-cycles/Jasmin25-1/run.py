"""A posteriori 285-place certificate for the 1952 Hodgkin-Huxley fold of periodic orbits and subcritical Hopf point."""

import json
from fractions import Fraction as Q
from itertools import accumulate, pairwise, zip_longest
from math import factorial
from operator import mul

from mpmath import iv, mp

iv.dps = 360


def check(test, *info):
    if not test:
        raise ArithmeticError(info)


def exponential(x):
    """Rigorous interval exp(x) via scaling by 16 and degree-260 Taylor polynomial on [-1, 1]."""
    t = x / 16
    check(abs(t) <= 1)
    r = iv.mpf(1)
    for j in range(265, 0, -1):
        r = 1 + t * r / j
    r += iv.mpf([-2, 2]) / factorial(266)
    for _ in range(4):
        r = r * r
    return r


def mesh():
    """Piecewise-uniform 246-step time mesh adapted to the action-potential spike."""
    a = [0]
    for stop, n in [
        (6000, 24),
        (7850, 10),
        (8800, 7),
        (9500, 10),
        (9800, 9),
        (10050, 14),
        (10500, 36),
        (11000, 23),
        (11800, 24),
        (12200, 13),
        (12800, 24),
        (13500, 15),
        (15000, 14),
        (17000, 11),
        (19895, 12),
    ]:
        start = a[-1]
        a.extend(start + ((stop - start) * i + n // 2) // n for i in range(1, n + 1))
    return [y - x for x, y in pairwise(a)]


def norm(a):
    return sum(map(abs, a))


def tail(x, y, n):
    """Exact l1 norm of product terms of degree >= n for polynomials of length <= n + 1."""
    s = list(accumulate(map(abs, reversed(y))))
    return sum(abs(x[i]) * s[len(y) - 1 - n + i] for i in range(n + 1 - len(y), len(x)))


def gap(x):
    return 2 * max(map(abs, x)) - norm(x)


BITS_CENTER = 1040
DIGITS_CENTER = 300
BITS_SIDE = 955
DIGITS_SIDE = 275
GUARD_MAX = 500
U_SHIFT = BITS_CENTER + GUARD_MAX  # 1540
U = 1 << U_SHIFT
HSTEP = 10**100
SEED_SCALE = 10**600


def step(idx, x, T, J, weight, bits, digits):
    """Compute and rigorously bound local Taylor polynomials on subinterval idx."""
    guard = (
        GUARD_MAX
        if idx in (34, 35, 36, 66, 67, 162, 163, 171, 172)
        else (150 if idx in (33, 37, 65, 68, 161, 164, 170, 173) else 0)
    )
    b = bits + guard
    S = 1 << b
    tol = S // 10**digits
    d = (T * weight * S) // 19895
    u, m, h, n = ([v << guard] for v in x)
    du = [0]

    iv.prec = b + 60

    def exp0(offset, scale, factor=1, den=1):
        r = exponential(iv.mpf(offset * S - u[0]) / (scale * S)) * factor * S / den
        a = int(r.a)
        check(r >= a and r < a + 2)
        return a

    # Rates (alpha, beta) are (A, B), (C, H), (K, F); E, G, R are denominators.
    E, G, R = [exp0(25, 10) - S], [exp0(10, 10) - S], [exp0(30, 10) + S]
    B, C, F = [exp0(0, 18, 4)], [exp0(0, 20, 7, 100)], [exp0(0, 80, 1, 8)]
    iv.dps = 360
    A, K, H, Am, Ah, An = [], [], [], [], [], []
    m2, m3, mh, n2, n4, vm, vn = [], [], [], [], [], [], []
    exps = [E, G, R, B, C, F]
    products = [
        (E, A),
        (G, K),
        (R, H),
        (m, m),
        (m2, m),
        (m3, h),
        (n, n),
        (n2, n2),
        (vm, mh),
        (vn, n4),
        (Am, m),
        (Ah, h),
        (An, n),
    ]
    allp = [u, m, h, n, du, A, K, H, Am, Ah, An, m2, m3, mh, n2, n4, vm, vn] + exps
    small = 0
    for k in range(600):
        q = S if k == 0 else 0
        if k:
            rev = du[:0:-1]
            for e, scale, shift in zip(exps, (10, 10, 10, 18, 20, 80), (1, 1, -1, 0, 0, 0)):
                e.append(-(sum(map(mul, rev, e)) + shift * S * du[k]) // (scale * k * S))
        A.append(((25 * q - u[k]) * S - 10 * sum(map(mul, E[:0:-1], A))) // (10 * E[0]))
        K.append(((10 * q - u[k]) * S - 100 * sum(map(mul, G[:0:-1], K))) // (100 * G[0]))
        H.append((q * S - sum(map(mul, R[:0:-1], H))) // R[0])
        Am.append(A[k] + B[k])
        Ah.append(C[k] + H[k])
        An.append(K[k] + F[k])
        m2.append(sum(map(mul, m[k::-1], m)) >> b)
        m3.append(sum(map(mul, m2[::-1], m)) >> b)
        mh.append(sum(map(mul, m3[::-1], h)) >> b)
        n2.append(sum(map(mul, n[k::-1], n)) >> b)
        n4.append(sum(map(mul, n2[::-1], n2)) >> b)
        vm.append(115 * q - u[k])
        vn.append(u[k] + 12 * q)
        v = (120 * sum(map(mul, vm[::-1], mh)) - 36 * sum(map(mul, vn[::-1], n4))) >> b
        v += (31839 * q - 3000 * u[k]) // 10000
        if not k:
            v += J << guard
        u.append((d * v) // ((k + 1) * S))
        du.append((k + 1) * u[-1])
        for y, alpha, r in ((m, A[k], Am), (h, C[k], Ah), (n, K[k], An)):
            y.append((d * (alpha - (sum(map(mul, r[::-1], y)) >> b))) // ((k + 1) * S))
        small = small + 1 if all(abs(p[-1]) < tol // 10000 for p in allp) else 0
        if small == 4:
            break
    N = k + 1
    worst = max(tail(a, c, N) for a, c in products + [(du, e) for e in exps])
    check(small == 4 and tol >= 10**10)
    check(worst <= tol * S and min(map(gap, (E, G, R))) * 150 > S, idx)
    check(norm(du) < 3 * S and max(map(norm, (m, h, n))) < S)
    check(max(map(norm, allp)) < 200 * S and 0 < d < S)
    if bits == BITS_CENTER:
        matrices.append(variation(idx, b, d, u, m, h, n, A, B, C, H, K, F, E, G))
    return [sum(p) >> guard for p in (u, m, h, n)], (u, m, h, n), b


matrices = []


def sample(sign):
    bits, digits = (BITS_CENTER, DIGITS_CENTER) if not sign else (BITS_SIDE, DIGITS_SIDE)
    S = 1 << bits
    t = Q(sign, HSTEP)
    a = [Q(v, SEED_SCALE) for v in SEEDS]
    T = a[0] + t
    y = [int((v + t * w + t * t * c) * S) for v, w, c in zip(a[1:5], a[5:9], a[9:13])]
    x = [0] + y[:3]
    path = []
    for i, weight in enumerate(mesh()):
        x, p, b = step(i, x, T, y[3], weight, bits, digits)
        path.append([[v << (U_SHIFT - b) for v in poly] for poly in p])
    closure = max(abs(i - j) for i, j in zip(x, [0] + y[:3]))
    check(closure * 10**(254 if sign else digits) < S, sign, float(Q(closure, S)))
    check(19 < T < 20 and 6 * S < y[3] < 7 * S)
    check(min(mesh()) * 19 * 100 > 19895 and sum(mesh()) == 19895)
    return path, y[3] << (U_SHIFT - bits)


# Low-order polynomial enclosures for the central variational equation.
L = 40
W = 1 << 150


class P:
    """Coefficients and uniform error radius in units of 1/W."""

    def __init__(self, a, r=0):
        self.a, self.r = a, r

    def size(self):
        return norm(self.a) + self.r

    def __neg__(self):
        return P([-v for v in self.a], self.r)

    def __add__(self, y):
        return P([a + b for a, b in zip(self.a, y.a)], self.r + y.r)

    def __sub__(self, y):
        return self + (-y)

    def __mul__(self, y):
        if isinstance(y, int):
            return P([a * y for a in self.a], abs(y) * self.r)
        x, z = self.a, y.a
        r = tail(x, z, L) + self.r * y.size() + norm(x) * y.r
        return P([sum(map(mul, x[k::-1], z)) // W for k in range(L)], r // W + L + 1)

    def __truediv__(self, n):
        return P([a // n for a in self.a], self.r // n + L + 1)


one = P([W] + [0] * (L - 1))
zero = one * 0


def variation(idx, b, d, u, m, h, n, A, B, C, H, K, F, E, G):
    def pol(x):
        check(len(x) >= L)
        return P([(i * W) >> b for i in x[:L]], (norm(x[L:]) * W >> b) + L + 2)

    def rate_deriv(r, e, div):
        a = []
        offset = 25 if div == 1 else 10
        for k in range(L):
            rhs = r[k] + (((offset - 10) * (1 << b) if not k else 0) - u[k]) // (10 * div)
            a.append(((rhs << b) - sum(map(mul, e[k:0:-1], a))) // e[0])
        q = pol(a)
        residual = pol(r) + ((one * (offset - 10) - pol(u)) / (10 * div)) - pol(e) * q
        q.r += 200 * residual.size()
        return q / 10

    da, dk = rate_deriv(A, E, 1), rate_deriv(K, G, 10)
    v, m, h, n, A, B, C, H, K, F = map(pol, (u, m, h, n, A, B, C, H, K, F))
    m3, n3 = m * m * m, n * n * n
    jac = [
        [
            -(m3 * h * 120 + n3 * n * 36 + one * 3 / 10),
            m * m * h * (one * 115 - v) * 360 / 100,
            m3 * (one * 115 - v) * 120 / 100,
            -n3 * (v + one * 12) * 144 / 100,
            one / 100,
        ],
        [(da * (one - m) + B * m / 18) * 100, -(A + B), zero, zero, zero],
        [-(C * (one - h) / 20 + H * (one - H) * h / 10) * 100, zero, -(C + H), zero, zero],
        [(dk * (one - n) + F * n / 80) * 100, zero, zero, -(K + F), zero],
    ]
    duration = P([d * W >> b] + [0] * (L - 1), 2)
    rows = [[(j, a * duration) for j, a in enumerate(row) if a is not zero] for row in jac]
    bound = max(sum(a.size() for j, a in row) for row in rows)
    g = 3 ** ((bound + W - 1) // W)
    phi = [[[W * int(i == j)] for j in range(5)] for i in range(5)]
    for k in range(L):
        for i, row in enumerate(rows):
            for j in range(5):
                value = sum(sum(map(mul, a.a[k::-1], phi[l][j])) for l, a in row)
                phi[i][j].append(value // ((k + 1) * W))
        for col in phi[4]:
            col.append(0)
    err = max(
        sum(tail(a.a, phi[l][j], L) + a.r * norm(phi[l][j]) for l, a in row for j in range(5))
        for row in rows
    )
    err = (err // W + 1 + 5 * L * L) * g
    check(g <= 243 and err * 10**32 < W, idx)
    return [[sum(p) for p in row] for row in phi], g


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1) ** j * x * det([r[:j] + r[j + 1 :] for r in a[1:]]) for j, x in enumerate(a[0]))


def linear_bounds():
    eye = [[W * int(i == j) for j in range(5)] for i in range(5)]
    largest = prefix = suffix = 0
    for start in range(len(matrices)):
        m = eye
        for a, g in matrices[start:]:
            cols = list(zip(*m))
            m = [[sum(map(mul, row, col)) // W for col in cols] for row in a]
            size = max(map(norm, m))
            largest = max(largest, size)
            if not start:
                prefix = max(prefix, size)
        suffix = max(suffix, size)
        if not start:
            mon = m
    weight = sum(g * w for (_, g), w in zip(matrices, mesh()))
    check(largest < 40000 * W and prefix < 15000 * W and suffix < 400 * W)
    check(weight < 990000 and len(matrices) == len(mesh()) == 246)
    ratio = 246 * (Q(40000, 10**32) + Q(5, W))
    check(40001 * ratio < Q(1, 10**20))
    eta = Q(1, 10**90)
    check(243 * (15001 + 40001 * 1000 * eta * 10**7 + 1) < 10**7)
    check(Q(1, 10**20) + 40001 * 1000 * eta * 10**7 < Q(1, 10**16))
    box = iv.mpf([-1, 1]) / 10**16
    M = [[iv.mpf(i) / W + box for i in row] for row in mon[:4]]
    B = [[row[j] - int(i == j) for j in range(1, 5)] for i, row in enumerate(M)]
    D = det(B)
    check(D > 0)
    for j in range(4):
        total = sum(
            abs(det([row[:j] + row[j + 1 :] for k, row in enumerate(B) if k != i]) / D)
            for i in range(4)
        )
        check(total < 220)
    tr = sum(M[i][i] for i in range(4))
    tr2 = sum(M[i][j] * M[j][i] for i in range(4) for j in range(4))
    sigma = tr - 2
    prod = (tr**2 - tr2) / 2 - 1 - 2 * sigma
    check(abs(sigma) * 50 < 1 and abs(prod) * 100 < 1)
    return D / (1 - sigma + prod)


def geometry(u, i):
    a = norm(u[1:])
    check(-15 * U < u[0] - a and u[0] + a < 100 * U)
    r = sum(k * abs(x) for k, x in enumerate(u) if k >= 2)
    if i in (0, len(mesh()) - 1):
        check(10 * (u[1] - r) > U)
    elif 100 * (abs(u[0]) - a) <= U:
        rising = 10 * (u[1] - r) > U
        away = 100 * u[0] > U or 100 * sum(u) < -U
        check(10 * (u[1] + r) < -U or (rising and away), i)


def orbit():
    matrices.clear()
    center, J = sample(0)
    ratio = linear_bounds()
    plus, r = sample(1)
    minus, s = sample(-1)
    for i, (x, y, z) in enumerate(zip(center, plus, minus)):
        geometry(x[0], i)
        for a, b, c, scale in zip(x, y, z, (100, 1, 1, 1)):
            coeffs = list(zip_longest(a, b, c, fillvalue=0))
            first = sum(abs(j - k) for _, j, k in coeffs) * HSTEP
            second = sum(abs(j + k - 2 * l) for l, j, k in coeffs) * HSTEP**2
            check(first * 5 <= 12 * scale * U and second <= 4 * scale * U, i)
    check(6 * U < J < 7 * U)
    slope = Q((r - s) * HSTEP, 2 * U)
    curve = Q((r + s - 2 * J) * HSTEP**2, 2 * U)
    check(abs(slope) < Q(1, 10**155) and Q(4, 100) < curve < Q(5, 100))
    box = iv.mpf([-2, 2]) / HSTEP
    m, h, n = [iv.mpf(poly[0]) / U + box for poly in center[0][1:]]
    velocity = (
        iv.mpf(J) / U + box + 120 * m**3 * h * 115 - 36 * n**4 * 12 + iv.mpf(31839) / 10000
    ) / 100
    check(velocity > 0)
    return Q(J, U), curve, ratio / velocity


class Jet:
    """Taylor coefficients in voltage through cubic order."""

    def __init__(self, a, b=0, c=0, d=0):
        self.v = (a, b, c, d)

    def __getitem__(self, i):
        return self.v[i]

    def __add__(self, y):
        if not isinstance(y, Jet):
            y = Jet(y)
        return Jet(*(a + b for a, b in zip(self.v, y.v)))

    __radd__ = __add__

    def __neg__(self):
        return Jet(*(-a for a in self.v))

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if not isinstance(y, Jet):
            return Jet(*(x * y for x in self.v))
        return Jet(*(sum(self[j] * y[i - j] for j in range(i + 1)) for i in range(4)))

    __rmul__ = __mul__

    def __truediv__(self, y):
        if not isinstance(y, Jet):
            y = Jet(y)
        q = []
        for i in range(4):
            q.append((self[i] - sum(y[i - j] * q[j] for j in range(i))) / y[0])
        return Jet(*q)

    def derivative(self):
        return Jet(self[1], 2 * self[2], 3 * self[3])


def equilibrium(voltage, ctx=iv):
    unit = ctx.mpf(1)
    u = Jet(voltage, unit, 0 * unit, 0 * unit)

    def exp(x):
        b = x[1]
        value = exponential(x[0]) if ctx is iv else ctx.exp(x[0])
        return Jet(unit, b, b * b / 2, b * b * b / 6) * value

    z, w = (25 - u) / 10, (10 - u) / 10
    alpha = [z / (exp(z) - 1), exp(-u / 20) * 7 / 100, w / (exp(w) - 1) / 10]
    beta = [exp(-u / 18) * 4, Jet(unit) / (1 + exp((30 - u) / 10)), exp(-u / 80) / 8]
    rates = [a + b for a, b in zip(alpha, beta)]
    gates = [a / r for a, r in zip(alpha, rates)]
    m, h, n = gates
    na, pot = 120 * m * m * m * h, 36 * n * n * n * n
    J = na * (u - 115) + pot * (u + 12) + (u * 1000 - 10613) * 3 / 10000
    a = na + pot + unit * 3 / 10
    b, c, d = rates
    row = [360 * m * m * h * (115 - u), 120 * m * m * m * (115 - u), -144 * n * n * n * (u + 12)]
    col = [v.derivative() - r.derivative() * g for v, r, g in zip(alpha, rates, gates)]
    x, y, z = [p * q for p, q in zip(row, col)]
    a1 = a + b + c + d
    a2 = a * (b + c + d) + b * (c + d) + c * d - x - y - z
    a3 = a * (b * c + b * d + c * d) + b * c * d - x * (c + d) - y * (b + d) - z * (b + c)
    a4 = a * b * c * d - x * c * d - y * b * d - z * b * c
    H2 = a1 * a2 - a3
    H3 = H2 * a3 - a1 * a1 * a4
    return J, H3, [p[0] for p in (a1, a2, a3, a4, H2)], (a, row, col, rates, gates, alpha)


def lyapunov(u, omega, data):
    a, row, col, rates, gates, alpha = data
    a = a[0]
    b, c, d = ([x[0] for x in xs] for xs in (row, col, rates))
    lam = iv.mpc(0, omega)
    q = [iv.mpc(1)] + [v / (lam + r) for v, r in zip(c, d)]
    qb = [iv.mpc(v.real, -v.imag) for v in q]
    left = [iv.mpc(1)] + [v / (lam + r) for v, r in zip(b, d)]

    def dot(x, y):
        return sum(v * w for v, w in zip(x, y))

    def solve(s, y):
        row = [v / (s + r) for v, r in zip(b, d)]
        x = (y[0] + dot(row, y[1:])) / (s + a - dot(row, c))
        return [x] + [(v + x * w) / (s + r) for v, w, r in zip(y[1:], c, d)]

    def directional(v, k):
        t = v[0]
        m, h, n = [Jet(g[0], w) for g, w in zip(gates, v[1:])]
        V = Jet(u, t)
        first = 120 * m * m * m * h * (115 - V) - 36 * n * n * n * n * (V + 12)
        return [first[k]] + [
            (p[k] - r[k] * g[0]) * t**k - r[k - 1] * t ** (k - 1) * w
            for p, r, g, w in zip(alpha, rates, gates, v[1:])
        ]

    def plus(x, y):
        return [v + w for v, w in zip(x, y)]

    def B(x, y):
        return [
            p - r - s
            for p, r, s in zip(directional(plus(x, y), 2), directional(x, 2), directional(y, 2))
        ]

    def cubic(j, k):
        return directional([j * v + k * w for v, w in zip(q, qb)], 3)

    C = [
        v - 2 * w - x + 2 * y + z
        for v, w, x, y, z in zip(cubic(2, 1), cubic(1, 1), cubic(2, 0), cubic(1, 0), cubic(0, 1))
    ]
    first = B(qb, solve(2 * lam, B(q, q)))
    second = B(q, solve(iv.mpc(0), B(q, qb)))
    G = [x + y + 2 * z for x, y, z in zip(C, first, second)]
    return (dot(left, G) / dot(left, q)).real / (2 * omega)


def hopf():
    mp.dps = 340
    seed = mp.findroot(lambda v: equilibrium(v, mp)[1][0], (5, 6))
    S = 10**300
    k = int(seed * S)
    lo, hi = iv.mpf(k) / S, iv.mpf(k + 1) / S
    u = iv.mpf([k, k + 1]) / S
    check(equilibrium(lo)[1][0] > 0 and equilibrium(hi)[1][0] < 0)
    J, H3, coef, data = equilibrium(u)
    check(H3[1] < 0 and J[1] > 0 and all(x > 0 for x in coef))
    square = coef[2] / coef[0]
    omega = iv.sqrt(square) + iv.mpf([-1, 1]) / 10**315
    check(omega > 0 and omega.a**2 < square.a and omega.b**2 > square.b)
    l1 = lyapunov(u, omega, data)
    check(1479 < 100000 * l1 and 100000 * l1 < 1480)
    check(equilibrium(iv.mpf(3))[0][0] < 6 and hi < 6)

    def cover(left, right, depth):
        check(depth < 24)
        v = iv.mpf([left, right]) / S
        current, H, c, _ = equilibrium(v)
        if current[1] > 0 and all(x > 0 for x in c) and (H[0] > 0 or H[1] < 0):
            return 1
        mid = (left + right) // 2
        return cover(left, mid, depth + 1) + cover(mid, right, depth + 1)

    cover(3 * S, k + 1, 0)
    return J[0]


# T, (m, h, n, J), then linear and quadratic coefficients in T - T0. Units 10^-270.
SEEDS = [
    19895240712521930625449793236361020267792852892832569302188160673588998545820141202073305460643442268170130183276343885358382288452657868228101314250770044923655116315991283771920704974650769403431721811420922757088969202111425522318411043595863711397912811319425027690322175802047880424437753705468745957813179718121274797460439482777007656447973794090684267449336429824512347645132757327234191583424059344075542401803966374234497603455783371628263138500496897706520040073608010396249520227235010370668496020035290988817628510813653297480564593605960602574486382794782640480560950872468169230598821367,
    50637273700900553173668191732700947804977378721534310133763629298769793787439258057356324665963036848886836528692617885410886403547580947998237793436440566735117347393583104210782384446452601897987146995004284419307233175213551751954006565756879625217370392391265224067611442101534524593983131769160136815390355020978758577947792350988032476199085143025023821393595900255888526521279173376533601771879265142454018388038817826268397627539395984409222568031084761386016086290358994503887510796401034342922735976088882872445840954039393848679973902534506516226401035295065699223538241804465393800756386,
    484621545334383253464659627745976926978633488891906086784096303842533474058755499538992533259378250630947464685104668371352934639940028480192339883640114522517008518963808742143682777899323546284454019826444910009139980496189978141419222870964781687933915190276739882406210774255266734426934756828345077825012879049478480075939073239260937201306030815348831768929098414454313609185210902908576741045489580480649395641173188047096581593476871909346705869717529913013542895459288751318495064665498840906456136738869521859908202848999102979540444671988534725731165576035452814850641073180969590679541365,
    376682726583970823455028552259040074910158074079294626116761280147683812865518480730036383616234415011050158320192554847908316013850338895208914099643053176485665079627538832202414201943280931721445428600802351568330433116740021314744277500360619922134874438693122109730074065515907570468614371587719215464224230463080860879004231413616171013668849359918519634519236440052541516418259793550925313005186830226508523295927834133373890534869618460494901581122786436245313486815693020819170874155452426322065102422301205645890793672841690931045370097679489017994825060659960866893410707033799122763146004,
    6260321274513722572174476265528493568279575958036240027635624396173595688123611525971281287857383136096908289423732248509721979005701146212119345073331897892226636756016265781180443500289214207353722022266494105870308107801730989233781657670060022160797629303643594483544963265075947070094396826175402104517951472310957358884762541718846074999124697108351251718755571914999852565140745328019963543470234465251693918077489509108029083834465622356553714782284103564134223536700923911083207698498329029924886576932785275410849183116721732622606900016192311998598347849768417973348169115189379766211560026,
    1985915574437748513214160058350878853831666638692239767212563814193266178516773980163137852240798441127622905185417348509694891163992782856524890320698175204245742346579976018537617999945280365767840006014126178403843159143103230155838170425971794935459297205495737548434647530836442273074293757255571786242885030088700753528756646858374701801405967704450501391215851581158073253740629360200277603419115921972516430567884063483930035863370730002098450042022468539158250312707901351312387713101605943305229658707093253689098874661889058526613380575673152979086683309414924413846418230101569608394,
    -2234290989101311819899494892842829003713975747976759752553619512415385997336418475149070256265546902375397761376864419881974963019063348974184985228496512052865572722238741910505873329957749876073517990213763399237497585484143892972876850305836378213010659636200230699479152525380219593715505846147957447632053863436534912972882682948779324008267338336143900298303735204657418432178360988166395946682634373993941275927323623478351301271397586180733560450901635710212954091140907465124910144134020481949217977492803522217699259277034191924447436122828165178727548491366162925481678312356474291740438,
    -24216005899083156416043770073540746503427152955425644444443136437343305502242230987653626335810340924942060978956073202226048517990302784271820076861360576431342408534118747027633552395028786959229128882669864637051255778230191308790527629667807812620020016004672569902736539590520508740722133593843084779174529237772883001646661030861577484430996128685447859555849589395619282798244166111313068412386519909946388754954419837862895988052606728652191650503189625855701381976479590462869837013254156635607202365831910927278743763568477538393283731427161053008237637987422225980719923805287053010318,
    0,
    -7509717373715500589512903309735417714079835838015929870811396281137088883506139945985067956069040025548065328824214959971021781407595044332596068560734557642241799964753097256451125802300000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000,
    -1031426598748835386987188098120552382066029223999708296706091036749007228372570146277590662815374820431603442154376513808868281605833782522150087520752586775836370303625674087175253262072300000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000,
    429645724378480711468796329992776101445996827554762093071483277691621704628635147850109687362642093410643571634614565508975198867013484420681269646077430158843096005445879937553900550180200000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000,
    47664280990275659288307229997027137215903784903756283208394305672946968722203227191605567872400367814540242241931532811494665688187741876669880280913129823525282161287269054664363717960961700000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000
]


def interval(q):
    return iv.mpf(q.numerator) / q.denominator


def enclose_fold(J, curve, ratio):
    rho = Q(1, HSTEP)
    eta = Q(1, 10**90)
    K = 10**15
    check(243 * ((15001 * 220 * 401 + 40001) * 1000 + 1) < K)
    check(4 * 400 * 2500 * 2 * rho + 20000 * rho / 19 < eta)
    check(K * eta < Q(1, 2))

    def error(digits):
        return Q(100 * 10**7 + 2, 10**digits)

    tail3 = 500 * (100 * rho) ** 3 / (1 - 100 * rho)
    eps = K * (4 * (error(DIGITS_SIDE) + Q(1, 10**254)) + 5 * tail3) / (1 - K * eta)
    # Only at the center, normalize the integrated field defect before
    # bounding duration and coefficient rounding. Use a component max norm.
    check(Q(100 * (10**7 + 3*600 + 600*601//2), 10**10) < 1)
    center_data = Q(1000003, 10**DIGITS_CENTER)
    point = K * center_data / (1 - K * eta)
    check(eps < Q(1, 10**238))
    # The shooting solve already returns current. Keep full path radii
    # for the nonlinear term. Node impulse budget includes local growth.
    check(Q(20*990000,19895) < 1000)
    R = 220 * 401 * 1000
    disk_J = R * (4 * error(DIGITS_SIDE) + 5 * tail3 + eta * eps) + 220 * Q(4, 10**254)
    center_J = R * (center_data + eta * point)
    check(0 < center_J <= point <= eps and 0 < disk_J <= eps)
    slope = Q(1, 10**155) + disk_J / rho
    delta = 8 * disk_J / rho**2
    low, high = Q(8, 100) - delta, Q(10, 100) + delta
    q = max(abs(1 - 10 * low), abs(1 - 10 * high))
    check(low > 0 and 10 * slope + q * rho / 2 < rho / 2)
    check(slope < low * rho / 8 and low * (3 * rho / 8) ** 2 / 2 > Q(1, 10**204))
    period = iv.mpf(SEEDS[0]) / SEED_SCALE + iv.mpf([-1, 1]) * interval(slope / low)
    curvature = 2 * interval(curve) + iv.mpf([-1, 1]) * interval(delta)
    quadratic = curvature * ratio / 2
    check(18 < ratio < 20 and quadratic * 10 > 8 and quadratic < 1)
    return J - center_J - slope * slope / (2 * low), J + center_J, period, curvature, ratio, quadratic


def decimal(k, d):
    return str(k // 10**d) + "." + str(k % 10**d).zfill(d)


def outward(a, d):
    z = a * 10**d
    lo, hi = int(z.a), int(z.b) + 1
    check(lo > 0 and z >= lo and z <= hi and hi - lo <= 2)
    return [decimal(lo, d), decimal(hi, d)]


def main():
    low, high, period, curvature, ratio, quadratic = enclose_fold(*orbit())
    fold = iv.mpf([interval(low).a, interval(high).b])
    H = hopf()
    print(
        json.dumps(
            {
                "T_LPC_ms": outward(period, 145),
                "d2J_dT2": outward(curvature, 25),
                "return_map_current": ["-" + s for s in reversed(outward(ratio, 7))],
                "return_map_quadratic": outward(quadratic, 7),
                "J_H1": outward(H, 290),
                "J_H1_minus_J_LPC": outward(H - fold, 280),
                "first_Lyapunov": ["0.01479", "0.01480"],
            }
        )
    )
    print(json.dumps({"interval": outward(fold, 285)}))


if __name__ == "__main__":
    main()
