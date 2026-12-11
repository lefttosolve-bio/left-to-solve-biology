#!/usr/bin/env python3
"""Five small-amplitude limit cycles in a two-species trimolecular mass-action network (M(3) >= 5).

The planar field (u = x - 1, v = y - 1)
    dx/dt = a u + b v + P2(u, v) + P3(u, v),     dy/dt = c u - a v + Q2(u, v) + Q3(u, v)
has rational coefficients BASE, except four cubic coefficients (UNKNOWNS), which run over a box of radius RADIUS
around CENTER. Everything below is exact rational arithmetic (fractions.Fraction) or rational interval arithmetic
with outward rounding; floats only choose the preconditioner Y, which cannot affect correctness.

 1. The focal values eta_1..eta_5 of the weak focus (1, 1) are computed exactly as polynomials in the four unknowns,
    from dV/dt = sum eta_k V2^(k+1) with V = V2 + V3 + ... (Lyapunov's method).
 2. Krawczyk's test on (eta_1, .., eta_4) over the box proves a unique exact common zero in the box, and that the
    4x4 Jacobian with respect to the unknowns is nonsingular there.
 3. Interval evaluation proves eta_5 != 0 on the box: at the zero the focus has order exactly 5.
 4. On the whole box, the field satisfies the trimolecular (M(3)) conditions strictly, and an explicit list of
    reactions with at most 3 molecules on each side reproduces it with positive rate constants.
Steps 1-3 plus the trace parameter give 5 small limit cycles near (1, 1) by the Bautin argument (README.md).
The program prints the certified number of cycles N as the interval [N, N].
"""
import json
# ---------------------------------------------------------------- exact multivariate polynomials over Q
from fractions import Fraction as Fr
from math import comb

NV = 0  # number of unknowns, set by setup()


def setup(nv):
    global NV
    NV = nv


def pconst(c):
    return {(0,) * NV: Fr(c)} if c != 0 else {}


def pvar(i):
    e = [0] * NV
    e[i] = 1
    return {tuple(e): Fr(1)}


def padd(a, b):
    out = dict(a)
    for k, c in b.items():
        s = out.get(k, 0) + c
        if s:
            out[k] = s
        elif k in out:
            del out[k]
    return out


def pscale(a, c):
    c = Fr(c)
    return {k: v * c for k, v in a.items()} if c else {}


def pmul(a, b):
    out = {}
    for ka, ca in a.items():
        for kb, cb in b.items():
            k = tuple(x + y for x, y in zip(ka, kb))
            out[k] = out.get(k, 0) + ca * cb
    return {k: v for k, v in out.items() if v}


def pdiff(a, i):
    out = {}
    for k, c in a.items():
        if k[i]:
            kk = list(k)
            kk[i] -= 1
            out[tuple(kk)] = c * k[i]
    return out


def peval(a, x):
    """Evaluate at a point x (list of numbers or intervals); Horner-free but exact for Fractions."""
    total = 0
    for k, c in a.items():
        term = c
        for xi, e in zip(x, k):
            for _ in range(e):
                term = term * xi
        total = total + term
    return total


# ---------------------------------------------------------------- planar fields with polynomial coefficients
# A homogeneous degree-m form in (u, v) is a list h[0..m], h[i] the coefficient of u^(m-i) v^i.

def form_mul(a, b):
    out = [dict() for _ in range(len(a) + len(b) - 1)]
    for i, x in enumerate(a):
        if not x:
            continue
        for j, y in enumerate(b):
            if y:
                out[i + j] = padd(out[i + j], pmul(x, y))
    return out


def form_add(a, b):
    return [padd(x, y) for x, y in zip(a, b)]


def grad_dot(V, P, Q):
    m = len(V) - 1
    Vu = [pscale(V[i], m - i) for i in range(m)]
    Vv = [pscale(V[i + 1], i + 1) for i in range(m)]
    return form_add(form_mul(Vu, P), form_mul(Vv, Q))


def dmatrix(m, a, b, c, d):
    M = [[Fr(0)] * (m + 1) for _ in range(m + 1)]
    for i in range(m + 1):
        if m - i > 0:
            M[i][i] += (m - i) * a
            M[i + 1][i] += (m - i) * b
        if i > 0:
            M[i - 1][i] += i * c
            M[i][i] += i * d
    return M


def inverse(M):
    n = len(M)
    A = [row[:] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[col])]
    return [row[n:] for row in A]


def focal_values(lin, F, G, K):
    """lin = (a, b, c) rational: u' = a u + b v + ..., v' = c u - a v + ...
    F[m], G[m] (m = 2, 3): degree-m forms with polynomial coefficients.
    Returns eta_1..eta_K (polynomials) defined by dV/dt = sum_k eta_k V2^(k+1) with V = V2 + V3 + ...,
    normalisation: the coefficient of u^m in V_m is 0 for even m >= 4."""
    a, b, c = lin
    d = -a
    s = 1 if c > 0 else -1
    V2 = [pconst(s * c / 2), pconst(-s * a), pconst(-s * b / 2)]
    assert s * c > 0 and 4 * (s * c / 2) * (-s * b / 2) - (s * a) ** 2 > 0, "V2 must be positive definite"
    V = {2: V2}
    powers = {0: [pconst(1)]}
    eta = []
    for m in range(3, 2 * K + 3):
        R = [dict() for _ in range(m + 1)]
        for j in (2, 3):
            if m + 1 - j in V:
                R = form_add(R, grad_dot(V[m + 1 - j], F[j], G[j]))
        D = dmatrix(m, a, b, c, d)
        if m % 2 == 1:
            Minv = inverse(D)
            V[m] = [{} for _ in range(m + 1)]
            for i in range(m + 1):
                acc = {}
                for j in range(m + 1):
                    if Minv[i][j] and R[j]:
                        acc = padd(acc, pscale(R[j], -Minv[i][j]))
                V[m][i] = acc
        else:
            k = m // 2 - 1
            rp = powers.get(k + 1)
            if rp is None:
                rp = [pconst(1)]
                for _ in range(k + 1):
                    rp = form_mul(rp, V2)
                powers[k + 1] = rp
            rpc = [x.get((0,) * NV, Fr(0)) for x in rp]       # V2^(k+1) has constant coefficients
            M = [row[:] + [-rpc[i]] for i, row in enumerate(D)] + [[Fr(1)] + [Fr(0)] * (m + 1)]
            Minv = inverse(M)
            rhs = [pscale(x, -1) for x in R] + [{}]
            solv = []
            for i in range(m + 2):
                acc = {}
                for j in range(m + 2):
                    if Minv[i][j] and rhs[j]:
                        acc = padd(acc, pscale(rhs[j], Minv[i][j]))
                solv.append(acc)
            V[m] = solv[:m + 1]
            eta.append(solv[m + 1])
    return eta


def shift_to_xy(forms):
    """forms[m] (m=1..3) homogeneous parts in u = x-1, v = y-1 -> dict (i, j) -> polynomial coefficient of x^i y^j."""
    out = {}
    for m, h in forms.items():
        for q, coef in enumerate(h):
            p_ = m - q            # u^p v^q
            for i in range(p_ + 1):
                for j in range(q + 1):
                    w = comb(p_, i) * comb(q, j) * (-1) ** (p_ - i + q - j)
                    out[(i, j)] = padd(out.get((i, j), {}), pscale(coef, w))
    return out

# ---------------------------------------------------------------- rational interval arithmetic (outward rounding)
DEN = 10 ** 60


def rdown(q):
    return Fr((q.numerator * DEN) // q.denominator, DEN)


def rup(q):
    return Fr(-((-q.numerator * DEN) // q.denominator), DEN)


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = Fr(lo)
        self.hi = Fr(lo) if hi is None else Fr(hi)
        assert self.lo <= self.hi

    @staticmethod
    def of(x):
        return x if isinstance(x, Iv) else Iv(x)

    def __add__(self, o):
        o = Iv.of(o)
        return Iv(rdown(self.lo + o.lo), rup(self.hi + o.hi))

    __radd__ = __add__

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + (-Iv.of(o))

    def __rsub__(self, o):
        return Iv.of(o) + (-self)

    def __mul__(self, o):
        o = Iv.of(o)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return Iv(rdown(min(p)), rup(max(p)))

    __rmul__ = __mul__

    def inside(self, o):            # strictly inside o
        return o.lo < self.lo and self.hi < o.hi

    def positive(self):
        return self.lo > 0

    def negative(self):
        return self.hi < 0

    def __repr__(self):
        return "[%.6g, %.6g]" % (float(self.lo), float(self.hi))


def ieval(poly, box):
    total = Iv(0)
    for k, c in poly.items():
        term = Iv(c)
        for xi, e in zip(box, k):
            for _ in range(e):
                term = term * xi
        total = total + term
    return total


# ---------------------------------------------------------------- the certificate
def build(unknowns):
    """Forms of the field with the unknown cubic coefficients = CENTER + t_i (t_i polynomial variables)."""
    setup(len(unknowns))
    coef = {}
    for name, val in BASE.items():
        coef[name] = pconst(Fr(val))
    for i, name in enumerate(unknowns):
        coef[name] = padd(pconst(Fr(CENTER[i])), pvar(i))
    F = {2: [coef["P20"], coef["P11"], coef["P02"]], 3: [coef["P30"], coef["P21"], coef["P12"], coef["P03"]]}
    G = {2: [coef["Q20"], coef["Q11"], coef["Q02"]], 3: [coef["Q30"], coef["Q21"], coef["Q12"], coef["Q03"]]}
    lin = (Fr(BASE["a"]), Fr(BASE["b"]), Fr(BASE["c"]))
    fxy = shift_to_xy({1: [pconst(lin[0]), pconst(lin[1])], 2: F[2], 3: F[3]})
    gxy = shift_to_xy({1: [pconst(lin[2]), pconst(-lin[0])], 2: G[2], 3: G[3]})
    return lin, F, G, fxy, gxy


def reactions():
    """Trimolecular reactions (reactant, product) used for each monomial x^i y^j of the rate law; with
    (f, g) the coefficient pair of x^i y^j in (dx/dt, dy/dt) and a constant B, the rate constants are affine in f, g."""
    B = Fr(BIG)
    X = lambda i, j: (i, j)
    return {
        (0, 0): [((0, 0), (1, 0), lambda f, g: f), ((0, 0), (0, 1), lambda f, g: g)],
        (1, 0): [((1, 0), (2, 0), lambda f, g: f + B), ((1, 0), (0, 0), lambda f, g: B), ((1, 0), (1, 1), lambda f, g: g)],
        (2, 0): [((2, 0), (3, 0), lambda f, g: f + B), ((2, 0), (1, 0), lambda f, g: B), ((2, 0), (2, 1), lambda f, g: g)],
        (0, 1): [((0, 1), (0, 2), lambda f, g: g + B), ((0, 1), (0, 0), lambda f, g: B), ((0, 1), (1, 1), lambda f, g: f)],
        (0, 2): [((0, 2), (0, 3), lambda f, g: g + B), ((0, 2), (0, 1), lambda f, g: B), ((0, 2), (1, 2), lambda f, g: f)],
        (1, 1): [((1, 1), (2, 1), lambda f, g: f + B), ((1, 1), (1, 2), lambda f, g: g + B), ((1, 1), (0, 0), lambda f, g: B)],
        (2, 1): [((2, 1), (3, 0), lambda f, g: B - g), ((2, 1), (1, 2), lambda f, g: B), ((2, 1), (1, 1), lambda f, g: -(f + g))],
        (1, 2): [((1, 2), (2, 1), lambda f, g: B + f), ((1, 2), (0, 3), lambda f, g: B), ((1, 2), (1, 1), lambda f, g: -(f + g))],
        (3, 0): [((3, 0), (2, 0), lambda f, g: -(f + g)), ((3, 0), (2, 1), lambda f, g: g)],
        (0, 3): [((0, 3), (0, 2), lambda f, g: -(f + g)), ((0, 3), (1, 2), lambda f, g: f)],
    }


def main():
    K = len(UNKNOWNS) + 1
    lin, F, G, fxy, gxy = build(UNKNOWNS)
    a, b, c = lin
    assert -a * a - b * c > 0, "the linear part must have purely imaginary eigenvalues"
    eta = focal_values(lin, F, G, K)
    n = len(UNKNOWNS)
    rho = Fr(RADIUS)
    box = [Iv(-rho, rho) for _ in range(n)]
    zero = [Fr(0)] * n
    Gs = eta[:n]
    G0 = [peval(p, zero) for p in Gs]
    J = [[pdiff(p, j) for j in range(n)] for p in Gs]
    J0 = [[peval(J[i][j], zero) for j in range(n)] for i in range(n)]
    # Y: a rational approximate inverse of J(0) (any matrix works; the test below is rigorous for every Y)
    Yex = inverse(J0)
    Y = [[Fr(round(float(x) * 2 ** 50)) / 2 ** 50 for x in row] for row in Yex]
    JX = [[ieval(J[i][j], box) for j in range(n)] for i in range(n)]
    Kx = []
    for i in range(n):
        acc = Iv(0)
        for j in range(n):
            acc = acc - Y[i][j] * G0[j]
        for j in range(n):
            mij = Iv(int(i == j))
            for l in range(n):
                mij = mij - Y[i][l] * JX[l][j]
            acc = acc + mij * box[j]
        Kx.append(acc)
    krawczyk = all(Kx[i].inside(box[i]) for i in range(n))
    etaK = ieval(eta[n], box)
    # class constraints on the whole box (the coefficients are affine in the unknowns)
    checks = []
    for j in range(4):
        checks.append(("coefficient of y^%d in dx/dt > 0" % j, ieval(fxy[(0, j)], box).positive()))
    for i in range(4):
        checks.append(("coefficient of x^%d in dy/dt > 0" % i, ieval(gxy[(i, 0)], box).positive()))
    for i in range(4):
        s = ieval(padd(fxy[(i, 3 - i)], gxy[(i, 3 - i)]), box)
        checks.append(("sum of the x^%d y^%d coefficients < 0" % (i, 3 - i), s.negative()))
    # explicit network: every rate constant positive on the box, and the rate law reproduces the field exactly
    net_ok = True
    rx = reactions()
    for (i, j), lst in rx.items():
        fI, gI = ieval(fxy[(i, j)], box), ieval(gxy[(i, j)], box)
        for reac, prod, rate in lst:
            assert sum(reac) <= 3 and sum(prod) <= 3
            if not Iv.of(rate(fI, gI)).positive():
                net_ok = False
        # exactness of the decomposition, checked symbolically with f, g as free symbols via two random rationals
        for fv, gv in ((Fr(3, 7), Fr(-5, 11)), (Fr(-2, 9), Fr(4, 13))):
            fs = sum(rate(fv, gv) * (prod[0] - reac[0]) for reac, prod, rate in lst)
            gs = sum(rate(fv, gv) * (prod[1] - reac[1]) for reac, prod, rate in lst)
            assert fs == fv and gs == gv, (i, j)
    assert set(rx) == set(fxy) == set(gxy)
    print("weak focus at (1,1); unknown cubic coefficients:", ", ".join(UNKNOWNS))
    print("Krawczyk test (unique zero of eta_1..eta_%d in the box, Jacobian nonsingular):" % n, krawczyk)
    print("eta_%d on the box:" % K, etaK)
    for name, ok in checks:
        print("  %-42s %s" % (name, ok))
    print("all rate constants of the trimolecular network positive on the box:", net_ok)
    ok = krawczyk and (etaK.positive() or etaK.negative()) and all(okc for _, okc in checks) and net_ok
    N = K if ok else 0
    print("certified small-amplitude limit cycles:", N)
    print(json.dumps({"interval": [str(N), str(N)]}))


# ---------------------------------------------------------------- data
BASE = {
        'a': '-1.24434',
        'b': '-2.62393',
        'c': '3.03753',
        'P20': '-2.39618',
        'P11': '-6.27814',
        'P02': '-0.807808',
        'Q20': '3.94205',
        'Q11': '1.21849',
        'Q02': '2.73156',
        'P30': '-1.98288',
        'P21': '-1.83948',
        'P12': '-2.01333',
        'P03': '0.218513',
        'Q30': '0.170327',
        'Q21': '1.79525',
        'Q12': '1.98403',
        'Q03': '-0.509553'}
UNKNOWNS = ["P21", "P03", "Q30", "P12"]
CENTER = ['-1.83946904613993959621297493583948256233018129', '0.218748747365232181610096540128954334531745026', '0.17032265140371892750893236246216807068106671', '-2.0132964423826825897778265312824198780203235']
RADIUS = Fr(1, 10 ** 30)
BIG = 1000

if __name__ == "__main__":
    main()
