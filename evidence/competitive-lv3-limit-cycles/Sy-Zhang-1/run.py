"""Certified computation for competitive-lv3-limit-cycles (https://lefttosolve.com/biology/p/competitive-lv3-limit-cycles).

What is certified.  For the competitive Lotka-Volterra system  x_i' = x_i sum_j A_ij (1 - x_j),  A = [[a,b,c],[d,e,f],[g,h,i]] > 0,
the program proves, in interval arithmetic with integer endpoints, that each box listed in SPECS contains exactly one
matrix A* on the Hopf hypersurface at which the equilibrium (1,1,1) is a weak focus of order m (the focal values
L_1..L_{m-1} vanish, L_m does not), that the Jacobian of (L_1..L_{m-1}) with respect to m-1 entries of A is invertible
on the box, that the Hopf eigenvalues cross the imaginary axis transversally in the remaining direction, that every
matrix of the box is strictly positive, and that every matrix of the box lies in the stated Zeeman class (exact signs of
the invasion rates at the axial and planar equilibria).  By the classical Bautin argument (see README.md), arbitrarily
small perturbations of A* - in particular rational matrices of the same class - then have at least m hyperbolic limit
cycles near (1,1,1).  The printed quantity N is that number m for the boxes that pass every test.

Arithmetic.  Real intervals [lo, hi] * 2^-P with Python integers lo <= hi (P = 400); every operation rounds outward and a
division or square root whose argument is not certified nonzero / positive raises an exception.  No floating-point number
enters a proof step: floats are used only to print diagnostics.  The approximate inverse used in the Krawczyk test is an
exact rational matrix, so its origin is irrelevant for the proof.

Python 3 standard library only.  Runs in a few seconds."""
import itertools
import json
import time
from fractions import Fraction
from math import isqrt



# --------------------------------------------------------------------------------------------------------------
# 1. Interval arithmetic with integer endpoints, complex intervals, first-order jets
# --------------------------------------------------------------------------------------------------------------


P = 400                       # binary digits after the point
ONE = 1 << P
TWO2P = 1 << (2 * P)


class RI:
    """Real interval [lo, hi] * 2^-P with integers lo <= hi."""
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        self.lo = lo
        self.hi = hi

    @staticmethod
    def frac(p, q=1):
        """Enclosure of the rational p/q (q > 0)."""
        n = p << P
        return RI(n // q, -((-n) // q))

    def __add__(self, o):
        if isinstance(o, int):
            return RI(self.lo + o * ONE, self.hi + o * ONE)
        return RI(self.lo + o.lo, self.hi + o.hi)
    __radd__ = __add__

    def __neg__(self):
        return RI(-self.hi, -self.lo)

    def __sub__(self, o):
        if isinstance(o, int):
            return RI(self.lo - o * ONE, self.hi - o * ONE)
        return RI(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o):
        return (-self).__add__(o)

    def __mul__(self, o):
        if isinstance(o, int):
            a, b = self.lo * o, self.hi * o
            return RI(a, b) if a <= b else RI(b, a)
        a = self.lo * o.lo; b = self.lo * o.hi; c = self.hi * o.lo; d = self.hi * o.hi
        return RI(min(a, b, c, d) >> P, -((-max(a, b, c, d)) >> P))
    __rmul__ = __mul__

    def inv(self):
        if not (self.lo > 0 or self.hi < 0):
            raise ZeroDivisionError('interval division: the divisor contains zero')
        return RI(TWO2P // self.hi, -((-TWO2P) // self.lo))

    def __truediv__(self, o):
        if isinstance(o, int):
            o = RI(o * ONE, o * ONE)
        return self * o.inv()

    def __rtruediv__(self, o):
        return self.inv() * o

    def sqrt(self):
        if self.lo <= 0:
            raise ValueError('interval square root: the argument is not positive')
        return RI(isqrt(self.lo << P), isqrt(self.hi << P) + 1)

    def abs_hi(self):
        """Integer upper bound (scaled) of |x|."""
        return max(abs(self.lo), abs(self.hi))

    def pos(self):
        return self.lo > 0

    def neg(self):
        return self.hi < 0

    def mid_frac(self):
        from fractions import Fraction
        return Fraction(self.lo + self.hi, 2 * ONE)

    def __float__(self):
        return (self.lo + self.hi) / 2 / ONE

    def width(self):
        return (self.hi - self.lo) / ONE


RZERO = RI(0, 0)


class CI:
    """Complex interval re + i*im."""
    __slots__ = ('re', 'im')

    def __init__(self, re, im=RZERO):
        self.re = re
        self.im = im

    def __add__(self, o):
        if isinstance(o, int):
            return CI(self.re + o, self.im)
        return CI(self.re + o.re, self.im + o.im)
    __radd__ = __add__

    def __neg__(self):
        return CI(-self.re, -self.im)

    def __sub__(self, o):
        if isinstance(o, int):
            return CI(self.re - o, self.im)
        return CI(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return (-self).__add__(o)

    def __mul__(self, o):
        if isinstance(o, int):
            return CI(self.re * o, self.im * o)
        return CI(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    __rmul__ = __mul__

    def inv(self):
        den = (self.re * self.re + self.im * self.im).inv()        # raises if 0 is not excluded
        return CI(self.re * den, -(self.im * den))

    def __truediv__(self, o):
        if isinstance(o, int):
            o = CI(RI(o * ONE, o * ONE))
        return self * o.inv()

    def conj(self):
        return CI(self.re, -self.im)


CZERO = CI(RZERO, RZERO)


class Jet:
    """Value and gradient (n partial derivatives) of a complex function of n real parameters, over intervals."""
    __slots__ = ('v', 'd')

    def __init__(self, v, d=()):
        self.v = v
        self.d = d

    def __add__(self, o):
        if isinstance(o, int):
            return Jet(self.v + o, self.d)
        return Jet(self.v + o.v, tuple(x + y for x, y in zip(self.d, o.d)))
    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, tuple(-x for x in self.d))

    def __sub__(self, o):
        if isinstance(o, int):
            return Jet(self.v - o, self.d)
        return Jet(self.v - o.v, tuple(x - y for x, y in zip(self.d, o.d)))

    def __rsub__(self, o):
        return (-self).__add__(o)

    def __mul__(self, o):
        if isinstance(o, int):
            return Jet(self.v * o, tuple(x * o for x in self.d))
        return Jet(self.v * o.v, tuple(x * o.v + self.v * y for x, y in zip(self.d, o.d)))
    __rmul__ = __mul__

    def __truediv__(self, o):
        if isinstance(o, int):
            o = Jet(CI(RI(o * ONE, o * ONE)), tuple(CZERO for _ in self.d))
        iv = o.v.inv()
        q = self.v * iv
        return Jet(q, tuple((x - q * y) * iv for x, y in zip(self.d, o.d)))

    def conj(self):
        return Jet(self.v.conj(), tuple(x.conj() for x in self.d))

    def real(self):
        return Jet(CI(self.v.re), tuple(CI(x.re) for x in self.d))

    def sqrt_real(self):
        """Square root of a jet whose value and gradient are real."""
        s = self.v.re.sqrt()
        h = (s * 2).inv()
        return Jet(CI(s), tuple(CI(x.re * h) for x in self.d))


def const_jet(n, re, im=RZERO):
    return Jet(CI(re, im), tuple(CZERO for _ in range(n)))


def var_jet(n, k, re):
    """The k-th parameter (k = None: a constant) with value interval re."""
    return Jet(CI(re), tuple(CI(RI(ONE, ONE)) if j == k else CZERO for j in range(n)))


# --------------------------------------------------------------------------------------------------------------
# 2. Normal form at the Hopf point (centre manifold and normal form computed together)
# --------------------------------------------------------------------------------------------------------------


def hopf_c(a, b, d, e, f, g, h, i):
    tau = a + e + i
    S0 = a * e + a * i + e * i - b * d - f * h
    D0 = a * (e * i - f * h) - b * (d * i - f * g)
    return (S0 * tau - D0) / (d * h + (a + i) * g)


def normal_form(A, M, I, zero):
    """A: 3x3 entries of the number type (c already on the Hopf chart), I: the imaginary unit, zero: 0 of the type.
    Returns (c_1..c_M, omega, tau, S)."""
    (a, b, c), (d, e, f), (g, h, i) = A
    tau = a + e + i
    S = a * e + a * i + e * i - b * d - c * g - f * h
    om = S.sqrt_real()
    iw = I * om
    one = zero + 1
    r1 = [a + iw, b, c]
    r2 = [d, e + iw, f]
    cr = [r1[1] * r2[2] - r1[2] * r2[1], r1[2] * r2[0] - r1[0] * r2[2], r1[0] * r2[1] - r1[1] * r2[0]]
    q = [one, cr[1] / cr[0], cr[2] / cr[0]]
    s1 = [a - tau, b, c]
    s2 = [d, e - tau, f]
    cv = [s1[1] * s2[2] - s1[2] * s2[1], s1[2] * s2[0] - s1[0] * s2[2], s1[0] * s2[1] - s1[1] * s2[0]]
    v = [one, cv[1] / cv[0], cv[2] / cv[0]]
    T = [[q[r], q[r].conj(), v[r]] for r in range(3)]
    det = (T[0][0] * (T[1][1] * T[2][2] - T[1][2] * T[2][1]) - T[0][1] * (T[1][0] * T[2][2] - T[1][2] * T[2][0])
           + T[0][2] * (T[1][0] * T[2][1] - T[1][1] * T[2][0]))
    cof = lambda r, s: (T[(r + 1) % 3][(s + 1) % 3] * T[(r + 2) % 3][(s + 2) % 3]
                        - T[(r + 1) % 3][(s + 2) % 3] * T[(r + 2) % 3][(s + 1) % 3])
    Ti = [[cof(s, r) / det for s in range(3)] for r in range(3)]
    lam = [iw, -iw, -tau]
    pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
    W = {}
    for cc in (0, 2):
        for (aa, bb) in pairs:
            s = Ti[cc][0] * T[0][aa] * T[0][bb] + Ti[cc][1] * T[1][aa] * T[1][bb] + Ti[cc][2] * T[2][aa] * T[2][bb]
            W[cc, aa, bb] = lam[bb] * s if aa == bb else (lam[aa] + lam[bb]) * s
    N = 2 * M + 1
    Y = [[[None] * (N + 2) for _ in range(N + 2)] for _ in range(3)]      # None stands for an exact zero
    Y[0][1][0] = one
    Y[1][0][1] = one
    cs = [None] * (M + 1)
    for n in range(2, N + 1):
        new = []
        for j in range(n, -1, -1):
            k = n - j
            Pr = {}
            for (aa, bb) in pairs:
                acc = None
                Ya, Yb = Y[aa], Y[bb]
                for j1 in range(j + 1):
                    ra = Ya[j1]; rb = Yb[j - j1]
                    for k1 in range(k + 1):
                        x = ra[k1]
                        if x is None:
                            continue
                        y = rb[k - k1]
                        if y is None:
                            continue
                        acc = x * y if acc is None else acc + x * y
                Pr[aa, bb] = acc
            for cc in (0, 2):
                rhs = zero
                for (aa, bb) in pairs:
                    if Pr[aa, bb] is not None:
                        rhs = rhs + W[cc, aa, bb] * Pr[aa, bb]
                for m in range(1, min(j, k) + 1):
                    if cc == 0 and j - m == 1 and k - m == 0:
                        continue                       # the unknown c_k itself
                    yy = Y[cc][j - m][k - m]
                    if yy is None or cs[m] is None:
                        continue
                    rhs = rhs - (cs[m] * (j - m) + cs[m].conj() * (k - m)) * yy
                if cc == 0:
                    if j - k == 1:
                        new.append(('c', k, rhs))
                    else:
                        new.append((0, j, k, rhs / (iw * (j - k - 1))))
                else:
                    new.append((2, j, k, rhs / (iw * (j - k) + tau)))
        for item in new:
            if item[0] == 'c':
                cs[item[1]] = item[2]
            else:
                Y[item[0]][item[1]][item[2]] = item[3]
        for j in range(n + 1):
            y0 = Y[0][n - j][j]
            Y[1][j][n - j] = None if y0 is None else y0.conj()
    return cs[1:], om, tau, S


# --------------------------------------------------------------------------------------------------------------
# 3. The certificate: Krawczyk test, next focal value, positivity, Zeeman class
# --------------------------------------------------------------------------------------------------------------


NAMES = 'abdefghi'
# Zeeman's sign patterns: (R12, R21, R23, R32, R31, R13) and (Q33, Q11, Q22); R_ij = sign(alpha_ij),
# alpha_ij = r_i a_ji / a_ii - r_j,  Q_kk = sign(beta_kk), beta_kk = (A Q_k)_k - r_k for the planar equilibrium Q_k
# (x_k = 0), which exists exactly when the two alphas of its edge have the same sign.  None: no such equilibrium.
TEMPL = {
    27: ((+1, -1, +1, -1, +1, -1), (None, None, None)),
    28: ((+1, +1, -1, +1, -1, +1), (+1, None, None)),
    29: ((-1, -1, +1, -1, +1, -1), (-1, None, None)),
    30: ((+1, +1, +1, +1, -1, +1), (+1, +1, None)),
    31: ((-1, -1, -1, -1, +1, -1), (-1, -1, None)),
    26: ((+1, +1, -1, -1, -1, +1), (+1, -1, None)),
}


def sign_ri(x):
    return 1 if x.lo > 0 else (-1 if x.hi < 0 else 0)


def class_check(A, cls):
    """A: 3x3 real intervals.  True if for one labelling every sign of the template is certain on the whole box.
    Returns (ok, permutation, smallest certified |margin| relative to the row sums, as a float)."""
    r = [A[i][0] + A[i][1] + A[i][2] for i in range(3)]
    al = [[(r[i] * A[j][i] / A[i][i] - r[j]) if i != j else None for j in range(3)] for i in range(3)]
    tr, tq = TEMPL[cls]
    for p in itertools.permutations(range(3)):
        pairs = [(p[0], p[1]), (p[1], p[0]), (p[1], p[2]), (p[2], p[1]), (p[2], p[0]), (p[0], p[2])]
        ks = [p[2], p[0], p[1]]
        ok = all(sign_ri(al[i][j]) == s for (i, j), s in zip(pairs, tr))
        if not ok:
            continue
        marg = [min(abs(float(al[i][j].lo / 1)), abs(float(al[i][j].hi / 1))) / ONE / float(r[j]) for (i, j) in pairs]
        for k, s in zip(ks, tq):
            i, j = [x for x in range(3) if x != k]
            exists = sign_ri(al[i][j]) * sign_ri(al[j][i]) > 0
            if s is None:
                if exists or sign_ri(al[i][j]) == 0 or sign_ri(al[j][i]) == 0:
                    ok = False
                continue
            if not exists:
                ok = False
                continue
            det2 = A[i][i] * A[j][j] - A[i][j] * A[j][i]
            xi = (r[i] * A[j][j] - A[i][j] * r[j]) / det2
            xj = (A[i][i] * r[j] - A[j][i] * r[i]) / det2
            be = A[k][i] * xi + A[k][j] * xj - r[k]
            if sign_ri(be) != s or not (xi.lo > 0 and xj.lo > 0):
                ok = False
            marg.append(min(abs(be.lo), abs(be.hi)) / ONE / float(r[k]))
        if ok:
            return True, p, min(marg)
    return False, None, 0.0


def evaluate(cen, free, radius, M):
    """Focal values L_1..L_M = 2 Re c_k as jets in the free entries over the box cen +- radius (radius 0: the centre)."""
    n = len(free)
    ent = {}
    for k in NAMES:
        fr = cen[k]
        lo = RI.frac(fr.numerator, fr.denominator)
        if k in free and radius != 0:
            rr = RI.frac(radius.numerator, radius.denominator)
            box = RI(lo.lo - rr.hi, lo.hi + rr.hi)
            ent[k] = var_jet(n, free.index(k), box)
        elif k in free:
            ent[k] = var_jet(n, free.index(k), lo)
        else:
            ent[k] = const_jet(n, lo)
    cj = hopf_c(*[ent[k] for k in NAMES])
    A = [[ent['a'], ent['b'], cj], [ent['d'], ent['e'], ent['f']], [ent['g'], ent['h'], ent['i']]]
    I = const_jet(n, RZERO, RI(ONE, ONE))
    zero = const_jet(n, RZERO)
    cs, om, tau, S = normal_form(A, M, I, zero)
    L = [c.real() * 2 for c in cs]
    Areal = [[x.v.re for x in row] for row in A]
    return L, Areal, om.v.re, tau.v.re, S.v.re


def certify(spec, log=print):
    m = spec['order']
    free = spec['free']
    n = m - 1
    assert len(free) == n
    cen = {k: Fraction(spec['vals'][k]) for k in NAMES}
    radius = Fraction(spec['radius'])
    t0 = time.time()
    # 1. the centre of the box
    L0, _, _, _, _ = evaluate(cen, free, Fraction(0), n)
    F0 = [L0[k].v.re for k in range(n)]
    # 2. the whole box, with gradients
    LX, AX, omX, tauX, SX = evaluate(cen, free, radius, m)
    DF = [[LX[k].d[l].re for l in range(n)] for k in range(n)]
    # 3. Krawczyk test with R = exact inverse of the midpoint Jacobian, rounded to 2^-P
    mid = [[DF[k][l].mid_frac() for l in range(n)] for k in range(n)]
    Rm = invert(mid)
    R = [[RI.frac(x.numerator, x.denominator) for x in row] for row in Rm]
    rad = RI.frac(radius.numerator, radius.denominator)
    worst_q = 0.0
    worst_h = 0.0
    ok_k = True
    for k in range(n):
        rf = RZERO
        for l in range(n):
            rf = rf + R[k][l] * F0[l]
        qk = 0                                         # integer upper bound of sum_l |(I - R DF)_kl|, scale 2^-P
        for l in range(n):
            e = RZERO
            for j in range(n):
                e = e + R[k][j] * DF[j][l]
            e = (RI(ONE, ONE) - e) if l == k else (-e)
            qk += e.abs_hi()
        hk = rf.abs_hi() + ((qk * rad.hi) >> P) + 1     # upper bound of |R F(centre)|_k + q_k * radius
        ok_k = ok_k and (qk < ONE) and (hk < rad.lo)
        worst_q = max(worst_q, qk / ONE)
        worst_h = max(worst_h, hk / rad.lo)
    # 4. the next focal value on the box
    Lm = LX[m - 1].v.re
    ok_L = Lm.lo > 0 or Lm.hi < 0
    # 5. positivity, Hopf chart, class
    ok_pos = all(x.lo > 0 for row in AX for x in row) and SX.lo > 0 and tauX.lo > 0
    ok_cls, perm, marg = class_check(AX, spec['cls'])
    a, b, c = AX[0]; d, e, f = AX[1]; g, h, i = AX[2]
    dalpha = (d * h + (a + i) * g) / ((SX + tauX * tauX) * 2)     # d alpha / d c on the Hopf hypersurface
    ok_tr = dalpha.lo > 0
    res = dict(ok=bool(ok_k and ok_L and ok_pos and ok_cls and ok_tr), krawczyk=ok_k, q=worst_q, h_over_radius=worst_h,
               Lm=(float(Lm), Lm.width()), Lm_sign=sign_ri(Lm), positive=ok_pos, cls_ok=ok_cls, labelling=perm,
               class_margin=marg, omega=float(omX), tau=float(tauX), c=float(AX[0][2]), dalpha_dc=float(dalpha),
               F0=[float(x) for x in F0], seconds=time.time() - t0)
    return res


def invert(Mx):
    """Exact inverse of a small matrix of Fractions (Gauss-Jordan)."""
    n = len(Mx)
    aug = [list(row) + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(Mx)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(aug[r][col]))
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [x / pv for x in aug[col]]
        for r in range(n):
            if r != col and aug[r][col] != 0:
                fct = aug[r][col]
                aug[r] = [x - fct * y for x, y in zip(aug[r], aug[col])]
    return [row[n:] for row in aug]


# --------------------------------------------------------------------------------------------------------------
# 4. Data and main program
# --------------------------------------------------------------------------------------------------------------


SPECS = [
 {
  "name": "class 26, weak focus of order 6",
  "cls": 26,
  "order": 6,
  "free": [
   "b",
   "d",
   "e",
   "h",
   "i"
  ],
  "radius": "1e-30",
  "vals": {
   "a": "1",
   "b": "2.38694695494096838488288488356390768548055407479600",
   "d": "0.71775794032668710781302406685907848614239730246045",
   "e": "1.85248818348306924948913537731693476595875553494624",
   "f": "6.46446",
   "g": "0.115757",
   "h": "0.18207550238366371596417437380060306620052058983448",
   "i": "0.45570571050523900266491906579257175236321886114823"
  }
 },
 {
  "name": "class 28, weak focus of order 6",
  "cls": 28,
  "order": 6,
  "free": [
   "d",
   "e",
   "f",
   "h",
   "i"
  ],
  "radius": "1e-30",
  "vals": {
   "a": "1",
   "b": "0.0103524",
   "d": "1.26064681952870724156481705150168352252117907019622",
   "e": "0.00951218133653070411952562231989281822652185799699",
   "f": "0.29209693727224799745045077652973217414408149674722",
   "g": "0.620396",
   "h": "0.12633618631754144547044846261852739838829084753522",
   "i": "0.50789430824854526400114682070903023800008356453527"
  }
 }
]


# Engine check on published data (not part of the proof): two weak foci of order 5 of Wang, Shao and Dai,
# arXiv:2611.29524v2, ancillary files anc/data/classes/class_26_order_5.json and class_28_order_5.json (centres of their
# boxes, 50 digits).  The engine must enclose L_1..L_4 near 0, reproduce their L_5 to six digits, and put each matrix
# in the Zeeman class they state.  This ties the conventions used here (focal values, class sign patterns) to theirs.
PUBLISHED = [
    dict(cls=26, order=5, free=['d', 'b', 'g', 'i'], L5=(-260389, -260388, 10 ** 12), vals=dict(
        a='1', e='2.24954127811', f='1.34022183227', h='0.911023729635',
        d='0.83178906927135216213518719017829033503076297161364',
        b='2.66295231437151205893679425305414566494974453870575',
        g='0.40518416255879556974075538266527259084248271501790',
        i='0.40730809417994316494129946230104672418791754724190')),
    dict(cls=28, order=5, free=['e', 'd', 'i', 'h'], L5=(723433, 723434, 10 ** 12), vals=dict(
        a='1', b='0.909629086212', f='11.3679013919', g='2.49480013534',
        e='3.77862760213444865420875579889891527230143627585077',
        d='5.12378286467793104009367862357713351869067100127153',
        i='5.42089771388473478550705279586040144681583335894382',
        h='1.75040560360888263820811804036246405353327742141138')),
]


def engine_check(pub):
    cen = {k: Fraction(pub['vals'][k]) for k in NAMES}
    L, A, om, tau, S = evaluate(cen, pub['free'], Fraction(0), 5)
    low = max(max(abs(L[k].v.re.lo), abs(L[k].v.re.hi)) for k in range(4)) / ONE
    L5 = L[4].v.re
    lo, hi, den = pub['L5']
    ok = low < 1e-40 and RI.frac(lo, den).lo < L5.lo and L5.hi < RI.frac(hi, den).hi
    okc, perm, marg = class_check(A, pub['cls'])
    return ok and okc, low, float(L5)


def main():
    t0 = time.time()
    ok = True
    for pub in PUBLISHED:
        okp, low, L5 = engine_check(pub)
        ok = ok and okp
        print('engine check on the published class-%d focus of order 5: %s (|L_1..L_4| < %.1e, L_5 = %.9e)' % (
            pub['cls'], 'pass' if okp else 'FAIL', low, L5))
    best = 0
    passed = []
    for spec in SPECS:
        try:
            res = certify(spec)
        except (ZeroDivisionError, ValueError) as ex:
            print('%s: FAILED (%s)' % (spec['name'], ex))
            continue
        print('%s: %s' % (spec['name'], 'CERTIFIED' if res['ok'] else 'FAILED'))
        print('   Krawczyk: %s, contraction bound q < %.3e, displacement / radius < %.3e, box radius %s' % (
            res['krawczyk'], res['q'], res['h_over_radius'], spec['radius']))
        print('   L_%d on the box: %.12e (width %.1e), sign %+d' % (spec['order'], res['Lm'][0], res['Lm'][1], res['Lm_sign']))
        print('   positive entries, S > 0: %s; c = A13 = %.15f, omega = %.12f, tr A = %.12f, d(alpha)/dc = %.6f > 0' % (
            res['positive'], res['c'], res['omega'], res['tau'], res['dalpha_dc']))
        print('   Zeeman class %d on the whole box: %s (labelling %s, smallest relative margin %.4g)' % (
            spec['cls'], res['cls_ok'], res['labelling'], res['class_margin']))
        if res['ok'] and ok:
            passed.append(spec['order'])
    # The quantity N: the number of hyperbolic limit cycles obtained (local route: a weak focus of order m with a
    # full-rank unfolding gives m of them) for matrices of class 26 and of class 28.  N is reported only if every box
    # passed, and is then the smallest order among them, so the single number holds for both classes.
    if len(passed) == len(SPECS):
        best = min(passed)
    print('time %.1f s' % (time.time() - t0))
    print(json.dumps({"interval": [str(Fraction(best)), str(Fraction(best))]}))


main()

