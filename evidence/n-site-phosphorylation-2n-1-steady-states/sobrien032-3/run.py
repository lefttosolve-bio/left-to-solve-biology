#!/usr/bin/env python3
"""
Certified count of positive steady states of the sequential distributive n-site
phosphorylation network (n given below) in ONE stoichiometric compatibility class.

Network (i = 0..n-1), mass action:
    S_i + E  <-> ES_i      (kon[i], koff[i]),    ES_i  -> S_{i+1} + E   (kcat[i])
    S_{i+1} + F <-> FS_{i+1} (lon[i], loff[i]),  FS_{i+1} -> S_i + F    (lcat[i])
18 species, 30 reactions, conservation laws Etot, Ftot, Stot.

Everything below is exact rational arithmetic (fractions.Fraction).  The only
non-exact objects are rational INTERVALS, rounded outward, used to enclose the
(irrational) steady states for the positivity / nondegeneracy checks.
Standard library only.  Prints {"interval": ["N", "N"]} on the last line, N =
number of certified nondegenerate positive steady states in the class.
"""
from fractions import Fraction as F
import json, sys

# ----------------------------------------------------------------------------
# 1. The instance: 6n = 30 positive rational rate constants and 3 totals
# ----------------------------------------------------------------------------
n = 7
kon = [F("1"), F("1"), F("1"), F("1"), F("1"), F("1"), F("1")]
koff = [F("604462909807314587353088"), F("748288838313422294120286634350736906063837462003712/302231454903657293676543"), F("191561942608236107294793378393788647952342390272950272/1180591620717411303423"), F("748288838313422294120286634350736906063837462003712/70368744177663"), F("191561942608236107294793378393788647952342390272950272/274877906943"), F("748288838313422294120286634350736906063837462003712/16383"), F("191561942608236107294793378393788647952342390272950272/4095")]
kcat = [F("604462909807314587353088"), F("748288838313422294120286634350736906063837462003712/302231454903657293676543"), F("191561942608236107294793378393788647952342390272950272/1180591620717411303423"), F("748288838313422294120286634350736906063837462003712/70368744177663"), F("191561942608236107294793378393788647952342390272950272/274877906943"), F("748288838313422294120286634350736906063837462003712/16383"), F("191561942608236107294793378393788647952342390272950272/4095")]
lon = [F("1"), F("1"), F("1"), F("1"), F("1"), F("1"), F("1")]
loff = [F("11784076193912162112130420198276846685712407330816/129"), F("54731983602353173512798085475893181053715656208285696/9"), F("11784076193912141179406155109210456728453183963136/129"), F("383123885216471534024852914910650369155469917009477632/63"), F("1496566258645302940561524802413718216166583862034432/16383"), F("383120962213197552783750349417911863338645468680814592/63"), F("46768052394588893382517914646921056628989841375232")]
lcat = [F("9903520314283042199192993792/16383"), F("158456325028528675187087900672/63"), F("2658455991569831745807614120560689152/16383"), F("680564733841876926926749214863536422912/63"), F("11417981541647679048466287755595961091061972992/16383"), F("2923003274661805836407369665432566039311865085952/63"), F("46768052394588893382517914646921056628989841375232")]
Etot = F("6129976033481391969877954675213128133238222013777919969591296/15625")
Ftot = F("392318858461667547739736838950479151006397215279002157056")
Stot = F("784637716923335095479473677900958302012794430558004314112")

assert n >= 2 and all(len(v) == n for v in (kon, koff, kcat, lon, loff, lcat))
assert all(x > 0 for v in (kon, koff, kcat, lon, loff, lcat) for x in v)
assert Etot > 0 and Ftot > 0 and Stot > 0

# ----------------------------------------------------------------------------
# 2. Exact polynomial arithmetic over Q (coefficient lists, low degree first)
# ----------------------------------------------------------------------------
def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p
def padd(p, q):
    r = [F(0)] * max(len(p), len(q))
    for i, x in enumerate(p): r[i] += x
    for i, x in enumerate(q): r[i] += x
    return trim(r)
def pscale(p, c): return trim([c * x for x in p])
def psub(p, q): return padd(p, pscale(q, F(-1)))
def pmul(p, q):
    if not p or not q: return []
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return trim(r)
def peval(p, x):
    s = F(0)
    for c in reversed(p): s = s * x + c
    return s
def pderiv(p): return trim([i * p[i] for i in range(1, len(p))])
def prem(a, b):
    a = list(a)
    while len(a) >= len(b) and a:
        c = a[-1] / b[-1]; d = len(a) - len(b)
        for i, y in enumerate(b): a[i + d] -= c * y
        a = trim(a)
    return a
def sgn(x): return (x > 0) - (x < 0)
def sturm_chain(p):
    ch = [trim(p), pderiv(p)]
    while len(ch[-1]) > 1:
        r = prem(ch[-2], ch[-1])
        if not r: break
        lc = abs(r[-1]); ch.append([-x / lc for x in r])   # positive rescaling of -rem
    return ch
def variations(ch, x):
    s = [sgn(peval(p, x)) for p in ch]
    s = [v for v in s if v != 0]
    return sum(1 for i in range(len(s) - 1) if s[i] != s[i + 1])
def nroots(ch, a, b):           # number of DISTINCT real roots in (a, b]  (Sturm)
    return variations(ch, a) - variations(ch, b)

# ----------------------------------------------------------------------------
# 3. Reduction of the steady-state equations to one variable u = e/f
#    (derivation in README.md, section "Reduction")
# ----------------------------------------------------------------------------
K = [(koff[i] + kcat[i]) / kon[i] for i in range(n)]        # Michaelis constants, kinase
L = [(loff[i] + lcat[i]) / lon[i] for i in range(n)]        # Michaelis constants, phosphatase
lam = [kcat[i] * L[i] / (lcat[i] * K[i]) for i in range(n)]
Lam = [F(1)]
for i in range(n): Lam.append(Lam[-1] * lam[i])             # s_i = s_0 * Lam[i] * u^i
P = [Lam[i] for i in range(n + 1)]                          # P(u) = sum_{i=0}^{n} Lam_i u^i
A = [Lam[i] / K[i] for i in range(n)]                       # A(u) = sum_{i=0}^{n-1} Lam_i u^i / K_i
B = [F(0)] + [Lam[i] / L[i - 1] for i in range(1, n + 1)]   # B(u) = sum_{i=1}^{n} Lam_i u^i / L_{i-1}
beta = B[1:]                                                # B(u)/u
r = Etot / Ftot
U = [F(0), F(1)]
umr = [-r, F(1)]                                            # u - r
Hh = psub(pscale(B, r), pmul(U, A))                         # Hh(u) = r B(u) - u A(u)
BmA = psub(B, A)
Q = padd(psub(pmul(pmul(umr, P), BmA), pscale(pmul(Hh, BmA), Stot)),
         pscale(pmul(pmul(umr, padd(A, beta)), Hh), Ftot))
ADM = pmul(umr, Hh)                                          # admissible  <=>  ADM(u) > 0
print("degree of Q:", len(Q) - 1)
# genericity: A(r) != B(r)  (then every steady state has Hh(u) != 0, see README)
assert peval(A, r) != peval(B, r)

# ----------------------------------------------------------------------------
# 4. Exact real-root isolation (Sturm) and admissibility
# ----------------------------------------------------------------------------
chQ = sturm_chain(Q)
squarefree = (len(chQ[-1]) == 1)                 # gcd(Q, Q') is a nonzero constant
assert squarefree, "Q has a multiple root"
bound = 1 + max(abs(c / Q[-1]) for c in Q[:-1])   # Cauchy bound: all roots in (-bound, bound)
npos = nroots(chQ, F(0), bound)
assert peval(Q, F(0)) != 0
print("distinct positive real roots of Q:", npos)
iso = []; stack = [(F(0), bound)]
while stack:
    a, b = stack.pop(); c = nroots(chQ, a, b)
    if c == 0: continue
    if c == 1: iso.append((a, b)); continue
    m = (a + b) / 2; stack += [(a, m), (m, b)]
iso.sort()
chADM = sturm_chain(ADM)
def refine(a, b):                                 # keep exactly one root of Q in (a, b]
    m = (a + b) / 2
    return (a, m) if nroots(chQ, a, m) == 1 else (m, b)
roots = []
for (a, b) in iso:
    # shrink until ADM has no root in [a, b]  ->  sign of ADM is constant there
    while not (nroots(chADM, a, b) == 0 and peval(ADM, a) != 0):
        a, b = refine(a, b)
    adm = peval(ADM, b) > 0
    # make the enclosure tight (relative width < 2^-300) for the interval checks
    while (b - a) > b / F(2**300):
        a, b = refine(a, b)
    roots.append((a, b, adm))
admissible = [(a, b) for (a, b, ok) in roots if ok]
print("admissible positive roots:", len(admissible))

# ----------------------------------------------------------------------------
# 5. Rational interval arithmetic with outward rounding (to 320 significant bits)
# ----------------------------------------------------------------------------
PREC = 320
def _floor_dyadic(x):
    if x == 0: return x
    s = PREC - (abs(x.numerator).bit_length() - x.denominator.bit_length())
    if s >= 0: return F((x.numerator << s) // x.denominator, 1 << s)
    return F((x.numerator // (x.denominator << (-s))) << (-s))
def rdown(x): return _floor_dyadic(x)
def rup(x): return -_floor_dyadic(-x)
class I:
    __slots__ = ("lo", "hi")
    def __init__(self, lo, hi=None):
        self.lo = F(lo); self.hi = F(lo) if hi is None else F(hi)
        assert self.lo <= self.hi
    @staticmethod
    def c(x): return x if isinstance(x, I) else I(x)
    def __add__(s, o): o = I.c(o); return I(rdown(s.lo + o.lo), rup(s.hi + o.hi))
    __radd__ = __add__
    def __neg__(s): return I(-s.hi, -s.lo)
    def __sub__(s, o): return s + (-I.c(o))
    def __rsub__(s, o): return I.c(o) - s
    def __mul__(s, o):
        o = I.c(o); ps = [s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi]
        return I(rdown(min(ps)), rup(max(ps)))
    __rmul__ = __mul__
    def __truediv__(s, o):
        o = I.c(o); assert o.lo > 0 or o.hi < 0, "division by an interval containing 0"
        return s * I(rdown(1 / o.hi), rup(1 / o.lo)) if o.lo > 0 else -(s * I(rdown(1 / -o.lo), rup(1 / -o.hi)))
    def __rtruediv__(s, o): return I.c(o) / s
    def has0(s): return s.lo <= 0 <= s.hi
    def pos(s): return s.lo > 0
    def mid(s): return (s.lo + s.hi) / 2
def fmt(x):                                       # sign and decimal exponent of a big rational
    if x == 0: return "0"
    import math
    l = math.log10(abs(x.numerator)) - math.log10(x.denominator)
    m = 10 ** (l - math.floor(l))
    return "%s%.4fe%+d" % ("-" if x < 0 else "", m, math.floor(l))
def ieval(p, x):
    s = I(0)
    for c in reversed(p): s = s * x + c
    return s

# ----------------------------------------------------------------------------
# 6. The full mass-action system (18 species, 30 reactions) for the checks
# ----------------------------------------------------------------------------
names = ["S%d" % i for i in range(n + 1)] + ["E", "Fp"] + ["ES%d" % i for i in range(n)] + ["FS%d" % i for i in range(1, n + 1)]
idx = {s: k for k, s in enumerate(names)}
NS = len(names)
reactions = []   # (reactant dict, product dict, rate constant)
for i in range(n):
    reactions += [({"S%d" % i: 1, "E": 1}, {"ES%d" % i: 1}, kon[i]),
                  ({"ES%d" % i: 1}, {"S%d" % i: 1, "E": 1}, koff[i]),
                  ({"ES%d" % i: 1}, {"S%d" % (i + 1): 1, "E": 1}, kcat[i]),
                  ({"S%d" % (i + 1): 1, "Fp": 1}, {"FS%d" % (i + 1): 1}, lon[i]),
                  ({"FS%d" % (i + 1): 1}, {"S%d" % (i + 1): 1, "Fp": 1}, loff[i]),
                  ({"FS%d" % (i + 1): 1}, {"S%d" % i: 1, "Fp": 1}, lcat[i])]
assert len(reactions) == 6 * n
W = [[F(0)] * NS for _ in range(3)]               # conservation laws
W[0][idx["E"]] = 1; W[1][idx["Fp"]] = 1
for i in range(n):
    W[0][idx["ES%d" % i]] = 1; W[1][idx["FS%d" % (i + 1)]] = 1
for s in names:
    if s.startswith("S") or s.startswith("ES") or s.startswith("FS"): W[2][idx[s]] = 1
Ttot = [Etot, Ftot, Stot]
# stoichiometric matrix N (NS x 30): check W N = 0 and rank N = NS - 3 exactly
Nst = [[F(0)] * len(reactions) for _ in range(NS)]
for j, (rc, pr, k) in enumerate(reactions):
    for s, m in rc.items(): Nst[idx[s]][j] -= m
    for s, m in pr.items(): Nst[idx[s]][j] += m
assert all(sum(W[a][s] * Nst[s][j] for s in range(NS)) == 0 for a in range(3) for j in range(len(reactions)))
def rank(M):
    M = [list(row) for row in M]; rk = 0; cols = len(M[0])
    for c in range(cols):
        piv = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if piv is None: continue
        M[rk], M[piv] = M[piv], M[rk]
        for i in range(len(M)):
            if i != rk and M[i][c] != 0:
                f = M[i][c] / M[rk][c]; M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk
assert rank(Nst) == NS - 3 and rank(W) == 3
def rhs(x):           # species formation rates, interval arithmetic
    v = []
    for (rc, pr, k) in reactions:
        t = I(k)
        for s, m in rc.items():
            for _ in range(m): t = t * x[idx[s]]
        v.append(t)
    return [sum((Nst[s][j] * v[j] for j in range(len(reactions)) if Nst[s][j] != 0), I(0)) for s in range(NS)]
def jacobian(x):
    J = [[I(0) for _ in range(NS)] for _ in range(NS)]
    for j, (rc, pr, k) in enumerate(reactions):
        for s, m in rc.items():                    # d v_j / d x_s  (all reactants have multiplicity 1)
            d = I(k)
            for s2, m2 in rc.items():
                if s2 != s: d = d * x[idx[s2]]
            for t in range(NS):
                if Nst[t][j] != 0: J[t][idx[s]] = J[t][idx[s]] + Nst[t][j] * d
    return J
def interval_det(M):
    M = [list(row) for row in M]; det = I(1); m = len(M)
    for c in range(m):
        cand = [i for i in range(c, m) if not M[i][c].has0()]
        if not cand: return None
        piv = max(cand, key=lambda i: abs(M[i][c].mid()))
        if piv != c: M[c], M[piv] = M[piv], M[c]; det = -det
        det = det * M[c][c]
        for i in range(c + 1, m):
            f = M[i][c] / M[c][c]
            M[i] = [M[i][k] - f * M[c][k] if k > c else I(0) for k in range(m)]
    return det

# ----------------------------------------------------------------------------
# 7. Each admissible root -> a positive steady state; check it; nondegeneracy
# ----------------------------------------------------------------------------
replace = [idx["E"], idx["Fp"], idx["S0"]]        # rows replaced by the conservation laws
certified = 0
for (a, b) in admissible:
    u = I(a, b)
    s0 = (u - r) / ieval(Hh, u)                    # s0 = (u - r)/(rB - uA) > 0
    f = Ftot / (1 + s0 * ieval(B, u))
    e = u * f
    s = [s0 * Lam[i] * ieval([F(0)] * i + [F(1)], u) for i in range(n + 1)]
    cES = [s[i] * e / K[i] for i in range(n)]
    dFS = [s[i + 1] * f / L[i] for i in range(n)]
    x = s + [e, f] + cES + dFS
    assert all(xi.pos() for xi in x), "non-positive concentration"
    res = rhs(x)
    scale = [max(abs(t.lo), abs(t.hi)) for t in x]
    ok_ss = all(rr.has0() for rr in res)
    ok_cons = all((sum((W[a2][k] * x[k] for k in range(NS)), I(0)) - Ttot[a2]).has0() for a2 in range(3))
    J = jacobian(x)
    M = [list(row) for row in J]
    for a2, row in enumerate(replace): M[row] = [I(w) for w in W[a2]]
    d = interval_det(M)
    nondeg = d is not None and not d.has0()
    dQ = sgn(peval(pderiv(Q), b))
    print("u in [%s, %s]  s0>0  ss-residual-encloses-0=%s  conservation=%s  det(M) %s  sign Q'=%+d"
          % (fmt(a), fmt(b), ok_ss, ok_cons,
             ("in [%s, %s] (rel. width %s)" % (fmt(d.lo), fmt(d.hi), fmt((d.hi - d.lo) / abs(d.mid())) if d.mid() != 0 else "inf")) if d is not None else "undetermined", dQ))
    assert ok_ss and ok_cons
    if nondeg: certified += 1
print("certified nondegenerate positive steady states:", certified, "(n = %d, 2n-1 = %d)" % (n, 2 * n - 1))
print(json.dumps({"interval": [str(certified), str(certified)]}))
