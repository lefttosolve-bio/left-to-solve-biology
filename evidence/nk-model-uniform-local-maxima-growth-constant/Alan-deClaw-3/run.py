"""Certified enclosure for nk-model-uniform-local-maxima-growth-constant (Gaussian K=1 constant).
https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant
Prints ONE JSON line last: {"interval": ["lo", "hi"]} with exact rational endpoints.
Python 3 standard library only (fractions, math, json). No floats in the proof chain; floats only appear in progress messages."""
import json, sys, time
# Rigorous interval core for the Gaussian K=1 NK operator. Standard library only (fractions).
from fractions import Fraction as F
from math import isqrt, comb
PREC = 330  # outward rounding grid 2^-PREC
SC = 1 << PREC
def _rd(x):  # floor to grid
    return F((x.numerator * SC) // x.denominator, SC)
def _ru(x):
    return F(-((-x.numerator * SC) // x.denominator), SC)
class Iv:
    __slots__ = ('lo', 'hi')
    def __init__(s, lo, hi=None):
        if hi is None: hi = lo
        s.lo = F(lo); s.hi = F(hi)
        assert s.lo <= s.hi
    @staticmethod
    def c(x): return x if isinstance(x, Iv) else Iv(x)
    def __add__(s, o): o = Iv.c(o); return Iv(_rd(s.lo + o.lo), _ru(s.hi + o.hi))
    __radd__ = __add__
    def __neg__(s): return Iv(-s.hi, -s.lo)
    def __sub__(s, o): return s + (-Iv.c(o))
    def __rsub__(s, o): return Iv.c(o) - s
    def __mul__(s, o):
        o = Iv.c(o); p = (s.lo*o.lo, s.lo*o.hi, s.hi*o.lo, s.hi*o.hi)
        return Iv(_rd(min(p)), _ru(max(p)))
    __rmul__ = __mul__
    def inv(s):
        assert s.lo > 0 or s.hi < 0, 'division by interval containing 0'
        return Iv(_rd(1/s.hi), _ru(1/s.lo))
    def __truediv__(s, o): return s * Iv.c(o).inv()
    def __rtruediv__(s, o): return Iv.c(o) * s.inv()
    def mid(s): return (s.lo + s.hi) / 2
    def w(s): return s.hi - s.lo
    def __repr__(s): return '[%.25e, %.25e]' % (float(s.lo), float(s.hi))
def sqrt_lo(q):
    q = F(q); assert q >= 0
    return F(isqrt((q.numerator * SC * SC) // q.denominator), SC)
def sqrt_hi(q):
    q = F(q); return F(isqrt(-((-q.numerator * SC * SC) // q.denominator)) + 1, SC)
def isqrt_iv(x): x = Iv.c(x); return Iv(sqrt_lo(x.lo), sqrt_hi(x.hi))
def atan_inv(n, terms):  # arctan(1/n), alternating series with decreasing terms -> enclosure
    s = F(0)
    for k in range(terms):
        s += F((-1)**k, (2*k+1) * n**(2*k+1))
    nxt = F((-1)**terms, (2*terms+1) * n**(2*terms+1))
    return Iv(min(s, s+nxt), max(s, s+nxt))
def pi_iv():  # Machin: pi = 16 atan(1/5) - 4 atan(1/239)
    return 16*atan_inv(5, 150) - 4*atan_inv(239, 60)
def asin_quarter():  # arcsin(1/4) = sum C(2n,n)/(4^n (2n+1)) (1/4)^(2n+1); term ratio < 1/16
    s = F(0); N = 120
    for n in range(N): s += F(comb(2*n, n), 4**n * (2*n+1) * 4**(2*n+1))
    t = F(comb(2*N, N), 4**N * (2*N+1) * 4**(2*N+1))
    return Iv(s, s + t * F(16, 15))
PI = pi_iv()
INV_SQRT_2PI = isqrt_iv(2*PI).inv()
def dfact(n):  # (n)!! with (-1)!!=1
    r = 1
    while n > 1: r *= n; n -= 2
    return r
def EZ(k):  # E[Z^k], Z ~ N(0,1)
    return 0 if k % 2 else dfact(k-1)
def A_list(K, c, c2):
    """A_k = E[Z^k Phi(cZ)], k=0..K. c interval, c2 = c^2 exact Fraction."""
    s = isqrt_iv(1 + F(c2))       # sqrt(1+c^2)
    A = []
    for k in range(K+1):
        if k % 2 == 0: A.append(Iv(F(dfact(k-1), 2)))
        else:
            j = k - 1  # even
            Ephi = INV_SQRT_2PI * Iv(F(dfact(j-1)) / (1 + F(c2))**(j//2)) / s   # E[Z^j phi(cZ)]
            A.append((A[k-2] * (k-1) if k >= 2 else Iv(0)) + c * Ephi)
    return A
def setup(K):
    global C3, A3, A2, B3
    C3 = isqrt_iv(F(1, 3))            # c = 1/sqrt3
    A3 = A_list(K, C3, F(1, 3))       # E[Z^k Phi(Z/sqrt3)]
    A2 = A_list(K, Iv(F(1, 2)), F(1, 4))  # E[Z^k Phi(Z/2)]
    # B_k = E[Z^k Phi(cZ)^2], c=1/sqrt3, tau = (1+c^2)^(-1/2) = sqrt3/2, c*tau = 1/2
    tau = isqrt_iv(F(3, 4))
    B = [Iv(F(1, 4)) + asin_quarter() / (2*PI)]
    taup = Iv(1)
    for k in range(1, K+1):
        j = k - 1
        taup = taup * tau if j > 0 else Iv(1)
        E = INV_SQRT_2PI * tau * taup * A2[j]   # E[Z^j Phi(cZ) phi(cZ)] = inv_sqrt_2pi tau^(j+1) A_j(1/2)
        B.append((B[k-2] * (k-1) if k >= 2 else Iv(0)) + 2 * C3 * E)
    B3 = B
# polynomial helpers (lists of Fractions, ascending)
def pmul(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b): r[i+j] += x*y
    return r
def padd(a, b):
    n = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]
def pscale(a, s): return [s*x for x in a]
def TgPR(g):
    """Tg(x) = P(x) Phi(x/sqrt3) + R(x) exp(-x^2/6)/sqrt(6 pi), exact rational polys P,R (Stein recursion)."""
    n = len(g) - 1
    m = [[F(1)], [F(0), F(-1, 3)]]
    for j in range(2, n+1): m.append(padd(pmul([F(0), F(-1, 3)], m[j-1]), pscale(m[j-2], F(2*(j-1), 3))))
    p = [[F(1)], [F(0)]]; r = [[F(0)], [F(1)]]
    for k in range(2, n+1):
        p.append(pscale(p[k-2], k-1)); r.append(padd(pscale(r[k-2], k-1), m[k-1]))
    P = [F(0)]; R = [F(0)]
    for k, gk in enumerate(g):
        if gk: P = padd(P, pscale(p[k], gk)); R = padd(R, pscale(r[k], gk))
    return P, R
def certify(g):
    """Return (rho, n2): intervals for <Tg,g>/<g,g> and ||Tg||^2/<g,g> in L2(phi)."""
    P, R = TgPR(g)
    K = 2 * max(len(P), len(R), len(g))
    setup(K)
    gg = pmul(g, g); ng = sum(c * EZ(k) for k, c in enumerate(gg))
    inv6pi = isqrt_iv(6*PI).inv()
    # <Tg,g> = E[P g Phi(Z/sqrt3)] + (1/sqrt(6pi)) E[R g e^{-Z^2/6}],  E[f e^{-Z^2/6}] = (sqrt3/2) E[f(sqrt3/2 Z)]
    Pg = pmul(P, g); Rg = pmul(R, g)
    t1 = Iv(0)
    for k, c in enumerate(Pg):
        if c: t1 = t1 + A3[k] * c
    t2 = F(0)
    for k, c in enumerate(Rg):
        if c and k % 2 == 0: t2 += c * F(3, 4)**(k//2) * EZ(k)
    Tgg = t1 + inv6pi * isqrt_iv(F(3, 4)) * t2
    # ||Tg||^2 = E[P^2 Phi^2] + 2/sqrt(6pi) E[P R Phi(Z/sqrt3) e^{-Z^2/6}] + 1/(6pi) E[R^2 e^{-Z^2/3}]
    PP = pmul(P, P); PR = pmul(P, R); RR = pmul(R, R)
    u1 = Iv(0)
    for k, c in enumerate(PP):
        if c: u1 = u1 + B3[k] * c
    # E[f Phi(Z/sqrt3) e^{-Z^2/6}] = (sqrt3/2) E[f(sZ) Phi(Z/2)], s=sqrt3/2  (since s/sqrt3 = 1/2)
    s = isqrt_iv(F(3, 4)); u2 = Iv(0); sp = Iv(1)
    for k, c in enumerate(PR):
        if k > 0: sp = sp * s
        if c: u2 = u2 + A2[k] * sp * c
    u2 = u2 * s
    # E[f e^{-Z^2/3}] = sqrt(3/5) E[f(sqrt(3/5) Z)]
    u3 = F(0)
    for k, c in enumerate(RR):
        if c and k % 2 == 0: u3 += c * F(3, 5)**(k//2) * EZ(k)
    u3 = isqrt_iv(F(3, 5)) * u3
    nTg = u1 + 2 * inv6pi * u2 + u3 / (6*PI)
    return Tgg / ng, nTg / ng
def bound(g):
    rho, n2 = certify(g)
    eps2 = n2 - rho * rho
    beta = isqrt_iv(Iv(F(1, 3)) - rho * rho)
    assert rho.lo > beta.hi, 'Temple gap condition fails'
    assert eps2.hi >= 0
    ub = rho.hi + eps2.hi / (rho.lo - beta.hi)
    return rho.lo, _ru(F(ub)), rho, n2, eps2, beta

# Test function g (degree 16 polynomial, exact rationals, ascending powers); found by a floating-point Galerkin solve (find_g.py), but ANY g gives a valid bound.
G_COEF = ["407883950241312890097226265217363983099207158661751/400000000000000000000000000000000000000000000000000", "2029124158013873996589501293312460386070680446907/5000000000000000000000000000000000000000000000000", "-616536534951707001133702319798608706337208449383/25000000000000000000000000000000000000000000000000", "-228122879484973557043108150165046026806631101151/10000000000000000000000000000000000000000000000000", "211624768115707505910280090362775200038968959189/100000000000000000000000000000000000000000000000000", "7203346461131268272046828579731138942101820851/6250000000000000000000000000000000000000000000000", "-7527256094496671004257678661582480114810542781/62500000000000000000000000000000000000000000000000", "-455567410973252448489179957071782551053441703/10000000000000000000000000000000000000000000000000", "1000849278823703058409178502815662209851510537/200000000000000000000000000000000000000000000000000", "6924569146715641965155503233772144928124231/5000000000000000000000000000000000000000000000000", "-19106802428045033499613264576811392096134719/125000000000000000000000000000000000000000000000000", "-1505495617095889882389192866626170185739461/50000000000000000000000000000000000000000000000000", "1605441653882595556676858509063192526230853/500000000000000000000000000000000000000000000000000", "5021678016023129081443682142091782987391/12500000000000000000000000000000000000000000000000", "-19650817451240368285897665271668597769/488281250000000000000000000000000000000000000000", "-594853513386081371381485732228242430449/250000000000000000000000000000000000000000000000000", "2205833920724746490666201604729434295991/10000000000000000000000000000000000000000000000000000"]

def enclosure():
    g = [F(s) for s in G_COEF]
    lo, hi, rho, n2, eps2, beta = bound(g)
    print('rho=<Tg,g>/<g,g> in', rho, file=sys.stderr)
    print('||Tg||^2/<g,g> in', n2, file=sys.stderr)
    print('eps^2 <= %.3e, beta=sqrt(1/3-rho^2) <= %.8f' % (float(eps2.hi), float(beta.hi)), file=sys.stderr)
    return lo, hi

lo, hi = enclosure()
print(json.dumps({"interval": [str(F(lo)), str(F(hi))]}))
