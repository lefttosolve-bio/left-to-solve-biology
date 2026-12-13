#!/usr/bin/env python3
"""Nine positive nondegenerate steady states of the 5-site sequential distributive phosphorylation network.

Network (mass action), i = 0..4:
    S_i + E     <-> ES_i      -> S_{i+1} + E      rates kon[i], koff[i], kcat[i]
    S_{i+1} + F <-> FS_{i+1}  -> S_i + F          rates lon[i], loff[i], lcat[i]
18 species, 30 rate constants, conserved totals Etot, Ftot, Stot. All data below are positive rationals.

The program works in exact rational arithmetic (fractions.Fraction) throughout:
 1. it builds, from the rate constants, the univariate polynomial P(u), u = [E]/[F], whose admissible positive roots
    are exactly the positive steady states in the compatibility class (derivation in README.md), and checks the
    underlying identities exactly at rational sample points against the full ODE right-hand side;
 2. it checks P is squarefree, counts and isolates its positive roots with a Sturm sequence;
 3. for each root it proves, on the isolating interval, that all 18 concentrations are positive;
 4. it encloses the 18x18 Jacobian of (15 independent ODE components, 3 conservation laws) on that interval and
    proves by interval Gaussian elimination that its determinant is nonzero (nondegeneracy).
It prints the number N of certified nondegenerate positive steady states as the interval [N, N].
"""
import json
from fractions import Fraction as Fr

N_SITES = 5
PARAMS = {
    "kon": ["135287/5000000", "160872000/268853", "402907/2478685", "253377500/172717", "230771000/348751"],
    "koff": ["135287/46309700", "2681200/27887", "402907/8973990", "101351/13443", "1153855/57663"],
    "kcat": ["135287/46309700", "2681200/27887", "402907/8973990", "101351/13443", "1153855/57663"],
    "lon": ["135287/4032795", "4826160000/495737", "402907/3454340", "50675500000/348751", "115385500000/32791"],
    "loff": ["1", "1", "1", "1", "1"],
    "lcat": ["1", "1", "1", "1", "1"],
    "Etot": "54692527683/5000000000000",
    "Ftot": "485151/10000000",
    "Stot": "696621/10000000",
}


# ---------------------------------------------------------------- exact polynomials (lists, ascending degree)
def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def padd(p, q):
    m = max(len(p), len(q))
    return trim([(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(m)])


def pscale(p, c):
    return trim([c * x for x in p])


def pmul(p, q):
    if not p or not q:
        return []
    out = [Fr(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i + j] += x * y
    return trim(out)


def pval(p, x):
    acc = Fr(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def prem(a, b):
    a = trim(a)
    while len(a) >= len(b):
        c = a[-1] / b[-1]
        k = len(a) - len(b)
        a = trim([a[i] - (c * b[i - k] if i >= k else 0) for i in range(len(a) - 1)])
    return a


def sturm_chain(p):
    chain = [trim(p), trim([i * c for i, c in enumerate(p)][1:])]
    while True:
        r = prem(chain[-2], chain[-1])
        if not r:
            return chain
        chain.append([-c for c in r])


def variations(chain, x):
    signs = [v > 0 for v in (pval(q, x) for q in chain) if v != 0]
    return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1])


def roots_between(chain, lo, hi):
    """Number of distinct real roots in (lo, hi]; lo and hi must not be roots of chain[0]."""
    return variations(chain, lo) - variations(chain, hi)


# ---------------------------------------------------------------- the model
def species_index(n):
    names = ["E", "F"] + ["S%d" % i for i in range(n + 1)] + ["ES%d" % i for i in range(n)] + ["FS%d" % (i + 1) for i in range(n)]
    return names, {name: k for k, name in enumerate(names)}


def reactions(n, par):
    """List of (rate constant, reactant names, product names)."""
    out = []
    for i in range(n):
        s, s1, es, fs = "S%d" % i, "S%d" % (i + 1), "ES%d" % i, "FS%d" % (i + 1)
        out.append((par["kon"][i], [s, "E"], [es]))
        out.append((par["koff"][i], [es], [s, "E"]))
        out.append((par["kcat"][i], [es], [s1, "E"]))
        out.append((par["lon"][i], [s1, "F"], [fs]))
        out.append((par["loff"][i], [fs], [s1, "F"]))
        out.append((par["lcat"][i], [fs], [s, "F"]))
    return out


def rhs(n, par, conc):
    """Mass-action right-hand side; conc maps species name -> number."""
    names, idx = species_index(n)
    out = [0] * len(names)
    for k, reac, prod in reactions(n, par):
        v = k
        for name in reac:
            v = v * conc[name]
        for name in reac:
            out[idx[name]] = out[idx[name]] - v
        for name in prod:
            out[idx[name]] = out[idx[name]] + v
    return out


def totals(n, conc):
    e = conc["E"] + sum(conc["ES%d" % i] for i in range(n))
    f = conc["F"] + sum(conc["FS%d" % (i + 1)] for i in range(n))
    s = sum(conc["S%d" % i] for i in range(n + 1)) + sum(conc["ES%d" % i] for i in range(n)) + sum(conc["FS%d" % (i + 1)] for i in range(n))
    return e, f, s


def reduced(n, par):
    """a_i, K_i, L_i and the polynomials of the reduction (see README.md)."""
    K = [(par["koff"][i] + par["kcat"][i]) / par["kon"][i] for i in range(n)]
    L = [(par["loff"][i] + par["lcat"][i]) / par["lon"][i] for i in range(n)]
    lam = [(par["kcat"][i] / K[i]) / (par["lcat"][i] / L[i]) for i in range(n)]
    a = [Fr(1)]
    for i in range(n):
        a.append(a[-1] * lam[i])
    r = par["Etot"] / par["Ftot"]
    phi0 = list(a)                                             # sum a_i u^i
    A = [Fr(0)] + [a[i] / K[i] for i in range(n)]              # u * sum a_i u^i / K_i
    B = [Fr(0)] + [a[i + 1] / L[i] for i in range(n)]          # sum a_{i+1} u^{i+1} / L_i
    x = [r, Fr(-1)]                                            # r - u
    y = padd(A, pscale(B, -r))                                 # A - r B
    z = padd(A, pscale(pmul([Fr(0), Fr(1)], B), -1))           # A - u B
    # Stot*y*z - x*phi0*z - Ftot*x*(A+B)*y
    P = padd(pscale(pmul(y, z), par["Stot"]),
             pscale(padd(pmul(pmul(x, phi0), z), pscale(pmul(pmul(x, padd(A, B)), y), par["Ftot"])), -1))
    return a, K, L, x, y, z, P


def state(n, par, a, K, L, u, s0, f):
    """The steady-state parametrisation: any numbers (or intervals) u, s0, f give a zero of the ODE right-hand side."""
    conc = {"F": f, "E": u * f}
    power = 1
    for i in range(n + 1):
        conc["S%d" % i] = s0 * a[i] * power
        power = power * u
    for i in range(n):
        conc["ES%d" % i] = conc["E"] * conc["S%d" % i] * (1 / K[i])
        conc["FS%d" % (i + 1)] = conc["F"] * conc["S%d" % (i + 1)] * (1 / L[i])
    return conc


# ---------------------------------------------------------------- interval arithmetic with rational endpoints
DEN = 10 ** 90


def down(q):
    return Fr((q.numerator * DEN) // q.denominator, DEN)


def up(q):
    return Fr(-((-q.numerator * DEN) // q.denominator), DEN)


class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = Fr(lo)
        self.hi = Fr(lo if hi is None else hi)
        assert self.lo <= self.hi

    @staticmethod
    def of(v):
        return v if isinstance(v, Iv) else Iv(v)

    def __add__(self, o):
        o = Iv.of(o)
        return Iv(down(self.lo + o.lo), up(self.hi + o.hi))

    __radd__ = __add__

    def __neg__(self):
        return Iv(-self.hi, -self.lo)

    def __sub__(self, o):
        return self + (-Iv.of(o))

    def __rsub__(self, o):
        return Iv.of(o) + (-self)

    def __mul__(self, o):
        o = Iv.of(o)
        c = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi]
        return Iv(down(min(c)), up(max(c)))

    __rmul__ = __mul__

    def inv(self):
        assert self.lo > 0 or self.hi < 0, "division by an interval containing zero"
        return Iv(down(1 / self.hi), up(1 / self.lo))

    def __truediv__(self, o):
        return self * Iv.of(o).inv()

    def __rtruediv__(self, o):
        return Iv.of(o) * self.inv()

    def positive(self):
        return self.lo > 0

    def nonzero(self):
        return self.lo > 0 or self.hi < 0

    def mig(self):
        return min(abs(self.lo), abs(self.hi)) if self.nonzero() else Fr(0)


def ival(p, x):
    acc = Iv(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def det_nonzero(m):
    """Interval Gaussian elimination: True if every real matrix inside m is nonsingular."""
    m = [row[:] for row in m]
    size = len(m)
    for col in range(size):
        piv = max(range(col, size), key=lambda rr: m[rr][col].mig())
        if not m[piv][col].nonzero():
            return False
        m[col], m[piv] = m[piv], m[col]
        for rr in range(col + 1, size):
            if m[rr][col].lo == 0 and m[rr][col].hi == 0:
                continue
            factor = m[rr][col] / m[col][col]
            for cc in range(col + 1, size):
                m[rr][cc] = m[rr][cc] - factor * m[col][cc]
    return True


def jacobian(n, par, conc):
    """Rows: d/dx of the ODE components of all species except E, F, S0, then the three conservation laws."""
    names, idx = species_index(n)
    size = len(names)
    jac = [[Iv(0) for _ in range(size)] for _ in range(size)]
    for k, reac, prod in reactions(n, par):
        for j, name in enumerate(reac):
            dv = Iv(k)
            for other in reac[:j] + reac[j + 1:]:
                dv = dv * conc[other]
            col = idx[name]
            for nm in reac:
                jac[idx[nm]][col] = jac[idx[nm]][col] - dv
            for nm in prod:
                jac[idx[nm]][col] = jac[idx[nm]][col] + dv
    one = Iv(1)
    rows = {"E": ["E"] + ["ES%d" % i for i in range(n)],
            "F": ["F"] + ["FS%d" % (i + 1) for i in range(n)],
            "S0": ["S%d" % i for i in range(n + 1)] + ["ES%d" % i for i in range(n)] + ["FS%d" % (i + 1) for i in range(n)]}
    for target, members in rows.items():
        jac[idx[target]] = [one if names[c] in members else Iv(0) for c in range(size)]
    return jac


# ---------------------------------------------------------------- main
def main():
    n = N_SITES
    par = {k: ([Fr(v) for v in val] if isinstance(val, list) else Fr(val)) for k, val in PARAMS.items()}
    for key in ("kon", "koff", "kcat", "lon", "loff", "lcat"):
        assert len(par[key]) == n and all(v > 0 for v in par[key])
    assert par["Etot"] > 0 and par["Ftot"] > 0 and par["Stot"] > 0
    a, K, L, x, y, z, P = reduced(n, par)

    # Identities behind the reduction, checked exactly at rational points (they are identities of rational functions):
    # (i) the parametrisation annihilates the ODE right-hand side for arbitrary u, s0, f;
    for u0, s00, f0 in [(Fr(3, 7), Fr(5, 2), Fr(11, 13)), (Fr(17, 5), Fr(1, 9), Fr(7, 3)), (Fr(1, 100), Fr(40), Fr(2, 31))]:
        assert all(v == 0 for v in rhs(n, par, state(n, par, a, K, L, u0, s00, f0)))
    # (ii) with s0 = x/y and f = Ftot*y/z the kinase and phosphatase totals are exact and
    #      Stot - (substrate total) = P/(y*z).
    for u0 in [Fr(3, 7), Fr(17, 5), Fr(1, 100), Fr(1234, 10), Fr(99999, 7)]:
        xv, yv, zv = pval(x, u0), pval(y, u0), pval(z, u0)
        assert yv != 0 and zv != 0
        conc = state(n, par, a, K, L, u0, xv / yv, par["Ftot"] * yv / zv)
        et, ft, st = totals(n, conc)
        assert et == par["Etot"] and ft == par["Ftot"] and par["Stot"] - st == pval(P, u0) / (yv * zv)

    # P vanishes at u = 0 (y and z have no constant term); remove that factor before counting positive roots
    while P[0] == 0:
        P = P[1:]
    chain = sturm_chain(P)
    assert len(chain[-1]) == 1, "P must be squarefree"
    # Cauchy bound for the positive roots
    bound = 1 + max(abs(c / P[-1]) for c in P[:-1])
    tiny = Fr(1, 10 ** 6)
    while roots_between(chain, Fr(0), tiny) != 0:
        tiny /= 10
    total_pos = roots_between(chain, tiny, bound)

    intervals = []

    def isolate(lo, hi):
        k = roots_between(chain, lo, hi)
        if k == 0:
            return
        if k == 1:
            intervals.append((lo, hi))
            return
        mid = (lo + hi) / 2
        while pval(P, mid) == 0:
            mid = (lo + mid) / 2
        isolate(lo, mid)
        isolate(mid, hi)

    isolate(tiny, bound)
    assert len(intervals) == total_pos

    certified = 0
    report = []
    for lo, hi in intervals:
        # refine to width < 1e-60 (P has opposite signs at the ends of an isolating interval of a simple root)
        assert (pval(P, lo) > 0) != (pval(P, hi) > 0)
        while hi - lo > Fr(1, 10 ** 60):
            mid = (lo + hi) / 2
            if pval(P, mid) == 0:
                lo, hi = mid - (hi - lo) / 8, mid + (hi - lo) / 8
                continue
            if (pval(P, lo) > 0) != (pval(P, mid) > 0):
                hi = mid
            else:
                lo = mid
        u = Iv(lo, hi)
        xi, yi, zi = ival(x, u), ival(y, u), ival(z, u)
        if not (xi.nonzero() and yi.nonzero() and zi.nonzero()):
            report.append((lo, "undecided"))
            continue
        s0 = xi / yi
        f = par["Ftot"] * yi / zi
        if not (s0.positive() and f.positive()):
            report.append((lo, "not positive"))
            continue
        conc = state(n, par, a, K, L, u, s0, f)
        assert all(Iv.of(v).positive() for v in conc.values())
        if det_nonzero(jacobian(n, par, {k: Iv.of(v) for k, v in conc.items()})):
            certified += 1
            report.append((lo, "positive, nondegenerate"))
        else:
            report.append((lo, "positive, nondegeneracy not certified"))

    print("degree of P:", len(P) - 1, " positive roots of P:", total_pos)
    for lo, verdict in report:
        print("u = [E]/[F] ~ %.12g : %s" % (float(lo), verdict))
    print("certified nondegenerate positive steady states:", certified)
    print(json.dumps({"interval": [str(certified), str(certified)]}))


if __name__ == "__main__":
    main()
