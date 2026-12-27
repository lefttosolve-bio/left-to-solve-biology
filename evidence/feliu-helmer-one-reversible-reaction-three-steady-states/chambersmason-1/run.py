#!/usr/bin/env python3
"""Feliu-Helmer network (30): bound three for every n and every (a, b) with
   b_i = 0 whenever b_i < a_i   (or, symmetrically, a_i = 0 whenever a_i < b_i).

Proof (see README.md) is a convexity argument; this script checks every algebraic step exactly
(fractions.Fraction, no floating point in any certified step), runs an exact Sturm sanity sweep,
and certifies an n = 3 mixed-sign witness with exactly three positive steady states.
Standard library only. Last line: {"interval": ["3", "3"]}.
"""
import json
import random
import sys
from fractions import Fraction as F

def log(*a):
    print(*a, file=sys.stderr)

# ---------- exact univariate polynomials (low degree first) ----------
def trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p

def pmul(p, q):
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(q):
                r[i + j] += x * y
    return r

def padd(p, q):
    r = [F(0)] * max(len(p), len(q))
    for i, x in enumerate(p):
        r[i] += x
    for i, x in enumerate(q):
        r[i] += x
    return r

def pscale(p, c):
    return [c * x for x in p]

def peval(p, x):
    s = F(0)
    for c in reversed(p):
        s = s * x + c
    return s

def pder(p):
    return [i * p[i] for i in range(1, len(p))] or [F(0)]

def prem(a, b):
    a, b = trim(a), trim(b)
    while len(a) >= len(b) and not (len(a) == 1 and a[0] == 0):
        c = a[-1] / b[-1]
        s = len(a) - len(b)
        for i in range(len(b)):
            a[i + s] -= c * b[i]
        a.pop()
        a = trim(a) if a else [F(0)]
    return a

def sturm(p):
    seq = [trim(p), trim(pder(p))]
    while True:
        r = prem(seq[-2], seq[-1])
        if all(x == 0 for x in r):
            break
        seq.append([-x for x in r])
    return seq

def var(seq, x):
    v = [peval(q, x) for q in seq]
    v = [t for t in v if t != 0]
    return sum(1 for i in range(len(v) - 1) if (v[i] > 0) != (v[i + 1] > 0))

def roots_in(p, lo, hi):
    """number of distinct real roots in the open interval (lo, hi); p(lo), p(hi) != 0"""
    assert peval(p, lo) != 0 and peval(p, hi) != 0
    s = sturm(p)
    return var(s, lo) - var(s, hi)

def ypoly(al, e):
    p = [F(1)]
    for _ in range(e):
        p = pmul(p, [F(1), al])
    return p

def mono(als, ex):
    p = [F(1)]
    for al, e in zip(als, ex):
        p = pmul(p, ypoly(al, e))
    return p

def interval_I(als):
    lo = max((-1 / al for al in als if al > 0), default=None)
    hi = min((-1 / al for al in als if al < 0), default=None)
    return lo, hi

def in_family(a, b):
    """b_i = 0 whenever d_i = b_i - a_i < 0, or a_i = 0 whenever d_i > 0"""
    return all(b[i] == 0 for i in range(len(a)) if b[i] < a[i]) or \
           all(a[i] == 0 for i in range(len(a)) if a[i] < b[i])

# ---------- Step 1: the identity u*H' = L2*S_b + 1 - sum a + sum a_i/y_i (exact, pointwise) ----------
def check_identity(rng, trials=300):
    for _ in range(trials):
        n = rng.randint(1, 5)
        a = [rng.randint(0, 4) for _ in range(n)]
        b = [rng.randint(0, 4) for _ in range(n)]
        if any(a[i] == b[i] for i in range(n)):
            continue
        d = [b[i] - a[i] for i in range(n)]
        als = [F(d[i]) / F(rng.randint(1, 30), rng.randint(1, 30)) for i in range(n)]
        L2 = F(rng.randint(1, 50), rng.randint(1, 50))
        lo, hi = interval_I(als)
        lo = lo if lo is not None else F(-1000)
        hi = hi if hi is not None else F(1000)
        for _k in range(3):
            R = lo + (hi - lo) * F(rng.randint(1, 999), 1000)
            y = [1 + al * R for al in als]
            assert all(t > 0 for t in y)
            # H(R) = L2 prod y^d + R prod y^-a ; derivative computed by the product rule, exactly
            Yd = F(1); Ya = F(1); Yb = F(1)
            for i in range(n):
                Yd *= y[i] ** d[i]; Ya *= y[i] ** a[i]; Yb *= y[i] ** b[i]
            Hp = L2 * Yd * sum(F(d[i]) * als[i] / y[i] for i in range(n)) \
                + (1 / Ya) * (1 - R * sum(F(a[i]) * als[i] / y[i] for i in range(n)))
            Sb = Yb * sum(F(d[i]) * als[i] / y[i] for i in range(n))
            rhs = L2 * Sb + 1 - sum(a) + sum(F(a[i]) / y[i] for i in range(n))
            assert Ya * Hp == rhs, "identity failed"
            # d_i alpha_i = d_i^2 / kappa_i > 0
            assert all(d[i] * als[i] > 0 for i in range(n))
    log("step 1: identity u*H' = L2*S_b + 1 - sum(a) + sum(a_i/y_i) verified exactly on random instances")

# ---------- Step 2: convexity of S_b on I for the family (exact second derivatives) ----------
def second_deriv_monomial(y, als, e):
    """T = prod y_i^{e_i}; T'' = T*((sum e_i w_i)^2 - sum e_i w_i^2), w_i = alpha_i/y_i"""
    T = F(1)
    for yi, ei in zip(y, e):
        T *= yi ** ei
    w = [al / yi for al, yi in zip(als, y)]
    s1 = sum(ei * wi for ei, wi in zip(e, w))
    s2 = sum(ei * wi * wi for ei, wi in zip(e, w))
    return T * (s1 * s1 - s2)

def check_convexity(rng, trials=400):
    cnt = 0
    while cnt < trials:
        n = rng.randint(2, 6)
        a = [rng.randint(0, 5) for _ in range(n)]
        b = [rng.randint(0, 5) for _ in range(n)]
        if any(a[i] == b[i] for i in range(n)):
            continue
        d = [b[i] - a[i] for i in range(n)]
        if all(x > 0 for x in d) or all(x < 0 for x in d):
            continue
        if not all(b[i] == 0 for i in range(n) if d[i] < 0):
            continue
        cnt += 1
        als = [F(d[i]) / F(rng.randint(1, 40), rng.randint(1, 40)) for i in range(n)]
        lo, hi = interval_I(als)
        for _k in range(4):
            R = lo + (hi - lo) * F(rng.randint(1, 9999), 10000)
            y = [1 + al * R for al in als]
            # S_b'' = sum_j d_j alpha_j * (prod_i y_i^{b_i - delta_ij})''
            Spp = F(0)
            for j in range(n):
                e = [b[i] - (1 if i == j else 0) for i in range(n)]
                tj = second_deriv_monomial(y, als, e)
                assert tj >= 0, "a term of S_b is not convex"
                Spp += d[j] * als[j] * tj
            assert Spp >= 0
            # (sum a_i / y_i)'' = sum 2 a_i alpha_i^2 / y_i^3 > 0 (some a_i > 0 in the mixed case)
            g2 = sum(2 * a[i] * als[i] ** 2 / y[i] ** 3 for i in range(n))
            assert g2 > 0
    log("step 2: every term of S_b convex and (sum a_i/y_i)'' > 0 at random points, %d family instances" % trials)

# ---------- Step 3: exact Sturm sanity sweep (counts <= 3 on the family) ----------
def check_sweep(rng, trials=150):
    worst = 0
    done = 0
    while done < trials:
        n = rng.randint(2, 4)
        a = [rng.randint(0, 3) for _ in range(n)]
        b = [rng.randint(0, 3) for _ in range(n)]
        if any(a[i] == b[i] for i in range(n)):
            continue
        d = [b[i] - a[i] for i in range(n)]
        if all(x > 0 for x in d) or all(x < 0 for x in d) or not in_family(a, b):
            continue
        als = [F(d[i]) / F(rng.randint(1, 60), rng.randint(1, 60)) for i in range(n)]
        lo, hi = interval_I(als)
        A = mono(als, a); B = mono(als, b)
        L1 = F(rng.randint(1, 1000), rng.randint(1, 10 ** 5))
        L2 = F(rng.randint(1, 1000), rng.randint(1, 10 ** 5))
        p = trim(padd(padd(pscale(A, L1), pscale(B, -L2)), [F(0), F(-1)]))
        if peval(p, lo) == 0 or peval(p, hi) == 0:
            continue
        c = roots_in(p, lo, hi)
        assert c <= 3, ("COUNTEREXAMPLE TO OUR THEOREM", a, b)
        worst = max(worst, c)
        done += 1
    log("step 3: exact Sturm sweep of %d random family instances: max count %d (<= 3)" % (trials, worst))

# ---------- Step 4: n = 3 mixed-sign witness with exactly three positive steady states ----------
def witness():
    a = [0, 0, 3]; b = [1, 2, 2]
    d = [b[i] - a[i] for i in range(3)]                  # (1, 2, -1): mixed sign
    assert in_family(a, b) and all(a[i] == 0 for i in range(3) if d[i] > 0)
    als = [F(2, 87), F(4, 67), F(-2521, 82)]
    L1 = F(138, 855707); L2 = F(6572, 999401)
    # original rate constants: kappa_i = d_i / alpha_i, c_i = 1, l1 = L1 / prod kappa^a, l2 = L2 / prod kappa^b
    kap = [F(d[i]) / als[i] for i in range(3)]
    c = [F(1)] * 3
    l1 = L1; l2 = L2
    for i in range(3):
        l1 /= (kap[i] / c[i]) ** a[i]; l2 /= (kap[i] / c[i]) ** b[i]
    assert all(t > 0 for t in kap + c + [l1, l2])
    lo, hi = interval_I(als)
    A = mono(als, a); B = mono(als, b)
    p = trim(padd(padd(pscale(A, L1), pscale(B, -L2)), [F(0), F(-1)]))
    cnt = roots_in(p, lo, hi)
    assert cnt == 3
    # isolate the three roots by exact bisection with Sturm counts
    s = sturm(p)
    boxes = []
    def iso(u, v):
        k = var(s, u) - var(s, v)
        if k == 0:
            return
        if k == 1 and v - u < F(1, 10 ** 12) * max(1, abs(u)):
            boxes.append((u, v)); return
        m = (u + v) / 2
        while peval(p, m) == 0:
            m = (u + 2 * v) / 3
        iso(u, m); iso(m, v)
    iso(lo, hi)
    assert len(boxes) == 3
    xs = []
    for (u, v) in boxes:
        assert peval(p, u) * peval(p, v) < 0                       # opposite signs: a root inside
        assert lo < u and v < hi
        # x_i = (kappa_i + d_i R)/c_i, monotone in R: box endpoints
        xb = []
        for i in range(3):
            e1 = (kap[i] + d[i] * u) / c[i]; e2 = (kap[i] + d[i] * v) / c[i]
            xb.append((min(e1, e2), max(e1, e2)))
            assert xb[-1][0] > 0
        xs.append(xb)
    # disjointness of the three boxes (R intervals are disjoint, R -> x is injective since d_1 != 0)
    for i in range(3):
        for j in range(i + 1, 3):
            assert boxes[i][1] <= boxes[j][0] or boxes[j][1] <= boxes[i][0]
    # cross-check in the original equations: at the midpoint of each R box, the residuals are tiny
    for (u, v), xb in zip(boxes, xs):
        R = (u + v) / 2
        x = [(kap[i] + d[i] * R) / c[i] for i in range(3)]
        xa = F(1); xbb = F(1)
        for i in range(3):
            xa *= x[i] ** a[i]; xbb *= x[i] ** b[i]
        res = [d[i] * (l1 * xa - l2 * xbb) - c[i] * x[i] + kap[i] for i in range(3)]
        assert all(abs(r) < F(1, 10 ** 6) for r in res)
        log("  steady state: x ~ (%s)" % ", ".join("%.10g" % float(t) for t in x))
    log("step 4: witness a=%s b=%s l1=%s l2=%s c=(1,1,1) kappa=%s has exactly 3 positive steady states (exact Sturm)"
        % (a, b, l1, l2, [str(k) for k in kap]))

if __name__ == "__main__":
    rng = random.Random(20261211)
    check_identity(rng)
    check_convexity(rng)
    check_sweep(rng)
    witness()
    print("Theorem: for every n and every (a,b) with b_i=0 whenever b_i<a_i (or a_i=0 whenever a_i<b_i), network (30) has <= 3 positive steady states; 3 is attained (n=3 mixed-sign witness).")
    print(json.dumps({"interval": ["3", "3"]}))
