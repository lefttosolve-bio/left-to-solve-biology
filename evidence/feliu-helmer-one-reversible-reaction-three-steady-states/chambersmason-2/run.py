#!/usr/bin/env python3
"""Feliu-Helmer Conjecture 4.1: network (30) has at most three positive steady states, for every n, a, b
and all positive rate constants; three is attained.

The proof is in README.md. This script re-checks every identity of the proof in exact rational
arithmetic (fractions.Fraction), stress-tests every inequality of it on random and adversarial
rational data, runs an exact Sturm sweep, and certifies an n = 3 witness with exactly three
positive steady states. Standard library only. Last line: {"interval": ["3", "3"]}.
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


def rand_instance(rng, nmax=6, emax=6, mixed=True):
    while True:
        n = rng.randint(1, nmax)
        a = [rng.randint(0, emax) for _ in range(n)]
        b = [rng.randint(0, emax) for _ in range(n)]
        if any(a[i] == b[i] for i in range(n)):
            continue
        d = [b[i] - a[i] for i in range(n)]
        if mixed and (all(x > 0 for x in d) or all(x < 0 for x in d)):
            continue
        als = [F(d[i]) / F(rng.randint(1, 40), rng.randint(1, 40)) for i in range(n)]
        return n, a, b, d, als

# ---------- Step 1: reduction identity u*H' = L2*Z - eps ----------
def check_reduction(rng, trials=300):
    for _ in range(trials):
        n, a, b, d, als = rand_instance(rng, 6, 6, mixed=False)
        L2 = F(rng.randint(1, 50), rng.randint(1, 50))
        lo, hi = interval_I(als)
        lo = lo if lo is not None else F(-1000)
        hi = hi if hi is not None else F(1000)
        for _k in range(3):
            R = lo + (hi - lo) * F(rng.randint(1, 999), 1000)
            y = [1 + al * R for al in als]
            assert all(t > 0 for t in y)
            Yd = F(1); Ya = F(1)
            for i in range(n):
                Yd *= y[i] ** d[i]; Ya *= y[i] ** a[i]
            Hp = L2 * Yd * sum(d[i] * als[i] / y[i] for i in range(n)) \
                + (1 / Ya) * (1 - R * sum(a[i] * als[i] / y[i] for i in range(n)))
            Z = F(0)
            for j in range(n):
                G = F(1)
                for i in range(n):
                    G *= y[i] ** (b[i] - (1 if i == j else 0))
                Z += d[j] * als[j] * G
                assert d[j] * als[j] > 0
            eps = sum(a[i] * (1 - 1 / y[i]) for i in range(n)) - 1
            assert Ya * Hp == L2 * Z - eps, "reduction identity failed"
            assert -eps == 1 - sum(a) + sum(F(a[i]) / y[i] for i in range(n))
    log("step 1: u*H' = L2*Z - eps verified exactly (%d random instances, 3 points each)" % trials)

def moments(wts, vs, k):
    return sum(w * v ** k for w, v in zip(wts, vs))

def Delta_of(a, c, v):
    t1, t2, t3 = (moments(a, v, k) for k in (1, 2, 3))
    k1, k2 = moments(c, v, 1), moments(c, v, 2)
    eps = t1 - 1; sig = t1 - t2; w = t2 - t3
    return (eps * k1 - sig) ** 2 + sig ** 2 + 2 * eps * w - eps * eps * k2, eps

# ---------- Step 2: identity (*)  R^2 (G/eps)'' = (G/eps^3) Delta, via plain calculus ----------
def check_identity_star(rng, trials=300):
    pts = 0
    for _ in range(trials):
        n, a, b, d, als = rand_instance(rng, 6, 6, mixed=False)
        lo, hi = interval_I(als)
        lo = lo if lo is not None else F(-1000)
        hi = hi if hi is not None else F(1000)
        for _k in range(4):
            R = lo + (hi - lo) * F(rng.randint(1, 9999), 10000)
            if R == 0:
                continue
            y = [1 + al * R for al in als]
            v = [1 - 1 / t for t in y]
            eps = sum(a[i] * v[i] for i in range(n)) - 1
            if eps == 0:
                continue
            e1 = sum(a[i] * als[i] / y[i] ** 2 for i in range(n))          # eps'
            e2 = sum(-2 * a[i] * als[i] ** 2 / y[i] ** 3 for i in range(n))  # eps''
            for j in range(n):
                c = [b[i] - (1 if i == j else 0) for i in range(n)]
                G = F(1)
                for i in range(n):
                    G *= y[i] ** c[i]
                s1 = sum(c[i] * als[i] / y[i] for i in range(n))
                s2 = sum(c[i] * als[i] ** 2 / y[i] ** 2 for i in range(n))
                G1 = G * s1
                G2 = G * (s1 * s1 - s2)
                Fpp = G2 / eps - 2 * G1 * e1 / eps ** 2 + G * (2 * e1 ** 2 / eps ** 3 - e2 / eps ** 2)
                D, _ = Delta_of(a, c, v)
                assert R * R * Fpp == G * D / eps ** 3, "identity (*) failed"
                pts += 1
    log("step 2: identity (*) verified exactly at %d (instance, j, R) points, eps of both signs" % pts)

# ---------- Step 3: Delta = (X + eps D1)^2 + Y - eps^2 D2, bounds on D1, D2, minimisation of f ----------
def lemma_quantities(a, v):
    t1, t2, t3 = (moments(a, v, k) for k in (1, 2, 3))
    eps = t1 - 1; sig = t1 - t2; w = t2 - t3
    X = eps * eps + t2 - 1
    Y = sig * sig + 2 * eps * w - eps * eps * t2
    if X >= 0:
        return 1, X * X + Y, eps, X, Y
    if 2 * X > -eps:
        return 2, X * X + 2 * eps * X + Y, eps, X, Y
    return 3, Y + eps * X - eps * eps / 4, eps, X, Y

def rand_v(rng, positive):
    t = rng.random()
    if positive:
        if t < 0.3:
            return 1 - F(1, rng.randint(2, 10 ** 6))
        if t < 0.5:
            return F(1, rng.randint(2, 10 ** 6))
        return F(rng.randint(1, 9999), 10000)
    if t < 0.3:
        return -F(1, rng.randint(1, 10 ** 6))
    if t < 0.5:
        return -F(rng.randint(1, 10 ** 4), rng.randint(1, 10))
    return -F(rng.randint(1, 9999), 10000)

def check_step5(rng, trials=4000):
    used = 0
    while used < trials:
        n = rng.randint(1, 6)
        pos = [rng.random() < 0.6 for _ in range(n)]
        v = [rand_v(rng, p) for p in pos]
        a = [rng.randint(0, 12) for _ in range(n)]
        delta = [rng.randint(0, 6) if p else -rng.randint(1, 6) for p in pos]
        c = [a[i] + delta[i] for i in range(n)]
        D, eps = Delta_of(a, c, v)
        if eps <= 0:
            continue
        used += 1
        case, val, eps, X, Y = lemma_quantities(a, v)
        D1 = moments(delta, v, 1); D2 = moments(delta, v, 2)
        assert D == (X + eps * D1) ** 2 + Y - eps * eps * D2
        assert D1 >= 0 and D2 <= D1 and D2 <= D1 * D1
        f = lambda t: (X + eps * t) ** 2 - eps * eps * min(t, t * t) + Y
        assert D >= f(D1) >= val
        for k in range(0, 41):                   # closed-form minimum vs an exact grid of D in [0, 10]
            assert f(F(k, 4)) >= val
        assert val >= 0 and D >= 0
    log("step 3: decomposition of Delta, D1 >= 0, D2 <= min(D1, D1^2), min f, Delta >= 0 on %d admissible configurations" % trials)

# ---------- Step 4: Lemma M ----------
def Phi_bound(q):
    k = q.numerator // q.denominator
    return k, q - k

def check_lemma_M(rng, trials=6000):
    # (a) the expansions (i)-(iii) in u = 1 - tau2 as identities (sigma = eps + u, X = eps^2 - u)
    for _ in range(300):
        eps = F(rng.randint(-50, 50), rng.randint(1, 50)); u = F(rng.randint(-50, 50), rng.randint(1, 50))
        w = F(rng.randint(-50, 50), rng.randint(1, 50))
        t2 = 1 - u; sig = eps + u; X = eps * eps + t2 - 1
        Y = sig * sig + 2 * eps * w - eps * eps * t2
        assert X * X + Y == 2 * u * u + 2 * eps * u - eps * eps * u + eps ** 4 + 2 * eps * w
        assert X * X + 2 * eps * X + Y == 2 * u * u - eps * eps * u + eps ** 4 + 2 * eps ** 3 + 2 * eps * w
        assert Y + eps * X - eps * eps / 4 == u * u + eps * u + eps * eps * u + eps ** 3 - eps * eps / 4 + 2 * eps * w
        p = -u
        assert X * X + Y == 2 * p * p - 2 * eps * p + eps * eps * p + eps ** 4 + 2 * eps * w
    # (b) random and adversarial integer-weight configurations
    counts = [0, 0, 0, 0]
    done = 0
    while done < trials:
        mode = rng.random()
        if mode < 0.5:
            n = rng.randint(1, 7)
            pos = [rng.random() < 0.7 for _ in range(n)]
            v = [rand_v(rng, p) for p in pos]
            a = [rng.randint(0, 30) for _ in range(n)]
        else:   # extremal family: k atoms near 1, one atom r, dust, a negative point
            k = rng.randint(1, 3)
            dlt = F(1, rng.randint(2, 10 ** 6))
            v = [1 - dlt, F(rng.randint(1, 999), 1000), F(1, rng.randint(10 ** 3, 10 ** 6)), -F(rng.randint(1, 1000), 1000)]
            a = [k, rng.randint(0, 1), rng.randint(0, 2000), rng.randint(0, 2)]
        t1 = moments(a, v, 1)
        if t1 <= 1:
            continue
        done += 1
        t2, t3 = moments(a, v, 2), moments(a, v, 3)
        # integrality bound tau3 <= floor(tau2) + frac(tau2)^(3/2), i.e. (tau3 - fl)^2 <= fr^3 when tau3 > fl
        fl, fr = Phi_bound(t2)
        assert t3 <= fl or (t3 - fl) ** 2 <= fr ** 3
        case, val, eps, X, Y = lemma_quantities(a, v)
        assert val >= 0, ("Lemma M fails", a, v)
        counts[case] += 1
    # (c) integrality is needed: real weights violate (i)
    a = [F(11275, 10000), F(1000)]; v = [F(999999, 10 ** 6), F(1725, 10 ** 7)]
    case, val, eps, X, Y = lemma_quantities(a, v)
    assert case == 1 and val < 0
    log("step 4: Lemma M expansions exact; integrality bound and (i)-(iii) hold on %d configurations "
        "(case counts %s); real-weight example gives (i) = %.4g < 0" % (trials, counts[1:], float(val)))

# ---------- Step 5: end to end ----------
def check_end_to_end(rng, trials=400, sweep=600):
    pts = 0
    for _ in range(trials):
        n, a, b, d, als = rand_instance(rng, 6, 8)
        lo, hi = interval_I(als)
        hi = hi if hi is not None else F(10 ** 4)
        for _k in range(6):
            R = hi * F(rng.randint(1, 9999), 10000) * (F(1, 10 ** rng.randint(0, 3)) if _k % 2 else 1)
            y = [1 + al * R for al in als]
            v = [1 - 1 / t for t in y]
            for j in range(n):
                c = [b[i] - (1 if i == j else 0) for i in range(n)]
                D, eps = Delta_of(a, c, v)
                if eps > 0:
                    assert D >= 0, ("Delta < 0", a, b, R, j)
                    pts += 1
    worst = 0; done = 0; hist = {}
    while done < sweep:
        n, a, b, d, als = rand_instance(rng, 4, 3)
        if n < 2:
            continue
        als = [F(d[i]) / F(rng.randint(1, 60), rng.randint(1, 60)) for i in range(n)]
        lo, hi = interval_I(als)
        A = mono(als, a); B = mono(als, b)
        L2 = F(rng.randint(1, 1000), 1) / F(10) ** rng.randint(-3, 9)
        R0 = hi * F(rng.randint(1, 999), 1000)          # choose L1 = H(R0) so the level set is hit
        y0 = [1 + al * R0 for al in als]
        Hd = F(1); Ha = F(1)
        for i in range(n):
            Hd *= y0[i] ** d[i]; Ha *= y0[i] ** a[i]
        L1 = L2 * Hd + R0 / Ha
        p = trim(padd(padd(pscale(A, L1), pscale(B, -L2)), [F(0), F(-1)]))
        if peval(p, lo) == 0 or peval(p, hi) == 0:
            continue
        cnt = roots_in(p, lo, hi)
        assert cnt <= 3, ("COUNTEREXAMPLE", a, b)
        worst = max(worst, cnt); hist[cnt] = hist.get(cnt, 0) + 1; done += 1
    log("step 5: Delta >= 0 at %d sampled points of J (random mixed networks, n <= 6, entries <= 8); "
        "exact Sturm sweep of %d random mixed instances: root-count histogram %s" % (pts, sweep, dict(sorted(hist.items()))))
# ---------- Step 6: n = 3 mixed-sign witness with exactly three positive steady states ----------
def witness():
    a = [0, 0, 3]; b = [1, 2, 2]
    d = [b[i] - a[i] for i in range(3)]                  # (1, 2, -1): mixed sign
    assert all(a[i] == 0 for i in range(3) if d[i] > 0)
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
    log("step 6: witness a=%s b=%s l1=%s l2=%s c=(1,1,1) kappa=%s has exactly 3 positive steady states (exact Sturm)"
        % (a, b, l1, l2, [str(k) for k in kap]))

if __name__ == "__main__":
    rng = random.Random(20261212)
    check_reduction(rng)
    check_identity_star(rng)
    check_step5(rng)
    check_lemma_M(rng)
    check_end_to_end(rng)
    witness()
    print("Theorem (Feliu-Helmer Conjecture 4.1): for every n and all integer a, b with a_i != b_i, network (30) "
          "has at most 3 positive steady states for all positive rates; 3 is attained (n = 3 witness).")
    print(json.dumps({"interval": ["3", "3"]}))
