"""Certified upper bound beta <= QN/QD for the random-RNA maximum base-pair constant (see README.md).

First-moment bound over one canonical maximum structure per string. Canonical = maximum number of pairs, then
minimum sum of all endpoint indices sum(i + j), then maximum total span sum(j - i). Such a structure obeys the local
rules S, OP, WL, XC, XL, EX, SL below (each violation gives a valid structure that is better in that order).
A loop automaton turns sum over (string, rule-abiding structure) of u^|M| * R(x) * z^n / 4^n into the least fixed
point of a positive polynomial system; R(x) = product of dinucleotide tilt weights rho(x_{i-1}, x_i).
An integer vector Y with F(Y) <= Y (checked in exact integer arithmetic) bounds it, so
E[R(X_n) u^N(X_n)] <= Y_ext z^-n; with mean log rho >= 0 (exact check) and u^QN z^QD > 1 (exact) this gives
beta <= QN/QD. Floating point only chooses Y.
"""
import json
import random
import sys
import time
from fractions import Fraction
import numpy as np

A, C, G, U_ = range(4)
PAIRS = [(A, U_), (U_, A), (G, C), (C, G), (G, U_), (U_, G)]
COMP = [[(a, b) in PAIRS for b in range(4)] for a in range(4)]
PT = [sum(1 << x for x in range(4) if COMP[x][y]) for y in range(4)]
EXF = [sum(1 << c2 for c2, (a2, b2) in enumerate(PAIRS) if COMP[a1][b2] and COMP[b1][a2]) for (a1, b1) in PAIRS]
EXT, NONE = 6, 4

# ---------------- certified parameters ----------------
UU = 100                         # u in E[u^N]
RD = 1000                         # tilt weights rho(p, x) = RN[p][x] / RD; row 4 = first letter of the string
RN = [[1872, 1568, 582, 584],
       [1631, 1881, 578, 624],
       [1766, 1656, 581, 607],
       [1629, 1644, 565, 581],
       [1722, 1683, 576, 599]]
ZN, ZD = 15359, 100000               # certified z = ZN / ZD
ZF = 0.1536                         # z' > z where the floating-point fixed point is computed
QN, QD = 20341, 50000               # claimed beta <= QN / QD
SCB = 48                          # Y = y / 2^SCB
# ------------------------------------------------------


def build():
    """Loop automaton; see README. State (tau, X1, X2, X3, win, cnt, PF, prev, EXA, EXP, sig, phi)."""
    idx, st, tx, tc, term = {}, [], [], [], []

    def get(s):
        if s not in idx:
            idx[s] = len(st)
            st.append(s)
        return idx[s]
    get((EXT, 0, 0, 0, (), 0, 0, NONE, 0, 0, NONE, 0))
    i = 0
    while i < len(st):
        tau, X1, X2, X3, win, cnt, PF, pv, EXA, EXP, sig, phi = st[i]
        pa = PAIRS[tau][0] if tau < 6 else None
        if tau == EXT:
            term.append((i, 0))
        elif cnt >= 3:                                   # inner loop holds >= 3 positions
            cls = 1 if (phi or (sig != NONE and win and COMP[sig][win[-1]])) else 0
            term.append((i, cls))
        for x in range(4):                               # unpaired base with letter x
            forb = PF | (X1 if cnt == 0 else X2 if cnt == 1 else X3)       # S, XL
            if tau < 6 and cnt >= 3:
                forb |= PT[pa]                                              # OP
            if forb >> x & 1:
                continue
            w2, PF2 = win + (x,), PF
            if len(w2) > 3:
                PF2 |= PT[w2[0]]
                w2 = w2[1:]
            c2 = min(cnt + 1, 3)
            n1, n2 = (X1, X2) if c2 < 2 else (0, 0)
            ea, ep = EXA, EXP
            if len(w2) == 3 and ep:                      # 3 unpaired bases since the last child: EX now active
                ea, ep = ea | ep, 0
            tx.append((i, get((tau, n1, n2, X3, w2, c2, PF2, x, ea, ep, sig, 0)), x))
        allm = PF
        for y in win:
            allm |= PT[y]

        def km(dmin):                                    # partners of loop letters at distance >= dmin
            m = PF
            for d in range(dmin, len(win) + 1):
                m |= PT[win[-d]]
            return m
        cX = (km(3), km(2), km(1))
        for ci, (a, b) in enumerate(PAIRS):              # child pair (a, b)
            if allm >> b & 1 or PF >> a & 1 or EXA >> ci & 1:           # WL, XC, EX
                continue
            if win:
                csig, mode = win[-1], 0                  # unpaired base right before: slide level 0
            elif cnt == 0 and sig != NONE and COMP[sig][b]:
                csig, mode = pa, 1                       # first item of a slide-able loop: stacked level
            else:
                csig, mode = NONE, 2
            s0 = get((ci, cX[0], cX[1], cX[2], (), 0, 0, a, 0, 0, csig, 0))
            for scls in ((0, 1) if csig != NONE else (0,)):
                if mode == 0 and scls == 1:              # SL
                    continue
                nphi = 1 if (mode == 1 and scls == 1) else 0
                t = get((tau, 0, 0, X3, (), 3, allm, b, EXA | EXP, EXF[ci], sig, nphi))
                tc.append((i, t, ci, s0, scls, pv, a))
        i += 1
    return st, tx, tc, term


# ---------------- direct (independent) rule check on a string and a structure ----------------
def loops_of(n, pairs):
    """items[lid] = ordered list of ('u', k) / ('c', (c, d)); lid None = exterior, else the closing pair."""
    partner = {}
    for i, j in pairs:
        partner[i], partner[j] = j, i
    items = {}

    def walk(i, j, lid):
        items[lid] = []
        k = i
        while k <= j:
            if k in partner and partner[k] > k:
                items[lid].append(('c', (k, partner[k])))
                walk(k + 1, partner[k] - 1, (k, partner[k]))
                k = partner[k] + 1
            else:
                items[lid].append(('u', k))
                k += 1
    walk(0, n - 1, None)
    return items, partner


def rules_ok(x, pairs):
    n = len(x)
    items, partner = loops_of(n, pairs)
    for lid, its in items.items():
        un = [k for t, k in its if t == 'u']
        ch = [p for t, p in its if t == 'c']
        for k in un:                                                     # S
            for l in un:
                if l - k >= 4 and COMP[x[k]][x[l]]:
                    return False
        if lid is not None:                                              # OP
            p = lid[0]
            if any(k - p >= 4 and COMP[x[p]][x[k]] for k in un):
                return False
        for (c, d) in ch:
            inner = [k for t, k in items[(c, d)] if t == 'u']
            for u in un:
                if u < c:
                    if COMP[x[u]][x[d]]:                                 # WL
                        return False
                    if c - u >= 4 and COMP[x[u]][x[c]]:                  # XC
                        return False
                    if any(k - u >= 4 and COMP[x[u]][x[k]] for k in inner):   # XL
                        return False
        for (a1, b1) in ch:                                              # EX
            for (a2, b2) in ch:
                if a2 - b1 >= 4 and COMP[x[a1]][x[b2]] and COMP[x[b1]][x[a2]]:
                    return False
        for (c, d) in ch:                                                # SL (h >= 1)
            if c - 1 < 0 or (c - 1) in partner:
                continue
            t = 0
            while COMP[x[c - 1 + t]][x[d - 1 - t]]:
                q = d - 1 - t
                if q not in partner:
                    return False
                if partner[q] == c + t + 1:
                    t += 1
                    continue
                break
    return True


def canonical(x):
    """Max pairs, then min sum(i+j), then max sum(j-i): exact interval DP."""
    n = len(x)
    memo = {}

    def f(i, j):
        if j - i < 4:
            return (0, 0, 0, ())
        if (i, j) in memo:
            return memo[(i, j)]
        r = f(i + 1, j)
        for k in range(i + 4, j + 1):
            if COMP[x[i]][x[k]]:
                a = f(i + 1, k - 1)
                b = f(k + 1, j) if k + 1 <= j else (0, 0, 0, ())
                v = (1 + a[0] + b[0], a[1] + b[1] - (i + k), a[2] + b[2] + (k - i), ((i, k),) + a[3] + b[3])
                if v[:3] > r[:3]:
                    r = v
        memo[(i, j)] = r
        return r
    return f(0, n - 1)[3]


def all_structures(n):
    memo = {}

    def rec(i, j):
        if (i, j) in memo:
            return memo[(i, j)]
        out = [()]
        if j - i >= 4:
            out = list(rec(i + 1, j))
            for k in range(i + 4, j + 1):
                for s1 in rec(i + 1, k - 1):
                    for s2 in rec(k + 1, j):
                        out.append(((i, k),) + s1 + s2)
        memo[(i, j)] = out
        return out
    return rec(0, n - 1)


# ---------------- self-tests ----------------
def make_parser(st, tx, tc, term):
    T = dict((s, k) for s, k in term)
    X = dict(((s, x), t) for s, t, x in tx)
    CS, CE = {}, {}
    for s, t, ci, s0, scls, pv, a in tc:
        CS[(s, ci)] = s0
        CE[(s, ci, scls)] = t

    def run(x, pairs):
        items, _ = loops_of(len(x), pairs)

        def loop(s, lid):
            for t, v in items[lid]:
                if t == 'u':
                    s = X.get((s, x[v]))
                else:
                    c, d = v
                    ci = PAIRS.index((x[c], x[d]))
                    if (s, ci) not in CS:
                        return None
                    k = loop(CS[(s, ci)], v)
                    if k is None:
                        return None
                    s = CE.get((s, ci, k))
                if s is None:
                    return None
            return T.get(s)
        return loop(0, None) is not None
    return run


def self_test(st, tx, tc, term):
    rng = random.Random(2026)
    # 1. the canonical structure obeys every rule (the lemma), random strings
    for _ in range(400):
        n = rng.randrange(5, 41)
        x = [rng.randrange(4) for _ in range(n)]
        assert rules_ok(x, canonical(x)), x
    # 2. the automaton accepts (x, M) iff the direct rule check passes, random pairs with long strings
    run = make_parser(st, tx, tc, term)
    agree = acc = 0
    for it in range(3000):
        n = rng.randrange(5, 46)
        x = [rng.randrange(4) for _ in range(n)]
        if it % 3 == 0:
            M = canonical(x)
        else:     # random structure, letters of its pairs redrawn compatible
            M = []
            def gen(i, j):
                k = i
                while k <= j:
                    if j - k >= 4 and rng.random() < 0.35:
                        l = rng.randrange(k + 4, j + 1)
                        M.append((k, l))
                        gen(k + 1, l - 1)
                        k = l + 1
                    else:
                        k += 1
            gen(0, n - 1)
            for i, j in M:
                x[i], x[j] = PAIRS[rng.randrange(6)]
            M = tuple(M)
        r1, r2 = run(x, M), rules_ok(x, M)
        assert r1 == r2, (x, M, r1, r2)
        acc += r1
    assert acc > 1000
    # 3. exact series of the automaton = brute force over all strings and structures, n <= 7 (u = 3, tilt RN)
    u, nmax = 3, 7
    rho = [[Fraction(RN[p][q], RD) for q in range(4)] for p in range(5)]
    isT = dict(term)
    txs, tcs = {}, {}
    for s, t, x in tx:
        txs.setdefault(s, []).append((t, rho[st[s][7]][x] / 4))
    for s, t, ci, s0, scls, pv, a in tc:
        tcs.setdefault(s, []).append((t, s0, scls, Fraction(u, 16) * rho[pv][a]))
    memo = {}

    def L(m, s, k):        # series coefficient: completions of the loop from s with m positions, class k
        key = (m, s, k)
        if key in memo:
            return memo[key]
        if m == 0:
            v = Fraction(0)
            if isT.get(s) == k:
                tau, pvs = st[s][0], st[s][7]
                v = Fraction(1) if tau == EXT else rho[pvs][PAIRS[tau][1]]
        else:
            v = Fraction(0)
            for t, w in txs.get(s, []):
                v += w * L(m - 1, t, k)
            for t, s0, scls, w in tcs.get(s, []):
                for c in range(5, m + 1):
                    li = L(c - 2, s0, scls)
                    if li:
                        v += w * li * L(m - c, t, k)
        memo[key] = v
        return v
    for n in range(nmax + 1):
        S = all_structures(n)
        tot = Fraction(0)
        for code in range(4 ** n):
            x = [(code >> (2 * p)) & 3 for p in range(n)]
            wx = Fraction(1, 4 ** n)
            for p in range(n):
                wx *= rho[x[p - 1] if p else 4][x[p]]
            for M in S:
                if all(COMP[x[i]][x[j]] for i, j in M) and rules_ok(x, M):
                    tot += wx * u ** len(M)
        assert tot == L(n, 0, 0), (n, tot, L(n, 0, 0))
    return acc


def main():
    t0 = time.time()
    st, tx, tc, term = build()
    NS = len(st)
    print("automaton states", NS, "letter moves", len(tx), "child moves", len(tc), file=sys.stderr)
    acc = self_test(st, tx, tc, term)
    print("self-tests passed (%d accepted random pairs), %.1fs" % (acc, time.time() - t0), file=sys.stderr)

    # exact side conditions
    assert all(RN[p][q] > 0 for p in range(5) for q in range(4))
    prod = 1
    for p in range(4):
        for q in range(4):
            prod *= RN[p][q]
    assert prod >= RD ** 16, "mean log tilt must be >= 0"
    assert UU ** QN * ZN ** QD > ZD ** QD, "u^q z > 1"
    assert Fraction(ZN, ZD) < ZF

    # floating-point fixed point at ZF (only chooses Y)
    txa, tca, terma = np.array(tx), np.array(tc), np.array(term)
    prev = np.array([s[7] for s in st])
    tau = np.array([s[0] for s in st])
    R = np.array(RN, float) / RD
    wx = ZF / 4 * R[prev[txa[:, 0]], txa[:, 2]]
    wc = UU * ZF * ZF / 16 * R[tca[:, 5], tca[:, 6]]
    pbv = np.array([PAIRS[t][1] if t < 6 else 0 for t in range(7)])
    T = np.zeros((NS, 2))
    T[terma[:, 0], terma[:, 1]] = np.where(tau[terma[:, 0]] == EXT, 1.0, R[prev[terma[:, 0]], pbv[tau[terma[:, 0]]]])
    Lf = np.zeros((NS, 2))
    xs, xt = txa[:, 0], txa[:, 1]
    cs, ct, c0, cc = tca[:, 0], tca[:, 1], tca[:, 3], tca[:, 4]
    for it in range(200000):
        coef = wc * Lf[c0, cc]
        Ln = T.copy()
        for k in range(2):
            Ln[:, k] += np.bincount(xs, weights=wx * Lf[xt, k], minlength=NS)
            Ln[:, k] += np.bincount(cs, weights=coef * Lf[ct, k], minlength=NS)
        assert np.isfinite(Ln).all() and Ln.max() < 1e12, "no fixed point at ZF"
        d = np.abs(Ln - Lf).max()
        Lf = Ln
        if d < 1e-15 * Lf.max():
            break
    print("float fixed point: %d iterations, Y_ext = %.6g, %.1fs" % (it, Lf[0, 0], time.time() - t0), file=sys.stderr)

    # integer Y, exact check F(Y) <= Y at z = ZN/ZD
    SC = 1 << SCB
    y = [[int(np.ceil(Lf[s, k] * (1 + 1e-9) * SC)) if Lf[s, k] > 0 else 0 for k in range(2)] for s in range(NS)]
    M16 = 16 * ZD * ZD
    lhs = [[0, 0] for _ in range(NS)]
    for s, k in term:
        tau_s = st[s][0]
        lhs[s][k] += (RD if tau_s == EXT else RN[st[s][7]][PAIRS[tau_s][1]]) * M16 * SC * SC
    fx = ZN * 4 * ZD * SC
    for s, t, x in tx:
        w = fx * RN[st[s][7]][x]
        ys, yt = lhs[s], y[t]
        ys[0] += w * yt[0]
        ys[1] += w * yt[1]
    fc = UU * ZN * ZN
    for s, t, ci, s0, scls, pv, a in tc:
        w = fc * RN[pv][a] * y[s0][scls]
        ys, yt = lhs[s], y[t]
        ys[0] += w * yt[0]
        ys[1] += w * yt[1]
    rf = M16 * RD * SC
    bad = sum(1 for s in range(NS) for k in range(2) if lhs[s][k] > rf * y[s][k])
    assert bad == 0, "F(Y) <= Y fails at %d entries" % bad
    print("exact check F(Y) <= Y passed on all %d x 2 entries, %.1fs" % (NS, time.time() - t0), file=sys.stderr)
    print(json.dumps({"interval": ["0", "%d/%d" % (QN, QD)]}))


if __name__ == "__main__":
    main()
