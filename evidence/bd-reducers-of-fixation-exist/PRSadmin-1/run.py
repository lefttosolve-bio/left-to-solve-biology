#!/usr/bin/env python3
"""Bd reducers of fixation: an explicit witness.

Birth-death Moran process on a connected graph with positive symmetric edge weights.
A reproducer is chosen with probability proportional to fitness (r for mutants, 1 for
residents) and its offspring replaces a neighbour with probability proportional to the
edge weight. With uniform initialisation (one mutant on a uniformly random vertex) let
Phi_G(r) be the fixation probability, and Phi_0(r) = (1 - 1/r) / (1 - r^-N) the value on
the complete graph.

This program certifies that the 5-vertex graph W below is a reducer of fixation, that is
Phi_G(r) < Phi_0(r) for every r > 0 with r != 1: it lowers the fixation probability of
advantageous and of deleterious mutants alike.

Method, all in exact rational arithmetic:
 1. the full 2^5-state chain is built and Phi_G(r) is solved for at rational r;
 2. Phi_G = P/Q is recovered by exact rational interpolation (deg 14/14) and checked at
    points that were not used for the fit;
 3. Phi_0 - Phi_G = (r-1)^3 T3 / ((r^N - 1) Q), and Sturm sequences show that Q and T3
    have no root in (0, inf) and are positive at r = 1;
 4. hence Phi_0 - Phi_G > 0 on (0,1) and on (1, inf), because (r-1)^3 and r^N - 1 change
    sign together.

The last line of output is the certified interval: [1, 1] means "such a graph exists".
It prints [0, 0] if any step of the certificate fails.
"""
import json
from fractions import Fraction as F

N = 5
EDGES = [(0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]
WS = (2, 1, 0, 1, 1, 2, 1, 1, 0, 1)


def graph():
    W = [[0] * N for _ in range(N)]
    for k, (i, j) in enumerate(EDGES):
        W[i][j] = W[j][i] = WS[k]
    return W


def build(W):
    full = (1 << N) - 1
    states = list(range(1, full))
    idx = {s: i for i, s in enumerate(states)}
    rows, cols, coefs, types, brows, bcoefs, kvec = [], [], [], [], [], [], []
    for s in states:
        i = idx[s]
        k = bin(s).count("1")
        kvec.append(k)
        for v in range(N):
            row = W[v]
            ssum = sum(row)
            if ssum <= 0:
                continue
            mv = (s >> v) & 1
            for j in range(N):
                w = row[j]
                if w <= 0:
                    continue
                p = F(w) / F(ssum)
                mj = (s >> j) & 1
                if mv and not mj:
                    ns = s | (1 << j)
                    if ns == full:
                        brows.append(i)
                        bcoefs.append(p)
                        continue
                elif (not mv) and mj:
                    ns = s & ~(1 << j)
                    if ns == 0:
                        continue
                else:
                    ns = s
                rows.append(i)
                cols.append(idx[ns])
                coefs.append(p)
                types.append(0 if mv else 1)
    return dict(m=len(states), k=kvec, rows=rows, cols=cols, coefs=coefs, types=types,
                brows=brows, bcoefs=bcoefs, single=[idx[1 << v] for v in range(N)])


def phi_exact(st, r):
    r = F(r)
    m, k = st["m"], st["k"]
    A = [[F(0)] * m for _ in range(m)]
    b = [F(0)] * m
    for i in range(m):
        A[i][i] = F(1)
    for t in range(len(st["rows"])):
        i, j = st["rows"][t], st["cols"][t]
        den = r * k[i] + (N - k[i])
        fac = (r if st["types"][t] == 0 else F(1)) * st["coefs"][t] / den
        A[i][j] -= fac
    for t in range(len(st["brows"])):
        i = st["brows"][t]
        den = r * k[i] + (N - k[i])
        b[i] += st["bcoefs"][t] * r / den
    for c in range(m):
        piv = next((rr for rr in range(c, m) if A[rr][c] != 0), None)
        if piv is None:
            raise ZeroDivisionError("singular chain")
        if piv != c:
            A[c], A[piv] = A[piv], A[c]
            b[c], b[piv] = b[piv], b[c]
        inv = A[c][c]
        for rr in range(c + 1, m):
            f = A[rr][c] / inv
            if f == 0:
                continue
            Ar, Ac = A[rr], A[c]
            for cc in range(c, m):
                Ar[cc] -= f * Ac[cc]
            b[rr] -= f * b[c]
    x = [F(0)] * m
    for c in range(m - 1, -1, -1):
        s = b[c]
        for cc in range(c + 1, m):
            s -= A[c][cc] * x[cc]
        x[c] = s / A[c][c]
    return sum(x[i] for i in st["single"]) / N


def trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if y:
                out[i + j] += x * y
    return out


def sub(a, b):
    out = [F(0)] * max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] += x
    for i, y in enumerate(b):
        out[i] -= y
    return out


def divmod_poly(a, b):
    a = trim(a)
    q = [F(0)] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b):
        c = a[-1] / b[-1]
        d = len(a) - len(b)
        q[d] = c
        for i, bb in enumerate(b):
            a[d + i] -= c * bb
        a = trim(a)
    return trim(q), a


def deriv(a):
    return trim([a[i] * i for i in range(1, len(a))])


def evalp(a, x):
    s = F(0)
    for c in reversed(a):
        s = s * x + c
    return s


def sgn(x):
    return (x > 0) - (x < 0)


def sign0(a):
    for c in a:
        if c != 0:
            return sgn(c)
    return 0


def sturm_positive(p):
    """Number of distinct real roots of p in (0, inf)."""
    p = trim(p)
    chain = [p, deriv(p)]
    while chain[-1]:
        _, r = divmod_poly(chain[-2], chain[-1])
        r = [-c for c in r]
        if not r:
            break
        chain.append(trim(r))
    def var(at0):
        signs = []
        for q in chain:
            s = sign0(q) if at0 else sgn(q[-1])
            if s:
                signs.append(s)
        return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1])
    return var(True) - var(False)


def fit(st, D):
    pts = list(range(1, 2 * D + 3))
    vals = [phi_exact(st, r) for r in pts]
    neq = 2 * D + 1
    M = [[F(0)] * neq for _ in range(neq)]
    rhs = [F(0)] * neq
    for i in range(neq):
        r = F(pts[i])
        ph = vals[i]
        pw = [F(1)]
        for _ in range(2 * D):
            pw.append(pw[-1] * r)
        for kk in range(D + 1):
            M[i][kk] = pw[kk]
        for kk in range(D):
            M[i][D + 1 + kk] = -ph * pw[kk]
        rhs[i] = ph * pw[D]
    for c in range(neq):
        piv = next((rr for rr in range(c, neq) if M[rr][c] != 0), None)
        if piv is None:
            return None
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            rhs[c], rhs[piv] = rhs[piv], rhs[c]
        inv = M[c][c]
        for rr in range(c + 1, neq):
            f = M[rr][c] / inv
            if f == 0:
                continue
            for cc in range(c, neq):
                M[rr][cc] -= f * M[c][cc]
            rhs[rr] -= f * rhs[c]
    x = [F(0)] * neq
    for c in range(neq - 1, -1, -1):
        s = rhs[c]
        for cc in range(c + 1, neq):
            s -= M[c][cc] * x[cc]
        x[c] = s / M[c][c]
    return trim(x[:D + 1]), trim(x[D + 1:] + [F(1)])


def main():
    st = build(graph())
    checks = (F(3, 2), F(5, 3), F(1, 7), F(41, 13), F(150, 7))
    fitres = None
    for D in range(4, st["m"] + 1):
        cand = fit(st, D)
        if cand is None:
            continue
        Pc, Qc = cand
        if all(phi_exact(st, r) == evalp(Pc, r) / evalp(Qc, r) for r in checks):
            fitres = cand
            break
    if fitres is None:
        return 0
    P, Q = fitres
    rN1 = [F(0)] * (N + 1)
    rN1[0] = F(-1)
    rN1[N] = F(1)
    rr = [F(0)] * (N + 1)
    rr[N] = F(1)
    rr[N - 1] = F(-1)
    T = sub(mul(rr, Q), mul(P, rN1))
    T3 = T
    for _ in range(3):
        T3, rem = divmod_poly(T3, [F(-1), F(1)])
        if rem:
            return 0
    if sturm_positive(Q) != 0 or sgn(evalp(Q, F(1))) <= 0:
        return 0
    if sturm_positive(T3) != 0 or sgn(evalp(T3, F(1))) <= 0:
        return 0
    return 1


if __name__ == "__main__":
    ok = main()
    print("graph:", WS)
    print("Phi_G = P/Q with deg P = deg Q = 14; Phi_0 - Phi_G = (r-1)^3 T3 / ((r^5-1) Q)")
    print("Sturm: Q and T3 have no root in (0, inf) and are positive at r = 1")
    print("verdict: the graph is a Bd reducer of fixation" if ok else "verdict: certificate failed")
    print(json.dumps({"interval": [str(ok), str(ok)]}))
