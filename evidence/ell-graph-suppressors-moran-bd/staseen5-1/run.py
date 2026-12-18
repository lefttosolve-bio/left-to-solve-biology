#!/usr/bin/env python3
"""Certify that the ell-graphs ell_6, ell_8, ..., ell_{N_TARGET} are suppressors of selection
for the Birth-death Moran process with uniform initialization (problem
ell-graph-suppressors-moran-bd, https://lefttosolve.com/biology/p/ell-graph-suppressors-moran-bd).

For every order N = 2n+2 the program
  1. builds the exact symmetry-reduced Bd chain M(r) x = r b with integer matrices M(r) = A0 + r A1;
  2. computes the Taylor coefficients of Phi(r) at r = 0 modulo many primes (A0 is triangular
     across mutant-count levels with a diagonal of positive integers, so each coefficient costs one
     sparse forward substitution);
  3. reconstructs Phi = P/Q with P, Q in Z[r] (Pade approximation mod p, CRT, rational reconstruction);
  4. PROVES Phi = P/Q exactly: for every prime used, Q * Phi = P mod (p, r^(D+1)), D = m + max(deg P, deg Q),
     which forces p | H := (n+1) P det M - Q Ntilde (a polynomial of degree <= D, Cramer), and the product
     of the primes exceeds a Hadamard bound on the coefficients of H, so H = 0;
  5. proves Phi_0(r) - Phi(r) > 0 on (1, oo): Q(1+t) and Delta(1+t)/t have nonnegative integer
     coefficients (Polya/Descartes), where Delta = r^(N-1) Q - (1 + r + ... + r^(N-1)) P.
For N <= 14 it also checks P/Q against an independent exact solution of the full 2^N-state chain.
Only exact integer / rational arithmetic is used (NumPy int64 arrays hold residues mod p < 2^31).
The last line printed is {"interval": ["N_TARGET", "N_TARGET"]}; any failed check raises an error.
"""
import json
import sys
import time
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt

import numpy as np

N_TARGET = 42          # certify every even order 6..N_TARGET
FULL_CHECK_MAX_N = 14  # independent full 2^N-state check up to this order


def log(*a):
    print(*a, file=sys.stderr, flush=True)


# ----------------------------------------------------------------------------------------------
# 1. The symmetry-reduced chain
# ----------------------------------------------------------------------------------------------
def build_chain(n):
    """States (i, j, al, be): i mutants in A, j in B, al = [a mutant], be = [b mutant].
    The automorphism (A,a) <-> (B,b) maps (i,j,al,be) to (j,i,be,al); we keep the lexicographically
    smaller representative. Event weights are multiplied by L = 2n(n+1) (deg A = deg B = 2n,
    deg a = deg b = n+1), so a reproducer u contributes fitness * L/deg(u) per neighbour.
    Row of state s:  (d0 + r d1) x_s - sum_dn w x_t - r sum_up w x_t = r b1,
    d0 = total resident-birth (mutant loss) weight, d1 = total mutant-birth weight, b1 = mutant-birth
    weight into the all-mutant state; mutant loss into the empty state just leaves x = 0.
    Each row is divided by the gcd of its integers. States are sorted by level k = i+j+al+be."""
    L = 2 * n * (n + 1)
    eA, eab = L // (2 * n), L // (n + 1)
    full = (n, n, 1, 1)

    def canon(s):
        return min(s, (s[1], s[0], s[3], s[2]))

    states = sorted({canon((i, j, al, be)) for i in range(n + 1) for j in range(n + 1)
                     for al in (0, 1) for be in (0, 1) if 0 < i + j + al + be < 2 * n + 2},
                    key=lambda s: (sum(s), s))
    idx = {s: k for k, s in enumerate(states)}
    rows = []
    for (i, j, al, be) in states:
        ev = []  # (target state, mutant-loss weight, mutant-gain weight)
        # a resident of A becomes mutant: n-i targets, mutant neighbours: i+j in A u B (deg 2n), a (deg n+1)
        if i < n:
            ev.append(((i + 1, j, al, be), 0, (n - i) * ((i + j) * eA + al * eab)))
        # a mutant of A becomes resident: resident neighbours 2n-i-j in A u B, a if resident
        if i > 0:
            ev.append(((i - 1, j, al, be), i * ((2 * n - i - j) * eA + (1 - al) * eab), 0))
        if j < n:
            ev.append(((i, j + 1, al, be), 0, (n - j) * ((i + j) * eA + be * eab)))
        if j > 0:
            ev.append(((i, j - 1, al, be), j * ((2 * n - i - j) * eA + (1 - be) * eab), 0))
        # vertex a: neighbours A (deg 2n) and b (deg n+1)
        if al == 0:
            ev.append(((i, j, 1, be), 0, i * eA + be * eab))
        else:
            ev.append(((i, j, 0, be), (n - i) * eA + (1 - be) * eab, 0))
        # vertex b: neighbours B (deg 2n) and a (deg n+1)
        if be == 0:
            ev.append(((i, j, al, 1), 0, j * eA + al * eab))
        else:
            ev.append(((i, j, al, 0), (n - j) * eA + (1 - al) * eab, 0))
        d0 = d1 = b1 = 0
        up, dn = {}, {}
        for (t, w0, w1) in ev:
            d0 += w0
            d1 += w1
            if t == full:
                b1 += w1
            elif sum(t) == 0:
                pass
            elif w1:
                up[idx[canon(t)]] = up.get(idx[canon(t)], 0) + w1
            elif w0:
                dn[idx[canon(t)]] = dn.get(idx[canon(t)], 0) + w0
        g = 0
        for v in (d0, d1, b1, *up.values(), *dn.values()):
            g = gcd(g, v)
        rows.append((d0 // g, d1 // g, b1 // g,
                     {k: v // g for k, v in up.items()}, {k: v // g for k, v in dn.items()}))
    level = [sum(s) for s in states]
    for s, (d0, d1, b1, up, dn) in enumerate(rows):
        assert d0 > 0 and d1 > 0, "every transient state can lose and gain a mutant"
        assert all(level[t] == level[s] + 1 for t in up) and all(level[t] == level[s] - 1 for t in dn)
    return dict(n=n, states=states, idx=idx, rows=rows, level=level,
                s1=idx[canon((1, 0, 0, 0))], s2=idx[canon((0, 0, 1, 0))])


# ----------------------------------------------------------------------------------------------
# Primes and vectorized modular helpers
# ----------------------------------------------------------------------------------------------
def is_prime(q):
    """Deterministic Miller-Rabin (these bases are exact for q < 3.3e24)."""
    if q < 2:
        return False
    bases = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for sp in bases:
        if q % sp == 0:
            return q == sp
    d, s = q - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in bases:
        x = pow(a, d, q)
        if x in (1, q - 1):
            continue
        for _ in range(s - 1):
            x = x * x % q
            if x == q - 1:
                break
        else:
            return False
    return True


class PrimePool:
    def __init__(self):
        self.q = 2 ** 31 - 1

    def take(self, count):
        out = []
        while len(out) < count:
            if is_prime(self.q):
                out.append(self.q)
            self.q -= 2
        return out


def vinv(a, p):
    """Elementwise inverse mod p (Fermat), int64 arrays, p prime < 2^31, a != 0 mod p."""
    e = p - 2
    res = np.ones_like(a)
    base = a % p
    while np.any(e):
        bit = (e & 1).astype(bool)
        res = np.where(bit, res * base % p, res)
        base = base * base % p
        e = e >> 1
    return res


# ----------------------------------------------------------------------------------------------
# 2. Taylor coefficients of Phi at r = 0, modulo a batch of primes
# ----------------------------------------------------------------------------------------------
def taylor_mod(ch, primes, K):
    """x(r) = sum_k x_k r^k solves (A0 + r A1) x = r b1 over F_p[[r]]:
       A0 x_0 = 0, A0 x_1 = b1 - A1 x_0, A0 x_k = -A1 x_{k-1}.  A0 = diag(d0) - (down weights) is lower
       triangular in level order with diagonal d0 (0 < d0 < p), so det A0 = prod d0 != 0 mod p.
       Returns c (P x (K+1)) with c[:, k] = coefficient of r^k of Phi = (n x_s1 + x_s2)/(n+1) mod p."""
    n, rows, level = ch['n'], ch['rows'], ch['level']
    m = len(rows)
    p = np.array(primes, dtype=np.int64)[None, :]
    Pn = p.shape[1]
    d0 = np.array([r[0] for r in rows], dtype=np.int64)[:, None]
    d1 = np.array([r[1] for r in rows], dtype=np.int64)[:, None]
    b1 = np.array([r[2] for r in rows], dtype=np.int64)[:, None]
    Ku = max(len(r[3]) for r in rows)
    Kd = max(len(r[4]) for r in rows)
    ui = np.zeros((m, Ku), dtype=np.int64)
    uw = np.zeros((m, Ku), dtype=np.int64)
    di = np.zeros((m, Kd), dtype=np.int64)
    dw = np.zeros((m, Kd), dtype=np.int64)
    for s, r in enumerate(rows):
        for c, (t, w) in enumerate(r[3].items()):
            ui[s, c], uw[s, c] = t, w
        for c, (t, w) in enumerate(r[4].items()):
            di[s, c], dw[s, c] = t, w
    # int64 safety: weights < 2^20 and residues < 2^31, so each product < 2^51 and the sums of
    # at most Ku + 1 (resp. Kd + 1) such terms stay far below 2^63.
    assert max(int(d1.max()), int(uw.max()), int(dw.max()), int(b1.max())) < 2 ** 20
    assert Ku <= 8 and Kd <= 8
    invd0 = vinv(np.broadcast_to(d0, (m, Pn)).copy(), np.broadcast_to(p, (m, Pn)).copy())
    slices = []
    start = 0
    for s in range(1, m + 1):
        if s == m or level[s] != level[start]:
            slices.append((start, s))
            start = s
    pv = p[0]
    inv_np1 = vinv(np.full(Pn, n + 1, dtype=np.int64), pv)
    out = np.zeros((Pn, K + 1), dtype=np.int64)
    prev = np.zeros((m, Pn), dtype=np.int64)  # x_0 = 0
    s1, s2 = ch['s1'], ch['s2']
    nd1 = -d1
    for k in range(1, K + 1):
        cur = np.empty_like(prev)
        for (a, b) in slices:  # level by level: down-neighbours (level - 1) are already known
            # |terms| < 2^20 * 2^31 = 2^51, at most Ku + Kd + 2 <= 18 of them: the sum stays below 2^56
            v = nd1[a:b] * prev[a:b]
            for c in range(Ku):
                v += uw[a:b, c:c + 1] * prev[ui[a:b, c]]
            for c in range(Kd):
                v += dw[a:b, c:c + 1] * cur[di[a:b, c]]
            if k == 1:
                v += b1[a:b]
            v %= p
            v *= invd0[a:b]
            v %= p
            cur[a:b] = v
        out[:, k] = (n * cur[s1] + cur[s2]) % pv * inv_np1 % pv
        prev = cur
    return out


# ----------------------------------------------------------------------------------------------
# 3. Reconstruction of P/Q (search only: its result is proved in step 4)
# ----------------------------------------------------------------------------------------------
def pade_mod(C, primes, a, dPp, dQ):
    """Pade approximant Q * C' = P' mod r^K (K = dPp + dQ + 1, C' = C shifted by a), vectorized over primes.
    P' (up to a unit) is the first remainder of degree <= dPp in the extended Euclidean algorithm on
    (r^K, C'); only the normal case (every quotient linear) is handled, other primes are flagged and dropped.
    Writing r_i = s_i C' mod r^K, we track the constant terms s_i(0) only; then Q(0) = 1 normalizes
    P' := r_final / s_final(0), and Q = P' / C' mod r^(dQ+1) by power-series division.
    Returns P (coefficients of r^a P'), Q with Q(0) = 1, and the ok flags. (Search only: step 4 proves the result.)"""
    Pn = C.shape[0]
    K = dPp + dQ + 1
    p = np.array(primes, dtype=np.int64)
    pp = p[:, None]
    r0 = np.zeros((Pn, K + 1), dtype=np.int64)
    r0[:, K] = 1
    r1 = np.zeros((Pn, K + 1), dtype=np.int64)
    r1[:, :K] = C[:, a:a + K]
    s0 = np.zeros(Pn, dtype=np.int64)   # s_i(0)
    s1 = np.ones(Pn, dtype=np.int64)
    ok = np.ones(Pn, dtype=bool)
    D0 = K
    for _ in range(dQ):
        D1 = D0 - 1
        lc1 = r1[:, D1]
        ok &= lc1 != 0
        inv = vinv(np.where(lc1 == 0, 1, lc1), p)
        q1 = r0[:, D0] * inv % p
        q0 = (r0[:, D0 - 1] - q1 * r1[:, D1 - 1]) % p * inv % p
        r2 = r0[:, :D1].copy()                       # r0 - (q1 r + q0) r1, degree <= D1 - 1
        r2[:, 1:] -= (q1[:, None] * r1[:, :D1 - 1]) % pp
        r2 -= (q0[:, None] * r1[:, :D1]) % pp
        r2 %= pp
        s0, s1 = s1, (s0 - q0 * s1) % p             # constant term of s0 - (q1 r + q0) s1
        r0 = r1[:, :D1 + 1]
        r1 = np.zeros((Pn, D1 + 1), dtype=np.int64)
        r1[:, :D1] = r2
        D0 = D1
    ok &= (s1 != 0) & (C[:, a] % p != 0)
    inv = vinv(np.where(s1 == 0, 1, s1), p)
    Pp = r1[:, :dPp + 1] * inv[:, None] % pp
    # Q = Pp / C' mod r^(dQ+1):  Q_k = (Pp_k - sum_{j<k} Q_j c'_{k-j}) / c'_0, with Q split in 16-bit halves so
    # that the int64 sums of products (< 2^47 each, fewer than 2^15 of them) cannot overflow.
    assert dQ + 1 < 2 ** 15
    Cp = C[:, a:a + dQ + 1] % pp
    inv0 = vinv(np.where(Cp[:, 0] == 0, 1, Cp[:, 0]), p)
    Q = np.zeros((Pn, dQ + 1), dtype=np.int64)
    Ppx = np.zeros((Pn, dQ + 1), dtype=np.int64)
    Ppx[:, :min(dPp, dQ) + 1] = Pp[:, :min(dPp, dQ) + 1]
    Cr = Cp[:, ::-1].copy()   # Cr[:, dQ - i] = c'_i
    for k in range(dQ + 1):
        if k:
            lo = (Q[:, :k] & 0xFFFF) * Cr[:, dQ - k:dQ]
            hi = (Q[:, :k] >> 16) * Cr[:, dQ - k:dQ]
            acc = ((hi.sum(1) % p) * 65536 + lo.sum(1)) % p
        else:
            acc = 0
        Q[:, k] = (Ppx[:, k] - acc) % p * inv0 % p
    P = np.zeros((Pn, a + dPp + 1), dtype=np.int64)
    P[:, a:] = Pp
    return P, Q, ok


def crt_weights(primes):
    M = 1
    for q in primes:
        M *= q
    return M, [(M // q) * pow(M // q, -1, q) for q in primes]


def crt(residues, M, W):
    return sum(int(r) * w for r, w in zip(residues, W)) % M


def ratrec(a, M):
    """u/v = a mod M with |u|, v <= sqrt(M/2), or None."""
    bound = isqrt(M // 2)
    r0, r1, t0, t1 = M, a % M, 0, 1
    while r1 > bound:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if t1 == 0 or abs(t1) > bound:
        return None
    return (r1, t1) if t1 > 0 else (-r1, -t1)


def reconstruct(primes, Pres, Qres):
    """Integer polynomials P, Q (content 1, positive leading coefficient of Q) with
    P/Q = Pres/Qres mod each prime (Q normalized to Q(0) = 1 there), or None."""
    M, W = crt_weights(primes)
    half = M // 2
    limit = 1 << max(1, M.bit_length() // 2 - 40)
    p = np.array(primes, dtype=np.int64)
    # The common denominator (normalization Q(0) = 1) is, with overwhelming probability, the denominator of a
    # pseudo-random combination of all coefficients; a failure only costs more primes (the result is proved later).
    lam = [(7919 * j * j + 104729 * j + 1) % 65521 for j in range(Pres.shape[1] + Qres.shape[1])]
    R = np.concatenate([Pres, Qres], axis=1)
    comb = np.zeros(len(primes), dtype=np.int64)
    for j in range(R.shape[1]):
        comb = (comb + lam[j] * R[:, j]) % p
    rr = ratrec(crt(comb, M, W), M)
    if rr is None:
        return None
    den = rr[1]
    vals = [[crt(X[:, j], M, W) for j in range(X.shape[1])] for X in (Pres, Qres)]
    for _ in range(20):
        bad = None
        out = []
        for poly in vals:
            cur = []
            for x in poly:
                v = x * den % M
                if v > half:
                    v -= M
                if abs(v) > limit and bad is None:
                    bad = x
                cur.append(v)
            out.append(cur)
        if bad is None:
            break
        rr = ratrec(bad, M)
        if rr is None:
            return None
        den = den * rr[1] // gcd(den, rr[1])
    else:
        return None
    P, Q = out
    g = 0
    for c in P + Q:
        g = gcd(g, c)
    while Q and Q[-1] == 0:
        Q.pop()
    while P and P[-1] == 0:
        P.pop()
    sgn = -1 if Q[-1] < 0 else 1
    return [sgn * c // g for c in P], [sgn * c // g for c in Q]


# ----------------------------------------------------------------------------------------------
# 4. Proof that Phi = P/Q
# ----------------------------------------------------------------------------------------------
def hadamard_H2(ch):
    """H2 >= prod_i sqrt(R_i^2 + b1_i^2) (see hadamard_bound)."""
    prod = 1
    for (d0, d1, b1, up, dn) in ch['rows']:
        prod *= (d0 + d1) ** 2 + sum(w * w for w in up.values()) + sum(w * w for w in dn.values()) + b1 * b1
    return isqrt(prod) + 1


def hadamard_bound(ch, P, Q):
    """Integer B >= max_{|z|=1} |H(z)| >= max |coefficients of H|, where
    H = (n+1) P det M - Q Ntilde,  Ntilde = n det M_{s1} + det M_{s2},
    M_s = M with column s replaced by r b1 (Cramer: x_s = det M_s / det M, so
    (n+1) Phi det M = Ntilde).  On |z| = 1 each entry satisfies |u + v z| <= |u| + |v|, so the row
    i of M (or of any M_s) has Euclidean norm <= sqrt(R_i^2 + b1_i^2), with
    R_i^2 = (d0+d1)^2 + sum w^2.  Hadamard: |det M|, |det M_s| <= prod_i sqrt(R_i^2 + b1_i^2) <= H2.
    Hence |H(z)| <= (n+1) ||P||_1 H2 + ||Q||_1 (n+1) H2."""
    return (ch['n'] + 1) * (sum(abs(c) for c in P) + sum(abs(c) for c in Q)) * hadamard_H2(ch)


def series_check(C, primes, P, Q, D):
    """For each prime: Q * Phi == P mod (p, r^(D+1)), with Phi's Taylor coefficients C. Returns bool array."""
    p = np.array(primes, dtype=np.int64)
    pp = p[:, None]
    Pn = len(primes)
    Qm = np.array([[c % q for c in Q] for q in primes], dtype=np.int64)
    Pm = np.zeros((Pn, D + 1), dtype=np.int64)
    Pm[:, :len(P)] = np.array([[c % q for c in P] for q in primes], dtype=np.int64)
    # Q = Qh * 2^16 + Ql with 0 <= Ql < 2^16, 0 <= Qh < 2^15: every product with a residue (< 2^31) is below 2^47,
    # so up to 2^15 of them can be summed in int64 before reducing (len(Q) < 2^15 is asserted).
    assert len(Q) < 2 ** 15
    Ql, Qh = Qm & 0xFFFF, Qm >> 16
    accl = np.zeros((Pn, D + 1), dtype=np.int64)
    acch = np.zeros((Pn, D + 1), dtype=np.int64)
    Cs = C[:, :D + 1] % pp
    for j in range(len(Q)):
        accl[:, j:] += Ql[:, j:j + 1] * Cs[:, :D + 1 - j]
        acch[:, j:] += Qh[:, j:j + 1] * Cs[:, :D + 1 - j]
    acc = ((acch % pp) * 65536 + accl) % pp
    return np.all(acc == Pm, axis=1)


# ----------------------------------------------------------------------------------------------
# 5. Positivity on (1, oo)
# ----------------------------------------------------------------------------------------------
def shift_one(poly):
    """coefficients of poly(1 + t) (exact integers, Horner / repeated synthetic division)."""
    a = list(poly)
    L = len(a)
    for i in range(L - 1):
        for j in range(L - 2, i - 1, -1):
            a[j] += a[j + 1]
    return a


def certify_positive(n, P, Q):
    """Returns (ok, info). Phi_0(r) = r^(N-1)/S(r), S = 1 + r + ... + r^(N-1) > 0 on r > 0.
    Phi_0 - P/Q = Delta / (S Q), Delta = r^(N-1) Q - S P."""
    N = 2 * n + 2
    Qt = shift_one(Q)
    q_ok = all(c >= 0 for c in Qt) and any(c > 0 for c in Qt)
    term1 = [0] * (N - 1) + list(Q)
    SP = [0] * (len(P) + N - 1)
    for i, c in enumerate(P):
        if c:
            for k in range(N):
                SP[i + k] += c
    L = max(len(term1), len(SP))
    Delta = [(term1[i] if i < len(term1) else 0) - (SP[i] if i < len(SP) else 0) for i in range(L)]
    while Delta and Delta[-1] == 0:
        Delta.pop()
    Dt = shift_one(Delta)
    d_ok = len(Dt) > 1 and Dt[0] == 0 and all(c >= 0 for c in Dt) and any(c > 0 for c in Dt)
    info = dict(Q_neg=sum(c < 0 for c in Qt), Delta_neg=sum(c < 0 for c in Dt),
                Delta_t1=Dt[1] if len(Dt) > 1 else None, deg_Delta=len(Dt) - 1)
    return q_ok and d_ok, info


# ----------------------------------------------------------------------------------------------
# Independent check against the full 2^N-state chain (N <= FULL_CHECK_MAX_N)
# ----------------------------------------------------------------------------------------------
def ell_graph(n):
    """adjacency sets of ell_{2n+2}: A = 0..n-1, B = n..2n-1, a = 2n, b = 2n+1."""
    N = 2 * n + 2
    A, B, a, b = list(range(n)), list(range(n, 2 * n)), 2 * n, 2 * n + 1
    adj = [set() for _ in range(N)]
    for u, v in combinations(A + B, 2):
        adj[u].add(v)
        adj[v].add(u)
    for u in A:
        adj[a].add(u)
        adj[u].add(a)
    for u in B:
        adj[b].add(u)
        adj[u].add(b)
    adj[a].add(b)
    adj[b].add(a)
    return adj


def solve_reduced_exact(ch, r):
    """exact Fraction solution of the reduced system at rational r (Gauss-Jordan, m <= 103 here)."""
    rows = ch['rows']
    m = len(rows)
    Md = [[Fraction(0)] * (m + 1) for _ in range(m)]
    for s, (d0, d1, b1, up, dn) in enumerate(rows):
        Md[s][s] = Fraction(d0) + r * d1
        for t, w in up.items():
            Md[s][t] -= r * w
        for t, w in dn.items():
            Md[s][t] -= w
        Md[s][m] = r * b1
    return gauss_jordan(Md)


def gauss_jordan(Md):
    m = len(Md)
    for c in range(m):
        piv = next(i for i in range(c, m) if Md[i][c] != 0)
        Md[c], Md[piv] = Md[piv], Md[c]
        inv = 1 / Md[c][c]
        Md[c] = [v * inv for v in Md[c]]
        for i in range(m):
            if i != c and Md[i][c] != 0:
                f = Md[i][c]
                Md[i] = [vi - f * vc for vi, vc in zip(Md[i], Md[c])]
    return [Md[i][m] for i in range(m)]


def full_chain_check(ch, P, Q, rs):
    """Build ell_N explicitly, lift the exact reduced solution to all 2^N mutant sets, and check every Bd
    harmonic equation of the full chain,
        sum_{u in S, v notin S, uv in E} (r/deg u) (x(S+v) - x(S)) + sum_{u notin S, v in S} (1/deg u) (x(S-v) - x(S)) = 0,
    exactly, with x(empty) = 0 and x(V) = 1. The full system has a unique solution (absorbing chain), so
    this proves that the lifted vector IS the fixation probability; then the uniform single-mutant average
    is compared with P(r)/Q(r)."""
    n = ch['n']
    N = 2 * n + 2
    a, b = 2 * n, 2 * n + 1
    adj = ell_graph(n)
    deg = [len(x) for x in adj]
    assert deg[a] == deg[b] == n + 1 and all(deg[u] == 2 * n for u in range(2 * n))
    canon = lambda s: min(s, (s[1], s[0], s[3], s[2]))
    Lg = 2 * n * (n + 1)                      # a common multiple of all degrees
    full_mask = (1 << N) - 1
    nbr = [[(v, Lg // deg[u]) for v in adj[u]] for u in range(N)]
    for r in rs:
        xr = solve_reduced_exact(ch, r)
        den = 1
        for v in xr:
            den = den * v.denominator // gcd(den, v.denominator)
        X = [int(v * den) for v in xr]          # exact integers: x = X / den
        u_, v_ = r.numerator, r.denominator
        val = [0] * (1 << N)
        val[full_mask] = den
        for S in range(1, full_mask):
            i = bin(S & ((1 << n) - 1)).count('1')
            j = bin((S >> n) & ((1 << n) - 1)).count('1')
            val[S] = X[ch['idx'][canon((i, j, S >> a & 1, S >> b & 1))]]
        # equation times Lg * v_ * den:  sum u_*(Lg/deg u)*(X(S+v)-X(S)) + v_*(Lg/deg u)*(X(S-v)-X(S)) = 0
        for S in range(1, full_mask):
            xs = val[S]
            tot = 0
            for u in range(N):
                if S >> u & 1:
                    for (v, c) in nbr[u]:
                        if not S >> v & 1:
                            tot += u_ * c * (val[S | 1 << v] - xs)
                else:
                    for (v, c) in nbr[u]:
                        if S >> v & 1:
                            tot += v_ * c * (val[S & ~(1 << v)] - xs)
            assert tot == 0, f"full-chain equation fails at N={N}, r={r}, S={S}"
        phi_full = Fraction(sum(val[1 << u] for u in range(N)), N * den)
        PQ = sum(c * r ** k for k, c in enumerate(P)) / sum(c * r ** k for k, c in enumerate(Q))
        assert phi_full == PQ, f"P/Q differs from the full chain at N={N}, r={r}"


def full_chain_direct_n2(P, Q, r):
    """N = 6: solve the 62 x 62 full system from scratch (no symmetry reduction) and compare."""
    n, N = 2, 6
    adj = ell_graph(n)
    deg = [len(x) for x in adj]
    trans = list(range(1, (1 << N) - 1))
    pos = {S: k for k, S in enumerate(trans)}
    m = len(trans)
    Md = [[Fraction(0)] * (m + 1) for _ in range(m)]
    for S in trans:
        row = Md[pos[S]]
        for u in range(N):
            for v in adj[u]:
                if (S >> u & 1) and not (S >> v & 1):
                    w, T = r / deg[u], S | 1 << v
                elif not (S >> u & 1) and (S >> v & 1):
                    w, T = Fraction(1, deg[u]), S & ~(1 << v)
                else:
                    continue
                row[pos[S]] += w
                if T == (1 << N) - 1:
                    row[m] += w
                elif T != 0:
                    row[pos[T]] -= w
    sol = gauss_jordan(Md)
    phi = sum(sol[pos[1 << u]] for u in range(N)) / N
    PQ = sum(c * r ** k for k, c in enumerate(P)) / sum(c * r ** k for k, c in enumerate(Q))
    assert phi == PQ, "N=6 direct full solve disagrees with P/Q"


# ----------------------------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------------------------
PRIME_BITS = 30.99   # every prime used is in (2^30.99, 2^31)


def certify_order(n, pool, history):
    t0 = time.monotonic()
    N = 2 * n + 2
    ch = build_chain(n)
    m = len(ch['rows'])
    a = 2 * n + 1               # expected order of vanishing of Phi at r = 0 (search parameter only)
    d = 2 * (n + 1) ** 2 - 1    # expected degree of P and Q (search parameter only)
    Kc = m + d + 1              # Taylor coefficients computed: enough for the proof (D <= m + d)
    # How many primes: enough to reconstruct (about twice the coefficient size) and to beat the bound of step 4.
    # The coefficient size is extrapolated from order N-4 (a guess: too few primes only costs another batch).
    if n - 2 in history:
        c_est = int(history[n - 2] * (d / (2 * (n - 1) ** 2 - 1)) ** 1.4 * 1.03) + 64
    else:
        c_est = 12 * d
    need = max(2 * c_est + 128, c_est + hadamard_H2(ch).bit_length() + 64)
    count = int(need / PRIME_BITS) + 1
    primes, Cs, Pr, Qr = [], [], [], []
    cand = None
    while cand is None:
        batch = pool.take(count)
        count = max(32, len(primes) // 10)
        C = taylor_mod(ch, batch, Kc)
        Pm, Qm, ok = pade_mod(C, batch, a, d - a, d)
        for k in range(len(batch)):
            if ok[k]:
                primes.append(batch[k]); Cs.append(C[k]); Pr.append(Pm[k]); Qr.append(Qm[k])
        if len(primes) >= 4:
            cand = reconstruct(primes, np.array(Pr), np.array(Qr))
    P, Q = cand
    D = m + max(len(P), len(Q)) - 1    # deg H <= m + max(deg P, deg Q)
    assert D <= Kc - 1
    B = hadamard_bound(ch, P, Q)
    Cs = np.array(Cs)
    good = series_check(Cs, primes, P, Q, D)
    assert good.all(), f"candidate failed the series check at N={N}"
    prod = 1
    for q in primes:
        prod *= q
    while prod <= B:
        batch = pool.take(int((B.bit_length() - prod.bit_length()) / PRIME_BITS) + 2)
        C = taylor_mod(ch, batch, Kc)
        good = series_check(C, batch, P, Q, D)
        assert good.all(), f"candidate failed the series check at N={N}"
        for q in batch:
            prod *= q
        primes += batch
    assert prod > B
    # => H = 0 in Z[r] => Phi(r) = P(r)/Q(r) wherever Q(r) != 0 (det M(r) != 0 for r > 0)
    note = ''
    if N <= FULL_CHECK_MAX_N:
        full_chain_check(ch, P, Q, [Fraction(3, 2), Fraction(7, 5), Fraction(13, 4)])
        note = ' full-2^N check ok'
        if n == 2:
            full_chain_direct_n2(P, Q, Fraction(5, 3))
            note += ' + direct'
    ok, info = certify_positive(n, P, Q)
    assert ok, f"positivity certificate failed at N={N}: {info}"
    log(f"ell_{N}: m={m} deg P={len(P) - 1} deg Q={len(Q) - 1} coeff bits={max(abs(c).bit_length() for c in P + Q)} "
        f"primes={len(primes)} (prod {prod.bit_length()} bits > bound {B.bit_length()} bits) "
        f"Q(1+t)>=0, Delta(1+t)/t>=0 (Delta'(1) > 0, {info['Delta_t1'].bit_length()} bits){note} [{time.monotonic() - t0:.1f}s]")
    history[n] = max(abs(c).bit_length() for c in P + Q)
    return P, Q


def main():
    t0 = time.monotonic()
    pool = PrimePool()
    history = {}
    for n in range(2, (N_TARGET - 2) // 2 + 1):
        certify_order(n, pool, history)
    log(f"all even orders 6..{N_TARGET} certified in {time.monotonic() - t0:.1f}s")
    print(json.dumps({"interval": [str(N_TARGET), str(N_TARGET)]}))


if __name__ == '__main__':
    if len(sys.argv) > 1:
        N_TARGET = int(sys.argv[1])
    main()
