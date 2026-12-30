"""Certified suppressor check for ell-graphs, Birth-death Moran process, orders N = 6, 8, ..., N_MAX.

For every even order N = 2n+2 in 6..N_MAX this program
  1. builds the exact symmetry-reduced Bd chain on states (i, j, a, b) (integer rates),
  2. PROPOSES a common denominator Q(r) of the fixation-probability vector with an untrusted
     multi-modular oracle (two-sided Krylov sequence, Berlekamp-Massey, Chinese remaindering),
  3. PROVES over the integers that F = Q f is a polynomial vector solving (L + rU) F = r b Q,
     which yields the exact rational function Phi_N(r) = P_N(r) / W_N(r),
  4. PROVES Phi_0(r) - Phi_N(r) > 0 for all r > 1 by coefficient positivity after r = 1 + t
     (Polya / Descartes certificate), with W_N(1 + t) also having positive coefficients,
  5. for N <= 14 additionally checks the reduced chain against the raw 2^N-state chain.
Only step 2 uses floating point (exact integer arithmetic inside float64, see README); its output
is never trusted: every claim is re-derived in step 3/4 with Python integers.

Last line of stdout: {"interval": ["N_MAX", "N_MAX"]}.
Usage: python3 run.py                 (all orders)
       python3 run.py --polynomials N (also print P_N and W_N, ascending coefficients, as JSON)
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import json
import sys
import time
from fractions import Fraction
from math import gcd, prod
import numpy as np

N_MAX = 58


def log(*a):
    print(*a, file=sys.stderr, flush=True)


# ----------------------------------------------------------------------------- the reduced chain

def canon(i, j, a, b):
    """Representative of the orbit under the swap (A, a) <-> (B, b)."""
    return (i, j, a, b) if (i, a) <= (j, b) else (j, i, b, a)


def build_chain(n):
    """Exact integer Bd equations of ell_{2n+2} on swap-orbits (i, j, a, b).

    A (n core vertices, degree 2n), B (n core vertices, degree 2n), tips a, b (degree n+1).
    The rate of 'parent u replaces neighbour v' is fitness(u)/deg(u); multiplied by 2n(n+1) a core
    parent has weight n+1 and a tip parent weight 2n.  A mutant gain carries the factor r.
    Each row is divided by the gcd of its rates (a positive constant, harmless).
    Row t:  (Dd + r Du) x_t - sum_dn w x_q - r sum_up w x_q = r * bu   (bu = rate into all-mutant)
    so with L = diag(Dd) - Dn, U = diag(Du) - Up the system is (L + r U) x = r b.
    """
    N = 2 * n + 2
    st = []
    for i in range(n + 1):
        for j in range(n + 1):
            for a in (0, 1):
                for b in (0, 1):
                    s = (i, j, a, b)
                    if canon(*s) == s and 1 <= i + j + a + b <= N - 1:
                        st.append(s)
    st.sort(key=lambda s: (sum(s), s))
    idx = {s: t for t, s in enumerate(st)}
    rows = []
    for (i, j, a, b) in st:
        up, dn = {}, {}
        core_res = 2 * n - i - j
        for w, s2 in (((n - i) * ((n + 1) * (i + j) + 2 * n * a), (i + 1, j, a, b)),
                      ((n - j) * ((n + 1) * (i + j) + 2 * n * b), (i, j + 1, a, b)),
                      ((1 - a) * ((n + 1) * i + 2 * n * b), (i, j, 1, b)),
                      ((1 - b) * ((n + 1) * j + 2 * n * a), (i, j, a, 1))):
            if w:
                s2 = canon(*s2)
                up[s2] = up.get(s2, 0) + w
        for w, s2 in ((i * ((n + 1) * core_res + 2 * n * (1 - a)), (i - 1, j, a, b)),
                      (j * ((n + 1) * core_res + 2 * n * (1 - b)), (i, j - 1, a, b)),
                      (a * ((n + 1) * (n - i) + 2 * n * (1 - b)), (i, j, 0, b)),
                      (b * ((n + 1) * (n - j) + 2 * n * (1 - a)), (i, j, a, 0))):
            if w:
                s2 = canon(*s2)
                dn[s2] = dn.get(s2, 0) + w
        g = 0
        for w in list(up.values()) + list(dn.values()):
            g = gcd(g, w)
        up = {k: w // g for k, w in up.items()}
        dn = {k: w // g for k, w in dn.items()}
        Dd, Du = sum(dn.values()), sum(up.values())
        bu = up.pop((n, n, 1, 1), 0)
        dn.pop((0, 0, 0, 0), None)
        rows.append((Dd, Du, {idx[k]: w for k, w in dn.items()}, {idx[k]: w for k, w in up.items()}, bu))
    comp = [idx[canon(n - i, n - j, 1 - a, 1 - b)] for (i, j, a, b) in st]
    blocks, t = [], 0
    while t < len(st):
        u = t
        while u < len(st) and sum(st[u]) == sum(st[t]):
            u += 1
        blocks.append((t, u))
        t = u
    return st, idx, rows, comp, blocks


def check_structure(n, st, rows, comp, blocks):
    """Exact checks of the facts the proof uses (complement symmetry C L C = U, U1 = b, ordering)."""
    m = len(st)
    blk = {}
    for k, (lo, hi) in enumerate(blocks):
        for t in range(lo, hi):
            blk[t] = k
    for t in range(m):
        Dd, Du, dn, up, bu = rows[t]
        c = comp[t]
        assert comp[c] == t
        assert Dd > 0 and Du >= 0
        assert all(blk[q] == blk[t] - 1 for q in dn) and all(blk[q] == blk[t] + 1 for q in up)
        # C L C = U  (rows of U at t equal rows of L at C t, columns mapped by C)
        assert Du == rows[c][0] and {comp[q]: w for q, w in up.items()} == rows[c][2]
        # U 1 = b  (rate into the all-mutant state)
        assert Du - sum(up.values()) == bu
    for (lo, hi) in blocks:  # sanity: blocks are contiguous in k
        assert len({sum(st[t]) for t in range(lo, hi)}) == 1


# ----------------------------------------------------------------------------- primes

def is_prime(x):
    if x < 2:
        return False
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if x % q == 0:
            return x == q
    d, s = x - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):  # deterministic below 3.3e24
        y = pow(a, d, x)
        if y in (1, x - 1):
            continue
        for _ in range(s - 1):
            y = y * y % x
            if y == x - 1:
                break
        else:
            return False
    return True


def primes26(count):
    out, p = [], (1 << 26) - 1
    while len(out) < count:
        if is_prime(p):
            out.append(p)
        p -= 2
    return out


# ----------------------------------------------------------------------------- untrusted oracle

def inv_table(values, P):
    """Modular inverses of the integers `values` modulo every prime in P (Fermat, vectorised)."""
    V = np.array(values, dtype=np.int64)[:, None] % P[None, :]
    E = P - 2
    res = np.ones_like(V)
    base = V.copy()
    bit = 0
    while (E >> bit).any():
        sel = ((E >> bit) & 1).astype(bool)
        res[:, sel] = (res[:, sel] * base[:, sel]) % P[sel]
        base = (base * base) % P
        bit += 1
    return res


def krylov_two_sided(n, chain, primes, steps, seed):
    """Moments s_k = left^T T^k v0 (k = -steps..steps) modulo every prime, T = -L^{-1} U.

    v0 is complement-invariant; since C T C = T^{-1}, s_{-k} = (C left)^T T^k v0.
    Residues are kept as exact integers inside float64 (|values| < 2^52 is asserted)."""
    st, idx, rows, comp, blocks = chain
    m, K = len(st), len(primes)
    Pi = np.array(primes, dtype=np.int64)
    p = Pi.astype(np.float64)
    pinv = 1.0 / p
    pmax = max(primes)
    dvals = sorted({r[0] for r in rows})
    itab = inv_table(dvals, Pi)
    itab = np.where(itab > Pi // 2, itab - Pi, itab).astype(np.float64)
    dpos = {v: k for k, v in enumerate(dvals)}
    plan = []
    for bi, (lo, hi) in enumerate(blocks):
        wlo = blocks[bi - 1][0] if bi > 0 else lo
        whi = blocks[bi + 1][1] if bi + 1 < len(blocks) else hi
        W = np.zeros((hi - lo, whi - wlo))
        for t in range(lo, hi):
            Dd, Du, dn, up, bu = rows[t]
            W[t - lo, t - wlo] -= Du
            for q, w in up.items():
                W[t - lo, q - wlo] += w
            for q, w in dn.items():
                W[t - lo, q - wlo] += w
        # |entries of Z| <= 1.5 p, so |W Z| <= rowsum * 1.5 p must stay below 2^52 (exact float64)
        assert float(np.abs(W).sum(axis=1).max()) * 1.5 * pmax < 2.0 ** 52
        inv = itab[[dpos[rows[t][0]] for t in range(lo, hi)]]
        plan.append((lo, hi, wlo, whi, W, inv))
    assert 1.5 * pmax * 0.5 * pmax < 2.0 ** 52
    rng = np.random.default_rng(seed)
    left = rng.integers(1, 1024, size=m).astype(np.float64)
    v0 = rng.integers(1, 512, size=m)
    v0 = (v0 + v0[comp]).astype(np.float64)
    LD = np.stack([left, left[comp]])
    assert 1024 * 1.5 * pmax * m < 2.0 ** 52
    Z = np.repeat(v0[:, None], K, axis=1)
    mom = np.zeros((2 * steps + 1, K), dtype=np.int64)
    smax = max(hi - lo for lo, hi in blocks)
    T1 = np.empty((smax, K))
    t2 = np.empty((2, K))

    def red(z, t):  # z <- z - p * rint(z / p): exact, result congruent to z, |result| <= 1.5 p
        np.multiply(z, pinv, out=t)
        np.rint(t, out=t)
        np.multiply(t, p, out=t)
        np.subtract(z, t, out=z)

    X1 = np.empty((smax, K))
    a = np.empty((2, K))
    for s in range(steps + 1):
        np.matmul(LD, Z, out=a)
        red(a, t2)
        mom[steps + s] = a[0]
        mom[steps - s] = a[1]
        if s == steps:
            break
        for lo, hi, wlo, whi, W, inv in plan:  # x_k = D_k^{-1} (Dn_k x_{k-1} - Du_k v_k + Up_k v_{k+1})
            x = X1[:hi - lo]
            np.matmul(W, Z[wlo:whi], out=x)
            t = T1[:hi - lo]
            red(x, t)
            np.multiply(x, inv, out=x)
            np.multiply(x, pinv, out=t)
            np.rint(t, out=t)
            np.multiply(t, p, out=t)
            np.subtract(x, t, out=Z[lo:hi])
    mom %= Pi
    return mom


def s_transform(mom, P):
    """u_j = left^T (T + T^{-1})^j v0 = sum_i binom(j, i) s_{2i-j}, j = 0..steps (mod p)."""
    D = (mom.shape[0] - 1) // 2
    w = mom.copy()
    u = np.empty((D + 1, mom.shape[1]), dtype=np.int64)
    u[0] = w[D]
    for j in range(1, D + 1):
        w = w[2:] + w[:-2]
        if j % 30 == 0:
            w %= P
        u[j] = w[D - j] % P
    return u


def berlekamp_massey(seq, P):
    """Berlekamp-Massey for every prime at once along the generic path (all discrepancies nonzero;
    primes where a discrepancy vanishes are dropped).  Returns (L, C, good), C[:,0] = 1."""
    T, K = seq.shape
    Lmax = T // 2 + 1
    S = np.ascontiguousarray(seq.T)
    Sr = np.ascontiguousarray(S[:, ::-1])
    Pf = P.astype(np.float64)
    Pc, Pic = Pf[:, None], (1.0 / Pf)[:, None]
    C = np.zeros((K, Lmax + 2))
    C[:, 0] = 1
    B = np.zeros((K, Lmax + 2))
    B[:, 0] = 1
    L, mm = 0, 1
    good = np.ones(K, dtype=bool)
    plist = P.tolist()
    binv = np.ones(K)
    tmp = np.empty((K, Lmax + 2))
    tq = np.empty((K, Lmax + 2))
    for k in range(T):
        if L:
            base = T - 1 - k  # |C| < 0.75 p < 2^25.6, S < 2^26, L < 2^11: exact in int64
            d = np.einsum('ki,ki->k', C[:, 1:L + 1].astype(np.int64), Sr[:, base + 1:base + L + 1])
            d += S[:, k]
            d %= P
        else:
            d = S[:, k] % P
        z = d == 0
        if z.any():
            good &= ~z
            d[z] = 1
        coef = d.astype(np.float64) * binv
        coef -= np.rint(coef / Pf) * Pf
        LB = L + 1
        hi = mm + LB
        t = tmp[:, :LB]
        q = tq[:, :LB]
        np.multiply(B[:, :LB], coef[:, None], out=t)
        grow = 2 * L <= k
        if grow:
            Bnew = C[:, :L + 1].copy()
        c = C[:, mm:hi]
        np.subtract(c, t, out=c)
        np.multiply(c, Pic, out=q)
        np.rint(q, out=q)
        np.multiply(q, Pc, out=q)
        np.subtract(c, q, out=c)
        if grow:
            B[:, :L + 1] = Bnew
            B[:, L + 1:] = 0
            binv = np.array([pow(x, -1, p) for x, p in zip(d.tolist(), plist)], dtype=np.float64)
            binv -= np.rint(binv / Pf) * Pf
            L, mm = k + 1 - L, 1
        else:
            mm += 1
    return L, C[:, :L + 1].astype(np.int64) % P[:, None], good


def crt_symmetric(res, primes):
    M = prod(primes)
    basis = []
    for q in primes:
        Mi = M // q
        basis.append(Mi * pow(Mi % q, -1, q))
    out, half = [], M // 2
    for col in res.T.tolist():
        x = sum(r * b for r, b in zip(col, basis)) % M
        out.append(x - M if x > half else x)
    return out, M


def chi_to_Q(chi):
    """From chi(y) = sum_i chi_i y^(D-i) return (x^D chi(x + 1/x)) / (x + 1), ascending coefficients."""
    D = len(chi) - 1
    acc = [chi[0]]
    for i in range(1, D + 1):
        new = acc + [0, 0]
        for e, c in enumerate(acc):
            new[e + 2] += c
        new[i] += chi[i]
        acc = new
    deg = len(acc) - 1
    q, rem = [0] * deg, acc[deg]
    for e in range(deg - 1, -1, -1):
        q[e] = rem
        rem = acc[e] - rem
    if rem:
        raise ArithmeticError("x + 1 does not divide")
    return q


def propose_denominator(n, chain, factor, seed):
    """UNTRUSTED: integer palindromic polynomial Q of odd degree d = 2h+1 meant to be the common
    denominator of the fixation vector.  Nothing below relies on its correctness."""
    st, idx, rows, comp, blocks = chain
    m = len(st)
    d = m - n          # observed Krylov dimension; only a sample count, verified later
    h = (d - 1) // 2
    detL = prod(r[0] for r in rows)
    K = int((detL.bit_length() * factor + 256) / 25.9) + 2
    primes = primes26(K)
    P = np.array(primes, dtype=np.int64)
    mom = krylov_two_sided(n, chain, primes, d, seed)
    u = s_transform(mom, P)
    LS, CS, good = berlekamp_massey(u, P)
    if LS != h + 1:
        raise ArithmeticError("unexpected recurrence length")
    gp = [primes[i] for i in np.flatnonzero(good)]
    Pg = np.array(gp, dtype=np.int64)
    dl = np.array([detL % q for q in gp], dtype=np.int64)
    chi, M = crt_symmetric((CS[good] * dl[:, None]) % Pg[:, None], gp)
    if max(abs(c).bit_length() for c in chi) > M.bit_length() - 64:
        raise ArithmeticError("not enough primes")
    Q = chi_to_Q(chi)
    g = 0
    for c in Q:
        g = gcd(g, c)
    Q = [c // g for c in Q]
    if Q[-1] < 0:
        Q = [-c for c in Q]
    return Q, len(gp)


# ----------------------------------------------------------------------------- exact certificate

def exact_numerator(n, chain, Q):
    """PROOF STEP.  Given an integer palindromic Q of odd degree d = 2h+1, compute F_0..F_h of the
    vector F(r) = sum_j F_j r^j from (L + rU) F = r b Q coefficient by coefficient
        L F_j = b Q_{j-1} - U F_{j-1}   (F_0 = 0),
    in exact integers (Q is multiplied by a constant lam when a division is not exact), define
    F_{d-j} = Q_j 1 - C F_j, and check the middle equation j = h+1.  By the complement identities
    (checked in check_structure) the remaining equations are equivalent to the ones already solved,
    so (L + rU) F = r b Q holds identically.  Returns P = n F[core] + F[tip] and W = (n+1) Q."""
    st, idx, rows, comp, blocks = chain
    m = len(st)
    d = len(Q) - 1
    if d % 2 == 0 or Q != Q[::-1] or Q[0] == 0:
        raise ArithmeticError("Q must be palindromic of odd degree")
    h = (d - 1) // 2
    core, tip = idx[(0, 1, 0, 0)], idx[(0, 0, 0, 1)]
    flat = [(r[0], tuple(r[2].items()), r[1], tuple(r[3].items()), r[4]) for r in rows]
    Q = list(Q)
    lam = 1
    prev = [0] * m
    Pn = [0] * (d + 1)
    for j in range(1, h + 1):
        cur = [0] * m
        q = Q[j - 1]
        for t, (Dd, dn, Du, up, bu) in enumerate(flat):
            s = bu * q - Du * prev[t]
            for a, w in up:
                s += w * prev[a]
            for a, w in dn:
                s += w * cur[a]
            v, rem = divmod(s, Dd)
            if rem:
                fac = Dd // gcd(rem, Dd)
                lam *= fac
                Q = [c * fac for c in Q]
                q = Q[j - 1]
                prev = [c * fac for c in prev]
                Pn = [c * fac for c in Pn]
                for a in range(t):
                    cur[a] *= fac
                v, rem = divmod(s * fac, Dd)
                if rem:
                    raise ArithmeticError("inexact division")
            cur[t] = v
        Pn[j] = n * cur[core] + cur[tip]
        Pn[d - j] = (n + 1) * Q[j] - (n * cur[comp[core]] + cur[comp[tip]])
        prev = cur
    Pn[d] = (n + 1) * Q[0]       # F_0 = 0 gives F_d = Q_0 1
    qh = Q[h]
    Fh = prev
    Fm = [qh - Fh[comp[t]] for t in range(m)]   # F_{h+1} = Q_h 1 - C F_h
    for t, (Dd, dn, Du, up, bu) in enumerate(flat):
        e = Dd * Fm[t] - sum(w * Fm[a] for a, w in dn) + Du * Fh[t] - sum(w * Fh[a] for a, w in up) - bu * qh
        if e:
            raise ArithmeticError("middle equation fails: Q is not a valid denominator")
    W = [(n + 1) * c for c in Q]
    return Pn, W, lam, Fh, Q


def taylor_shift_1(p):
    """Coefficients of p(1 + t), exact integers."""
    c = list(p)
    D = len(c) - 1
    for k in range(D):
        for j in range(D - 1, k - 1, -1):
            c[j] += c[j + 1]
    return c


def certify_gap(n, Pn, W):
    """PROOF STEP.  Phi_0 - P/W = G / (S W) with S = 1 + r + ... + r^(N-1), G = r^(N-1) W - S P.
    Checks: W(1+t) has positive coefficients; G(1+t) has zero constant term, all coefficients >= 0
    and one > 0.  Hence S, W > 0 and G > 0 for every t > 0, i.e. Phi_0(r) > Phi(r) for all r > 1."""
    N = 2 * n + 2
    G = [0] * (len(W) + N - 1)
    for j, (a, w) in enumerate(zip(Pn, W)):
        G[j + N - 1] += w
        if a:
            for k in range(N):
                G[j + k] -= a
    Ws = taylor_shift_1(W)
    Gs = taylor_shift_1(G)
    okW = all(c > 0 for c in Ws)
    okG = Gs[0] == 0 and all(c >= 0 for c in Gs) and any(c > 0 for c in Gs)
    return okW, okG, Gs


# ----------------------------------------------------------------------------- independent check, N <= 14

def solve_reduced_exact(chain, n, r):
    """Exact Fraction Gaussian elimination (sparse rows) of the reduced system at one rational r."""
    st, idx, rows, comp, blocks = chain
    m = len(st)
    A = []
    for t, (Dd, Du, dn, up, bu) in enumerate(rows):
        row = {t: Dd + r * Du}
        for q, w in dn.items():
            row[q] = row.get(q, 0) - w
        for q, w in up.items():
            row[q] = row.get(q, 0) - r * w
        A.append((row, r * bu))
    for c in range(m):
        piv = next(i for i in range(c, m) if A[i][0].get(c, 0) != 0)
        A[c], A[piv] = A[piv], A[c]
        rc, bc = A[c]
        pv = rc[c]
        rc = {k: v / pv for k, v in rc.items()}
        bc = bc / pv
        A[c] = (rc, bc)
        for i in range(m):
            if i != c:
                ri, bi = A[i]
                f = ri.get(c, 0)
                if f:
                    for k, v in rc.items():
                        nv = ri.get(k, 0) - f * v
                        if nv:
                            ri[k] = nv
                        else:
                            ri.pop(k, None)
                    A[i] = (ri, bi - f * bc)
    return [A[t][1] for t in range(m)]


def full_chain_check(n, chain, Pn, W, r):
    """Lift the exact reduced solution to all 2^N subsets of the raw graph ell_{2n+2} (built from
    its adjacency lists, independently of the reduced rates) and check every Bd first-step equation
    of the full chain exactly; compare the uniform single-mutant average with P(r)/W(r)."""
    st, idx, rows, comp, blocks = chain
    N = 2 * n + 2
    x = solve_reduced_exact(chain, n, r)
    A, B, ta, tb = list(range(n)), list(range(n, 2 * n)), 2 * n, 2 * n + 1
    adj = [set() for _ in range(N)]
    for u in range(2 * n):
        for v in range(2 * n):
            if u != v:
                adj[u].add(v)
    for u in A:
        adj[u].add(ta)
        adj[ta].add(u)
    for u in B:
        adj[u].add(tb)
        adj[tb].add(u)
    adj[ta].add(tb)
    adj[tb].add(ta)
    adj = [sorted(s) for s in adj]
    deg = [len(s) for s in adj]
    den = 1
    for v in x:
        den = den * v.denominator // gcd(den, v.denominator)
    xi = [int(v * den) for v in x]
    full = (1 << N) - 1
    val = [0] * (1 << N)
    for S in range(1 << N):
        i = sum((S >> u) & 1 for u in A)
        j = sum((S >> u) & 1 for u in B)
        a, b = (S >> ta) & 1, (S >> tb) & 1
        val[S] = 0 if S == 0 else den if S == full else xi[idx[canon(i, j, a, b)]]
    rn, rd = r.numerator, r.denominator
    lcm_deg = 1
    for g_ in deg:
        lcm_deg = lcm_deg * g_ // gcd(lcm_deg, g_)
    for S in range(1, full):
        acc = 0   # (expected one-step change of the fixation probability) * rd * lcm_deg * den
        for u in range(N):
            mu = (S >> u) & 1
            wu = (rn if mu else rd) * (lcm_deg // deg[u])
            for v in adj[u]:
                if ((S >> v) & 1) != mu:
                    S2 = S | (1 << v) if mu else S & ~(1 << v)
                    acc += wu * (val[S2] - val[S])
        if acc != 0:
            raise ArithmeticError("full-chain equation fails")
    avg = Fraction(sum(val[1 << u] for u in range(N)), N * den)
    Pv = sum(c * r ** k for k, c in enumerate(Pn))
    Wv = sum(c * r ** k for k, c in enumerate(W))
    if avg != Pv / Wv:
        raise ArithmeticError("uniform average differs from P/W")
    return avg


# ----------------------------------------------------------------------------- driver

def certify_order(N, keep=False):
    n = (N - 2) // 2
    chain = build_chain(n)
    st, idx, rows, comp, blocks = chain
    check_structure(n, st, rows, comp, blocks)
    t0 = time.perf_counter()
    last = None
    for attempt, (factor, seed) in enumerate(((1.06, 1), (1.20, 2), (1.40, 3))):
        try:
            Q, kp = propose_denominator(n, chain, factor, seed)
            t1 = time.perf_counter()
            Pn, W, lam, Fh, Qs = exact_numerator(n, chain, Q)
            break
        except (ArithmeticError, AssertionError) as e:
            last = e
            log(f"  N={N}: proposal attempt {attempt} rejected ({e}); retrying")
    else:
        raise RuntimeError(f"N={N}: no valid denominator found ({last})")
    t2 = time.perf_counter()
    okW, okG, Gs = certify_gap(n, Pn, W)
    t3 = time.perf_counter()
    if not (okW and okG):
        raise RuntimeError(f"N={N}: positivity certificate failed (W {okW}, gap {okG})")
    if N <= 14:
        for r in (Fraction(3, 2), Fraction(7, 3)):
            full_chain_check(n, chain, Pn, W, r)
    # Cross-check at a rational point with an independent exact solve (cheap for small N only).
    if N <= 16:
        r = Fraction(5, 4)
        x = solve_reduced_exact(chain, n, r)
        phi = (n * x[idx[(0, 1, 0, 0)]] + x[idx[(0, 0, 0, 1)]]) / (n + 1)
        Pv = sum(c * r ** k for k, c in enumerate(Pn))
        Wv = sum(c * r ** k for k, c in enumerate(W))
        if phi != Pv / Wv:
            raise RuntimeError(f"N={N}: point check failed")
    t4 = time.perf_counter()
    d = len(W) - 1
    log(f"N={N:3d} states={len(st):5d} deg={d:5d} coeff_bits={max(abs(c).bit_length() for c in W):6d} "
        f"primes={kp:4d} | propose {t1 - t0:6.1f}s  exact {t2 - t1:6.1f}s  positivity {t3 - t2:5.1f}s  "
        f"checks {t4 - t3:4.1f}s | min shifted gap coeff>0: {min(c for c in Gs if c > 0).bit_length()} bits")
    return (Pn, W) if keep else None


def main():
    start = time.perf_counter()
    if len(sys.argv) == 3 and sys.argv[1] == "--polynomials":
        N = int(sys.argv[2])
        assert N % 2 == 0 and 6 <= N <= N_MAX
        Pn, W = certify_order(N, keep=True)
        sys.set_int_max_str_digits(0)
        print(json.dumps({"order": N, "numerator": [str(c) for c in Pn], "denominator": [str(c) for c in W]}))
        return
    for N in range(6, N_MAX + 1, 2):
        certify_order(N)
    log(f"all even orders 6..{N_MAX} certified suppressors; total {time.perf_counter() - start:.1f}s")
    print(json.dumps({"interval": [str(N_MAX), str(N_MAX)]}))


if __name__ == "__main__":
    main()
