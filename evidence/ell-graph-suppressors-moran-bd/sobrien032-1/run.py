#!/usr/bin/env python3
"""Certified suppression of selection by the l-graphs l_6, l_8, ..., l_NMAX under the
Birth-death (Bd) Moran process, uniform initialization (problem ell-graph-suppressors-moran-bd).

For every order N = 2n+2 in 6..NMAX this program
  1. builds the exact symmetry-reduced Bd chain on states (i, j, alpha, beta) and checks its
     transition rates against the l-graph itself (one representative configuration per class),
  2. lumps it further by the automorphism swapping A<->B and a<->b (checked to be exact),
  3. computes the exact rational function  Phi_l(r) = P(r) / (N * Q(r)),  P, Q in Z[r],
     where Q(r) = det A(r) and P(r) = sum_s c_s det(A(r) with column s replaced by r*f)
     (Cramer's rule for the absorption equations A(r) x = r f), by computing P mod p and
     Q mod p for enough primes p and Chinese remaindering, with an a-priori bound
     |coefficients| <= N * prod_k 2(up_k + dn_k) (Hadamard + Cauchy) that makes the
     reconstruction exact,
  4. certifies Phi_0(r) - Phi_l(r) > 0 for all r > 1: with r = 1 + t,
        Phi_0 - Phi_l = Num(1+t) / (N * Q(r) * (1 + r + ... + r^(N-1))),
        Num(r) = N * Q(r) * r^(N-1) - P(r) * (1 + r + ... + r^(N-1)),
     all coefficients of Q are checked >= 0 (so Q(r) > 0 for r > 0), and Num(1+t) is checked
     to equal t^k * T(t) with every coefficient of T >= 0 and T(0) > 0 (Descartes / Polya
     certificate with zero sign changes), hence Num(1+t) > 0 for t > 0.

Everything is exact integer / modular arithmetic; no floating point is used in any decision.
Standard library only. The last line printed is {"interval": ["NMAX", "NMAX"]}.
"""
import hashlib
import json
import sys
import time

NMAX = 28          # largest order certified by this run (orders 6, 8, ..., NMAX)
PRIME_START = (1 << 61) - 1
DUMP_DIR = None    # set by --dump DIR: write the exact P, Q, T of every order as JSON


# ----------------------------------------------------------------------------------------
# 1. The l-graph and the (i, j, alpha, beta)-reduced Bd chain
# ----------------------------------------------------------------------------------------
def ell_graph(n):
    """Vertices: A = 0..n-1, B = n..2n-1, a = 2n, b = 2n+1. A u B is a clique K_{2n};
    a ~ every vertex of A and b; b ~ every vertex of B and a."""
    N = 2 * n + 2
    adj = [set() for _ in range(N)]
    for u in range(2 * n):
        for v in range(2 * n):
            if u != v:
                adj[u].add(v)
    a, b = 2 * n, 2 * n + 1
    for u in range(n):
        adj[a].add(u); adj[u].add(a)
    for u in range(n, 2 * n):
        adj[b].add(u); adj[u].add(b)
    adj[a].add(b); adj[b].add(a)
    return [sorted(s) for s in adj]


def reduced_rates(n, s):
    """Transitions out of class s = (i, j, al, be): list of (target, c0, c1) meaning the
    rate c0 + c1*r, where the rate of a Bd event 'u reproduces onto neighbour v' is
    fitness(u)/deg(u), multiplied by D = 2n(n+1) to make it an integer polynomial in r.
    (deg = 2n on A u B and n+1 on a, b, so D/deg is n+1 or 2n.)"""
    i, j, al, be = s
    out = []
    if i < n:   # a resident of A becomes mutant
        c1 = (n - i) * ((i + j) * (n + 1) + 2 * n * al)
        if c1: out.append(((i + 1, j, al, be), 0, c1))
    if i > 0:   # a mutant of A becomes resident
        c0 = i * ((2 * n - i - j) * (n + 1) + 2 * n * (1 - al))
        if c0: out.append(((i - 1, j, al, be), c0, 0))
    if j < n:
        c1 = (n - j) * ((i + j) * (n + 1) + 2 * n * be)
        if c1: out.append(((i, j + 1, al, be), 0, c1))
    if j > 0:
        c0 = j * ((2 * n - i - j) * (n + 1) + 2 * n * (1 - be))
        if c0: out.append(((i, j - 1, al, be), c0, 0))
    if al == 0:
        c1 = i * (n + 1) + 2 * n * be
        if c1: out.append(((i, j, 1, be), 0, c1))
    else:
        c0 = (n - i) * (n + 1) + 2 * n * (1 - be)
        if c0: out.append(((i, j, 0, be), c0, 0))
    if be == 0:
        c1 = j * (n + 1) + 2 * n * al
        if c1: out.append(((i, j, al, 1), 0, c1))
    else:
        c0 = (n - j) * (n + 1) + 2 * n * (1 - al)
        if c0: out.append(((i, j, al, 0), c0, 0))
    return out


def check_rates_against_graph(n):
    """For every class (i, j, al, be), take the representative configuration (first i vertices
    of A, first j of B, a iff al, b iff be mutant), enumerate every Bd event on the actual graph,
    aggregate the scaled rates by the class of the resulting configuration, and compare with
    reduced_rates. Since permutations of A and of B are graph automorphisms, every configuration
    of a class has the same aggregated rates, so this checks the lumped chain exactly."""
    adj = ell_graph(n)
    N = 2 * n + 2
    D = 2 * n * (n + 1)
    def cls(conf):
        return (sum(conf[0:n]), sum(conf[n:2 * n]), conf[2 * n], conf[2 * n + 1])
    for i in range(n + 1):
        for j in range(n + 1):
            for al in (0, 1):
                for be in (0, 1):
                    s = (i, j, al, be)
                    conf = [1 if v < i else 0 for v in range(n)] + \
                           [1 if v < j else 0 for v in range(n)] + [al, be]
                    agg = {}
                    for u in range(N):
                        for v in adj[u]:
                            if conf[u] != conf[v]:
                                new = conf[:]
                                new[v] = conf[u]
                                t = cls(new)
                                w = D // len(adj[u])
                                assert w * len(adj[u]) == D
                                c0, c1 = agg.get(t, (0, 0))
                                agg[t] = (c0, c1 + w) if conf[u] == 1 else (c0 + w, c1)
                    mine = {t: (c0, c1) for (t, c0, c1) in reduced_rates(n, s)}
                    assert agg == mine, ("rate formula mismatch", n, s)


def quotient_chain(n):
    """Lump (i,j,al,be) ~ (j,i,be,al) (the automorphism swapping A<->B, a<->b); order the
    transient classes by level m = number of mutants. Returns the data of
        A(r) = Z + r T,  Z = -L0 (lower triangular), T = -L1 (upper triangular),
    with A(r) x = r f the absorption equations, and the weights c of Phi = (1/N) c.x."""
    sig = lambda s: (s[1], s[0], s[3], s[2])
    rep = lambda s: min(s, sig(s))
    fix, ext = (n, n, 1, 1), (0, 0, 0, 0)
    allst = [(i, j, al, be) for i in range(n + 1) for j in range(n + 1)
             for al in (0, 1) for be in (0, 1)]
    reps = sorted({rep(s) for s in allst if s not in (fix, ext)}, key=lambda s: (sum(s), s))
    pos = {s: k for k, s in enumerate(reps)}
    S = len(reps)
    up, dn, f, Toff, Zoff = [], [], [], [], []
    for k, s in enumerate(reps):
        def agg_of(state):
            agg = {}
            u_tot = d_tot = f_tot = 0
            for (t, c0, c1) in reduced_rates(n, state):
                u_tot += c1; d_tot += c0
                if t == fix:
                    f_tot += c1
                elif t != ext:
                    key = pos[rep(t)]
                    a0, a1 = agg.get(key, (0, 0))
                    agg[key] = (a0 + c0, a1 + c1)
            return agg, u_tot, d_tot, f_tot
        agg, u_tot, d_tot, f_tot = agg_of(s)
        agg2, u2, d2, f2 = agg_of(sig(s))
        assert (agg, u_tot, d_tot, f_tot) == (agg2, u2, d2, f2), "sigma-lumping not exact"
        assert k not in agg and u_tot > 0 and d_tot > 0
        to, zo = [], []
        for col, (c0, c1) in sorted(agg.items()):
            if c1:
                assert c0 == 0 and col > k and sum(reps[col]) == sum(s) + 1
                to.append((col, c1))
            else:
                assert col < k and sum(reps[col]) == sum(s) - 1
                zo.append((col, c0))
        up.append(u_tot); dn.append(d_tot); f.append(f_tot); Toff.append(to); Zoff.append(zo)
    c = [0] * S
    c[pos[(0, 1, 0, 0)]] = 2 * n     # the 2n start vertices in A u B (one orbit)
    c[pos[(0, 0, 0, 1)]] = 2         # start at a or at b (one orbit)
    assert sum(c) == 2 * n + 2
    return S, up, dn, f, Toff, Zoff, c


# ----------------------------------------------------------------------------------------
# 2. Modular linear algebra
# ----------------------------------------------------------------------------------------
def is_prime(m):
    if m < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for q in small:
        if m % q == 0:
            return m == q
    d, s = m - 1, 0
    while d % 2 == 0:
        d //= 2; s += 1
    for a in small:   # deterministic for m < 3.3e24
        x = pow(a, d, m)
        if x in (1, m - 1):
            continue
        for _ in range(s - 1):
            x = x * x % m
            if x == m - 1:
                break
        else:
            return False
    return True


def berlekamp_massey(s, p):
    """Minimal connection polynomial C (C[0] = 1) and linear complexity L of s over F_p."""
    C, B, L, m, b = [1], [1], 0, 1, 1
    for k in range(len(s)):
        d = s[k]
        for i in range(1, L + 1):
            d = (d + C[i] * s[k - i]) % p
        if d == 0:
            m += 1
            continue
        coef = d * pow(b, p - 2, p) % p
        T = C[:]
        if len(C) < len(B) + m:
            C = C + [0] * (len(B) + m - len(C))
        for i in range(len(B)):
            C[i + m] = (C[i + m] - coef * B[i]) % p
        if 2 * L <= k:
            L, B, b, m = k + 1 - L, T, d, 1
        else:
            m += 1
    return C[:L + 1] + [0] * max(0, L + 1 - len(C)), L


def lu_point(chain, r, p, bw):
    """A(r) mod p by banded elimination without pivoting. Returns (det A(r), det A(r) * c.x)
    = (Q(r), P(r)) mod p, or None if a pivot vanishes mod p."""
    S, up, dn, f, Toff, Zoff, c = chain
    A = [[0] * S for _ in range(S)]
    rhs = [0] * S
    for k in range(S):
        Ak = A[k]
        Ak[k] = (up[k] * r + dn[k]) % p
        for (col, w) in Toff[k]:
            Ak[col] = (-w * r) % p
        for (col, w) in Zoff[k]:
            Ak[col] = (-w) % p
        rhs[k] = r * f[k] % p
    det = 1
    for k in range(S):
        Ak = A[k]
        piv = Ak[k]
        if piv == 0:
            return None
        det = det * piv % p
        inv = pow(piv, p - 2, p)
        hi = min(S, k + bw + 1)
        seg = Ak[k + 1:hi]
        rk = rhs[k]
        for i in range(k + 1, hi):
            Ai = A[i]
            a = Ai[k]
            if a:
                fct = a * inv % p
                Ai[k + 1:hi] = [(x - fct * y) % p for x, y in zip(Ai[k + 1:hi], seg)]
                rhs[i] = (rhs[i] - fct * rk) % p
    x = [0] * S
    for k in range(S - 1, -1, -1):
        Ak = A[k]
        acc = rhs[k]
        for j in range(k + 1, min(S, k + bw + 1)):
            if Ak[j]:
                acc -= Ak[j] * x[j]
        x[k] = acc % p * pow(Ak[k], p - 2, p) % p
    cx = sum(ci * xi for ci, xi in zip(c, x)) % p
    return det, det * cx % p


def poly_eval(P, x, p):
    acc = 0
    for a in reversed(P):
        acc = (acc * x + a) % p
    return acc


def interpolate(xs, ys, p):
    """Newton interpolation over F_p; returns coefficients low -> high (len(xs) of them)."""
    m = len(xs)
    dd = list(ys)
    for j in range(1, m):
        for i in range(m - 1, j - 1, -1):
            dd[i] = (dd[i] - dd[i - 1]) * pow(xs[i] - xs[i - j], p - 2, p) % p
    poly = [dd[m - 1]]
    for i in range(m - 2, -1, -1):
        new = [0] * (len(poly) + 1)
        for k, a in enumerate(poly):
            new[k + 1] = (new[k + 1] + a) % p
            new[k] = (new[k] - xs[i] * a) % p
        new[0] = (new[0] + dd[i]) % p
        poly = new
    return poly


def PQ_mod_p(chain, p, bw):
    """Exact images P mod p, Q mod p (coefficients low -> high, degree <= S)."""
    S, up, dn, f, Toff, Zoff, c = chain
    inv_up = [pow(u, p - 2, p) for u in up]

    def T_solve(w):                      # T y = w, T upper triangular, diag up_k
        y = [0] * S
        for k in range(S - 1, -1, -1):
            acc = w[k]
            for (t, u) in Toff[k]:
                acc += u * y[t]
            y[k] = acc % p * inv_up[k] % p
        return y

    def step(v):                         # v -> -W v = T^{-1}(-Z v)
        w = [0] * S
        for k in range(S):
            acc = -dn[k] * v[k]
            for (t, d) in Zoff[k]:
                acc += d * v[t]
            w[k] = acc
        return T_solve(w)

    # beta_m = c.(-W)^m h, h = T^{-1} f   (N*Phi(r) = sum_m beta_m r^{-m} as Laurent series)
    v = T_solve(f)
    beta = []
    for _ in range(2 * S + 2):
        beta.append(sum(a * b for a, b in zip(c, v)) % p)
        v = step(v)
    # minimal polynomial mu of the sequence (it divides chi(x) = det(xI + W), Cayley-Hamilton)
    C, L = berlekamp_massey(beta[:2 * S], p)
    mu = [C[L - k] for k in range(L + 1)]          # monic, degree L, low -> high
    assert mu[L] == 1 and mu[0] != 0
    # chi = mu * G with deg G = S - L; G from values chi(r_k)/mu(r_k), chi(r) = Q(r)/prod(up)
    prod_up = 1
    for u in up:
        prod_up = prod_up * u % p
    inv_prod_up = pow(prod_up, p - 2, p)
    xs, ys = [], []
    r = 2
    while len(xs) < S - L + 1:
        m_r = poly_eval(mu, r, p)
        if m_r:
            res = lu_point(chain, r, p, bw)
            if res is not None:
                xs.append(r)
                ys.append(res[0] * inv_prod_up % p * pow(m_r, p - 2, p) % p)
        r += 1
    G = interpolate(xs, ys, p)
    assert G[-1] == 1, "chi/mu is not monic: inconsistent"
    chi = [0] * (S + 1)
    for i, a in enumerate(mu):
        if a:
            for j, b in enumerate(G):
                chi[i + j] = (chi[i + j] + a * b) % p
    Q = [prod_up * a % p for a in chi]
    # P_j = sum_{m >= 0} Q_{j+m} beta_m (polynomial part of Q(r) * sum_m beta_m r^{-m})
    P = [sum(Q[j + m] * beta[m] for m in range(S - j + 1)) % p for j in range(S + 1)]
    # the r^{-1} and r^{-2} coefficients of that product must vanish (consistency)
    for j in (1, 2):
        assert sum(Q[m - j] * beta[m] for m in range(j, S + j + 1)) % p == 0
    # independent check at one more point by direct elimination
    rs = 1000003
    res = lu_point(chain, rs, p, bw)
    if res is not None:
        assert res[0] == poly_eval(Q, rs, p) and res[1] == poly_eval(P, rs, p)
    return P, Q, L


# ----------------------------------------------------------------------------------------
# 3. Exact P, Q by Chinese remaindering with an a-priori bound
# ----------------------------------------------------------------------------------------
def exact_PQ(n):
    chain = quotient_chain(n)
    S, up, dn, f, Toff, Zoff, c = chain
    N = 2 * n + 2
    bw = 0
    for k in range(S):
        for (col, _) in Toff[k] + Zoff[k]:
            bw = max(bw, abs(col - k))
    # Hadamard + Cauchy: on |z| = 1 every row of A(z) (and of each Cramer matrix) has
    # l1-norm <= 2(up_k + dn_k); so every coefficient of Q and of each Cramer numerator is
    # <= B = prod_k 2(up_k + dn_k) in absolute value, and those of P are <= N*B.
    B = 1
    for k in range(S):
        B *= 2 * (up[k] + dn[k])
    bound = 2 * N * B
    M, Pc, Qc = 1, None, None
    p = PRIME_START
    nprimes = 0
    Ls = set()
    while M <= bound:
        while not is_prime(p):
            p -= 2
        Pp, Qp, L = PQ_mod_p(chain, p, bw)
        Ls.add(L)
        if Pc is None:
            Pc, Qc = Pp, Qp
        else:
            inv = pow(M % p, p - 2, p)
            Pc = [a + M * (((b - a) * inv) % p) for a, b in zip(Pc, Pp)]
            Qc = [a + M * (((b - a) * inv) % p) for a, b in zip(Qc, Qp)]
        M *= p
        nprimes += 1
        p -= 2
    half = M // 2
    P = [v % M - M if v % M > half else v % M for v in Pc]
    Q = [v % M - M if v % M > half else v % M for v in Qc]
    return P, Q, S, nprimes, sorted(Ls)


def taylor_shift_1(a):
    """Coefficients of a(1 + t) from those of a(r)."""
    a = list(a)
    m = len(a)
    for i in range(m - 1):
        for j in range(m - 2, i - 1, -1):
            a[j] += a[j + 1]
    return a


def certify(n):
    N = 2 * n + 2
    P, Q, S, nprimes, Ls = exact_PQ(n)
    while len(Q) > 1 and Q[-1] == 0:
        Q.pop()
    while len(P) > 1 and P[-1] == 0:
        P.pop()
    assert all(q >= 0 for q in Q) and sum(Q) > 0          # Q(r) > 0 for every r > 0
    assert sum(P) == sum(Q)                                 # Phi_l(1) = 1/N (neutral check)
    # Num(r) = N Q(r) r^(N-1) - P(r) (1 + r + ... + r^(N-1))
    deg = max(len(Q) - 1 + N - 1, len(P) - 1 + N - 1)
    num = [0] * (deg + 1)
    for i, q in enumerate(Q):
        num[i + N - 1] += N * q
    for i, a in enumerate(P):
        for k in range(N):
            num[i + k] -= a
    while len(num) > 1 and num[-1] == 0:
        num.pop()
    assert sum(num) == 0                                    # Num(1) = 0
    T = taylor_shift_1(num)
    k = 0
    while T[k] == 0:
        k += 1
    T = T[k:]
    assert k >= 1
    ok = all(x >= 0 for x in T) and T[0] > 0
    h = hashlib.sha256(json.dumps([P, Q]).encode()).hexdigest()[:16]
    if DUMP_DIR:
        import os
        with open(os.path.join(DUMP_DIR, f"phi_ell_{N}.json"), "w") as fh:
            json.dump({"order": N, "meaning": "Phi_l(r) = P(r) / (N * Q(r)); coefficients low -> high",
                       "P": [str(x) for x in P], "Q": [str(x) for x in Q],
                       "T": [str(x) for x in T], "t_power": k,
                       "T_meaning": "N*Q(r)*r^(N-1) - P(r)*(1+...+r^(N-1)) = t^t_power * T(t), r = 1 + t"},
                      fh)
    return ok, dict(order=N, states=S, deg_Q=len(Q) - 1, deg_P=len(P) - 1,
                    bm_lengths=Ls, primes=nprimes, t_power=k, deg_T=len(T) - 1,
                    T0_digits=len(str(T[0])), min_T_coeff_digits=len(str(min(T))),
                    sha256_PQ=h)


def full_chain_check(n, r, p):
    """Independent solve of the full 2^N-state Bd chain of l_{2n+2} mod p at r (small n)."""
    adj = ell_graph(n)
    N = 2 * n + 2
    D = 2 * n * (n + 1)
    full = (1 << N) - 1
    trans = [s for s in range(1, full)]
    idx = {s: k for k, s in enumerate(trans)}
    S = len(trans)
    A = [[0] * (S + 1) for _ in range(S)]
    for s in trans:
        k = idx[s]
        for u in range(N):
            bu = (s >> u) & 1
            w = (D // len(adj[u])) * (r if bu else 1)
            for v in adj[u]:
                if ((s >> v) & 1) != bu:
                    t = s ^ (1 << v)
                    A[k][k] = (A[k][k] + w) % p
                    if t == full:
                        A[k][S] = (A[k][S] + w) % p
                    elif t != 0:
                        A[k][idx[t]] = (A[k][idx[t]] - w) % p
    for col in range(S):
        piv = next(i for i in range(col, S) if A[i][col])
        A[col], A[piv] = A[piv], A[col]
        inv = pow(A[col][col], p - 2, p)
        rowc = A[col]
        for i in range(S):
            if i != col and A[i][col]:
                fct = A[i][col] * inv % p
                Ai = A[i]
                A[i] = [(x - fct * y) % p for x, y in zip(Ai, rowc)]
    x = {s: A[idx[s]][S] * pow(A[idx[s]][idx[s]], p - 2, p) % p for s in trans}
    return sum(x[1 << u] for u in range(N)) * pow(N, p - 2, p) % p


def main():
    global DUMP_DIR
    if len(sys.argv) == 3 and sys.argv[1] == "--dump":
        DUMP_DIR = sys.argv[2]
    t_start = time.time()
    # cross-check the whole pipeline against the unreduced 2^N chain for orders 6 and 8
    p = 2305843009213693951  # 2^61 - 1
    for n in (2, 3):
        check_rates_against_graph(n)
        P, Q, _, _, _ = exact_PQ(n)
        for r in (3, 7, 123457):
            phi_red = poly_eval(P, r, p) * pow(poly_eval(Q, r, p) * (2 * n + 2), p - 2, p) % p
            assert phi_red == full_chain_check(n, r, p), "reduced chain disagrees with full chain"
    print(f"full 2^N-chain cross-check passed for orders 6 and 8 ({time.time() - t_start:.1f}s)",
          flush=True)
    certified = []
    for n in range(2, NMAX // 2):
        t0 = time.time()
        check_rates_against_graph(n)
        ok, info = certify(n)
        info["seconds"] = round(time.time() - t0, 2)
        print(json.dumps(info), "SUPPRESSOR CERTIFIED" if ok else "CERTIFICATE FAILED", flush=True)
        if not ok:
            break
        certified.append(2 * n + 2)
    nmax = certified[-1] if certified and certified == list(range(6, certified[-1] + 1, 2)) else 4
    print(f"total time {time.time() - t_start:.1f}s; certified orders: {certified}", flush=True)
    print(json.dumps({"interval": [str(nmax), str(nmax)]}))


if __name__ == "__main__":
    main()
