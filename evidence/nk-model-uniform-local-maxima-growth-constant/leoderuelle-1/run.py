#!/usr/bin/env python3
"""Certified growth constants of local fitness peaks in Kauffman's NK model.
Builds on xor2k-1 (PR #1409). Pure Python 3 stdlib; exact rational / integer verification."""
import json
import sys
import time
from fractions import Fraction as Fr
from math import comb, cos, factorial as fac, isqrt, lcm, pi

P = 420
ONE = 1 << P
SHIFT_H = 210
DEN_H = 1 << SHIFT_H


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def require(cond, what):
    if not cond:
        raise SystemExit("CERTIFICATE FAILED: " + what)


def fx(q):
    q = Fr(q)
    return (q.numerator << P) // q.denominator


def add(d, k, v):
    if v:
        d[k] = d.get(k, 0) + v


def solve(A, B):
    n = len(A)
    M = [A[i] + B[i] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda i: abs(M[i][c]))
        M[c], M[p] = M[p], M[c]
        piv = M[c][c]
        R = M[c] = [(v << P) // piv for v in M[c]]
        for i in range(n):
            f = M[i][c]
            if i != c and f:
                M[i] = [u - ((f * v) >> P) for u, v in zip(M[i], R)]
    return [r[n:] for r in M]


def mul(M, v):
    return [sum(a * b for a, b in zip(r, v)) >> P for r in M]


def power(M, steps):
    v = [ONE] * len(M)
    for _ in range(steps):
        w = mul(M, v)
        top = max(w, key=abs)
        v = [(a << P) // top for a in w]
    return v


def cheb(d):
    return [Fr(round((1 - cos(pi * i / d)) * 5 * 10 ** 9), 10 ** 10) for i in range(d + 1)]


# ---- A. K=2 uniform: (Tg)(x,y) = int_0^1 F3(x+y+z) g(y,z) dz ----
# 6 * F3B(t) = 3 - 9t + 9t^2 - 2t^3
F3B_6 = (3, -9, 9, -2)


def common_int(cL, cU, d):
    L = 1
    for m in range(2, d + 5):
        L = lcm(L, m)
    for b in range(d + 1):
        L = lcm(L, (b + 1) * (b + 2) * (b + 3) * (b + 4))
    C = [[comb(n, k) for k in range(n + 1)] for n in range(d + 5)]
    W = {}
    for c, o in ((cL, 0), (cU, 1)):
        G = {}
        for (a, b), v in c.items():
            for n in range(4):
                fn = v * F3B_6[n]
                Cn = C[n]
                for i in range(n + 1):
                    m = b + i + 1
                    q = fn * Cn[i] * (L // m)
                    if o and (i & 1):
                        q = -q
                    p, s = (a, m) if o else (m, a)
                    Cp = C[p]
                    for j in range(p + 1):
                        add(G, (n - i, s + j), -q * Cp[j] if (j & 1) else q * Cp[j])
        for (e, j), v in G.items():
            Ce = C[e]
            for i in range(e + 1):
                vi = v * Ce[i]
                rem = e - i
                if o:
                    Crem = C[rem]
                    for l in range(rem + 1):
                        add(W, (i, l + j), vi * Crem[l])
                else:
                    add(W, (i, rem + j), vi)
    return W, 6 * L


def flip_int(p, D):
    C = [[comb(n, k) for k in range(n + 1)] for n in range(D + 1)]
    r = {}
    for (a, b), c in p.items():
        Ca, Cb = C[a], C[b]
        for i in range(a + 1):
            ci = c * Ca[i]
            for j in range(b + 1):
                v = ci * Cb[j]
                add(r, (i, j), -v if ((i + j) & 1) else v)
    return r


def tri_int(terms, D):
    """Exact scaled triangle Bernstein coefficients: comb(D,i)*comb(D-i,j)*B_{i,j}."""
    C = [[comb(n, k) for k in range(n + 1)] for n in range(D + 1)]
    out = {}
    for (i, j, k), c in terms.items():
        m = D - i - j - k
        require(m >= 0 or c == 0, "degree")
        Cm = C[m]
        for a in range(m + 1):
            ca = c * Cm[a]
            Cma = C[m - a]
            ia = i + a
            for b in range(m - a + 1):
                add(out, (ia, j + b), ca * Cma[b])
    return out


def solve2(d):
    E = [(a, b) for a in range(d + 1) for b in range(d + 1 - a)]
    n, g = len(E), cheb(d)
    S = [(a, b, g[a] + g[b] + g[d - a - b]) for a, b in E]
    N = [(g[a] / w, g[b] / w) for a, b, w in S]
    pw = lambda q: [fx(q ** i) for i in range(d + 5)]
    V = [[(p[a] * q[b]) >> P for a, b in E] for p, q in ((pw(u), pw(v)) for u, v in N)]
    Vi = solve(V, [[ONE * (i == j) for j in range(n)] for i in range(n)])
    ViT, M = list(zip(*Vi)), []
    F3B = [Fr(1, 2), Fr(-3, 2), Fr(3, 2), Fr(-1, 3)]
    for part in (0, 1):
        for u, v in N:
            x, y = (1 - u, 1 - v) if part else (u, v)
            pL, pU = pw(1 - y), pw(y)
            mom = []
            for s, sg, p in ((x + y, 1, pL), (x + y + 1, -1, pU)):
                q = [fx(sum(F3B[k] * comb(k, i) * s ** (k - i) for k in range(i, 4)) * sg ** i) for i in range(4)]
                mom.append([sum(((q[i] * p[b + i + 1]) >> P) // (b + i + 1) for i in range(4)) for b in range(d + 1)])
            r = pw(abs(x + y - 1))
            for b in range(d + 1):
                mom[part][b] += (2 * part - 1) * r[b + 4] * 3 * fac(b) // fac(b + 4)
            M.append(mul(ViT, [(pU[a] * mom[0][b]) >> P for a, b in E]) +
                     mul(ViT, [(pL[a] * mom[1][b]) >> P for a, b in E]))
    h = power(M, 80)
    shift = P - SHIFT_H
    return [{e: c >> shift for e, c in zip(E, mul(Vi, v))} for v in (h[:n], h[n:])]


def certify2(d):
    t0 = time.time()
    c = solve2(d)
    t1 = time.time()
    W, W_DEN = common_int(c[0], c[1], d)
    D = d + 4
    lo_num = lo_den = hi_num = hi_den = None
    for part in (0, 1):
        Wp = flip_int(W, D) if part else W
        t = {(i, j, 0): v for (i, j), v in Wp.items()}
        for (a, b), v in c[part].items():
            num = v * 3 * W_DEN * fac(b)
            den = fac(b + 4)
            require(num % den == 0, "exact correction divisibility")
            q = num // den
            add(t, (0, a, b + 4), q if part else -q)
        BT = tri_int(t, D)
        BH = tri_int({(i, j, 0): v for (i, j), v in c[part].items()}, D)
        for i in range(D + 1):
            for j in range(D - i + 1):
                bh = BH.get((i, j), 0)
                bt = BT.get((i, j), 0)
                require(bh > 0, "K=2: h > 0")
                if lo_num is None or bt * lo_den < lo_num * bh:
                    lo_num, lo_den = bt, bh
                if hi_num is None or bt * hi_den > hi_num * bh:
                    hi_num, hi_den = bt, bh
    lo = Fr(lo_num, W_DEN * lo_den)
    hi = Fr(hi_num, W_DEN * hi_den)
    log(f"K=2 d={d}: solve={t1-t0:.2f}s check={time.time()-t1:.2f}s width={float(hi-lo):.3e}")
    return lo, hi


# ---- B. K=1 Gaussian: exact interval Schur complement (upper triangle only!) ----
def arctan_inv(q):
    s = sum(Fr((-1) ** k, (2 * k + 1) * q ** (2 * k + 1)) for k in range(100))
    return s, s + Fr(1, 201 * q ** 201)


def sqrt_up(q, bits):
    return Fr(isqrt((q.numerator << 2 * bits) // q.denominator) + 1, 1 << bits)


def iv_mul(al, ah, bl, bh):
    p = (al * bl, al * bh, ah * bl, ah * bh)
    return min(p), max(p)


def iv_div_pos(al, ah, bl, bh, scale):
    lo = (al * scale) // bh if al >= 0 else (al * scale) // bl
    hi = -((-ah * scale) // bl) if ah >= 0 else -((-ah * scale) // bh)
    return lo, hi


def certify_gauss(N, bits=200, u_pow=30, chol_bits=300):
    t0 = time.time()
    a, b = arctan_inv(5), arctan_inv(239)
    pi_l, pi_h = 16 * a[0] - 4 * b[1], 16 * a[1] - 4 * b[0]
    s2 = sqrt_up(1 / (2 * pi_l), bits)
    s = s2 - Fr(1, 1 << (bits - 1))
    require(s * s * 2 * pi_h <= 1 <= s2 * s2 * 2 * pi_l, "1/sqrt(2 pi)")
    phi = [Fr(1, 2)] + [Fr(0)] * (2 * N)
    v = s
    for k in range(1, 2 * N, 2):
        phi[k] = v / (1 << k)
        v *= -k
    A = [phi[i:i + N] for i in range(N)]
    M_dim = min(N, 80)
    Mf = [[fx(A[i][j] / fac(i)) for j in range(M_dim)] for i in range(M_dim)]
    wv = [ONE] * M_dim
    for _ in range(100):
        ww = [sum(x * y for x, y in zip(r, wv)) >> P for r in Mf]
        top = max(ww, key=abs)
        wv = [(x << P) // top for x in ww]
    w = [Fr(c, ONE) for c in wv] + [Fr(0)] * (N - M_dim)
    ray = (sum(x * y * z for x, r in zip(w, A) for y, z in zip(w, r)) /
           sum(fac(i) * x * x for i, x in enumerate(w)))
    U10 = 10 ** u_pow
    u0 = Fr(int(ray * U10) + 100, U10)
    # Exact congruence scaling R = diag(2^{-rs[i]}) > 0 so H = S * R * (u0*D - A) * R is O(S)
    rs = [fac(i).bit_length() // 2 for i in range(N)]
    S = 1 << chol_bits
    L = [[0] * N for _ in range(N)]
    U = [[0] * N for _ in range(N)]
    for i in range(N):
        for j in range(i, N):
            q = (u0 * fac(i) if i == j else 0) - A[i][j]
            num = q.numerator * S
            den = q.denominator << (rs[i] + rs[j])
            lo = num // den
            hi = lo + (1 if num % den else 0)
            L[i][j] = lo
            U[i][j] = hi
    # Upper-triangle-only exact interval Schur complement: reads L[k][i], U[k][i], L[k][j], U[k][j] for k < i <= j!
    for k in range(N):
        Lk, Uk = L[k], U[k]
        pkl, pkh = Lk[k], Uk[k]
        require(pkl > 0, f"Gaussian: positive Schur pivot at k={k}")
        for i in range(k + 1, N):
            lik, uik = Lk[i], Uk[i]
            if lik == 0 and uik == 0:
                continue
            ql_i, qh_i = iv_div_pos(lik, uik, pkl, pkh, S)
            Li, Ui = L[i], U[i]
            for j in range(i, N):
                ljk, ujk = Lk[j], Uk[j]
                if ljk == 0 and ujk == 0:
                    continue
                ml, mh = iv_mul(ql_i, qh_i, ljk, ujk)
                sl = ml // S
                sh = -((-mh) // S)
                Li[j] -= sh
                Ui[j] -= sl
    k = N | 1
    tail = sqrt_up(Fr(4, 3 * (1 << k)) / (2 * pi_l * k), 300)
    lo_f, hi_f = ray - (s2 - s), u0 + (s2 - s) + tail
    log(f"Gauss N={N}: {time.time()-t0:.2f}s width={float(hi_f-lo_f):.3e} tail={float(tail):.3e} diff={float(u0-ray):.3e}")
    return lo_f, hi_f


# ---- C. K=1 uniform ----
def T1(h):
    m = [sum(c / (b + k + 1) for b, c in enumerate(h)) for k in range(3)]
    out = [2 * m[1] - m[0] - m[2] / 2, 2 * m[0] - m[1], -m[0] / 2] + [Fr(0)] * len(h)
    for b, c in enumerate(h):
        for i in range(b + 4):
            out[i] += c * Fr(2 * fac(b), fac(b + 3)) * comb(b + 3, i) * (-1) ** i
    return out


def certify1(d):
    t0 = time.time()
    X = cheb(d)
    img = [T1([Fr(i == j) for i in range(d + 1)]) for j in range(d + 1)]
    M = solve([[fx(x ** j) for j in range(d + 1)] for x in X],
              [[fx(sum(c * x ** i for i, c in enumerate(p))) for p in img] for x in X])
    h = [Fr(c, ONE) for c in power(M, 80)]
    s = 1 if h[0] > 0 else -1
    BH, BT = ([sum(s * p[i] * Fr(comb(k, i), comb(d + 3, i)) for i in range(min(k + 1, len(p))))
               for k in range(d + 4)] for p in (h, T1(h)))
    require(min(BH) > 0, "K=1: h > 0")
    q = [a / b for a, b in zip(BT, BH)]
    log(f"K=1 d={d}: {time.time()-t0:.2f}s width={float(max(q)-min(q)):.3e}")
    return min(q), max(q)


def det_sign(k):
    z, R = k / 2, []

    def f(m):
        g, m = (1, m) if m >= 0 else (-1, m + 6)
        return g * sum((-1) ** n * z ** (6 * n + m) / fac(6 * n + m) for n in range(30))
    for j in (0, 2, 4):
        o1, o2 = f(j - 4), f(j - 5)
        R.append((f(j - 2), 2 * o1 + k * o2, 2 * f(j) + k * f(j - 1) - 2 * k * o1))
    (a, b, c), (d, e, g), (p, q, r) = R
    D = a * (e * r - g * q) - b * (d * r - g * p) + c * (d * q - e * p)
    require(abs(D) > Fr(1, 10 ** 90), "determinant sign")
    return D > 0


def cbrt(q):
    k = Fr(float(q) ** (1 / 3))
    for _ in range(4):
        k = Fr(round((k - (k ** 3 - q) / (3 * k * k)) * 10 ** 55), 10 ** 55)
    return k


def dec(lo, hi, n):
    a, b = lo * 10 ** n // 1, -(-hi * 10 ** n // 1)
    require(0 < a < b < 10 ** n, "decimal range")
    return ["0." + str(v).rjust(n, "0") for v in (a, b)]


def main():
    i1 = dec(*certify1(34), 36)
    log("uniform K=1", i1)
    l, u, e = Fr(i1[0]), Fr(i1[1]), Fr(1, 10 ** 53)
    ka, kb = cbrt(2 / u) + e, cbrt(2 / l) - e
    require(0 < ka < kb < 4 and 2 / ka ** 3 <= u and 2 / kb ** 3 >= l, "kappa range")
    require(det_sign(ka) != det_sign(kb), "Delta changes sign")
    ig = dec(*certify_gauss(160, 200, 30, 300), 26)
    log("Gaussian K=1", ig)
    i2 = dec(*certify2(DEG), 24)
    log("uniform K=2", i2)
    for iv, w in ((i1, 12), (ig, 6), (i2, 6)):
        require(Fr(iv[1]) - Fr(iv[0]) <= Fr(1, 10 ** w), "width")
    print(json.dumps({"uniform_K1": i1, "gaussian_K1": ig, "uniform_K2": i2}))
    print(json.dumps({"interval": i2}))


DEG = 24
if __name__ == "__main__":
    main()
