#!/usr/bin/env python3
"""Certified growth constants of local fitness peaks in the NK model (proofs: README.md).
A: K=2 uniform (main claim, last line).  B: K=1 Gaussian.  C: K=1 uniform, with a check of its closed form.
Test functions come from untrusted fixed-point arithmetic; every bound is then checked in exact rationals."""
import json
import sys
from fractions import Fraction as Fr
from math import comb, cos, factorial as fac, isqrt, pi

P = 320                                   # fixed-point precision of the untrusted part
ONE = 1 << P


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def require(cond, what):                  # not an assert: also active under python -O
    if not cond:
        raise SystemExit("CERTIFICATE FAILED: " + what)


def fx(q):
    q = Fr(q)
    return (q.numerator << P) // q.denominator


def add(d, k, v):
    d[k] = d.get(k, 0) + v


def solve(A, B):                          # untrusted: X with A X = B
    n = len(A)
    M = [A[i] + B[i] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda i: abs(M[i][c]))
        M[c], M[p] = M[p], M[c]
        R = M[c] = [(v << P) // M[c][c] for v in M[c]]
        for i in range(n):
            f = M[i][c]
            if i != c and f:
                M[i] = [u - ((f * v) >> P) for u, v in zip(M[i], R)]
    return [r[n:] for r in M]


def mul(M, v):
    return [sum(a * b for a, b in zip(r, v)) >> P for r in M]


def power(M, steps):                      # untrusted: dominant eigenvector
    v = [ONE] * len(M)
    for _ in range(steps):
        w = mul(M, v)
        top = max(w, key=abs)
        v = [(a << P) // top for a in w]
    return v


def cheb(d):
    return [Fr(round((1 - cos(pi * i / d)) * 5 * 10 ** 5), 10 ** 6) for i in range(d + 1)]


# ---- A. K=2 uniform: (Tg)(x,y) = int_0^1 F3(x+y+z) g(y,z) dz.  h = sum cL[a,b] x^a y^b on L = {x+y<=1},
# h = sum cU[a,b] (1-x)^a (1-y)^b on U = {x+y>=1}.  F3B: coefficients of the middle piece of F3.
F3B = [Fr(1, 2), Fr(-3, 2), Fr(3, 2), Fr(-1, 3)]


def common(cL, cU):                       # W(x,y) = int_0^1 F3B(x+y+z) h(y,z) dz as a polynomial in x, y
    W = {}
    for c, o in ((cL, 0), (cU, 1)):       # o=1: substitute z = 1-Z, so that t = (x+y+1) - Z, 0 <= Z <= y
        G = {}                            # {(e, j): c} meaning c * (x+y+o)^e * y^j
        for (a, b), v in c.items():
            for n in range(4):
                for i in range(n + 1):
                    m = b + i + 1         # int z^(b+i) = (1-y)^m/m (o=0) or y^m/m (o=1)
                    q = v * F3B[n] * comb(n, i) * (-1) ** (o * i) / m
                    p, s = (a, m) if o else (m, a)
                    for j in range(p + 1):
                        add(G, (n - i, s + j), q * comb(p, j) * (-1) ** j)
        for (e, j), v in G.items():
            for i in range(e + 1):
                for l in range(e - i + 1):
                    if o or l == e - i:
                        add(W, (i, l + j), v * comb(e, i) * comb(e - i, l))
    return W


def flip(p):                              # rewrite a polynomial in x, y in terms of 1-x, 1-y
    r = {}
    for (a, b), c in p.items():
        for i in range(a + 1):
            for j in range(b + 1):
                add(r, (i, j), c * comb(a, i) * comb(b, j) * (-1) ** (i + j))
    return r


def tri(terms, D):                        # Bernstein coefficients of sum c u^i v^j r^k, u+v+r = 1
    out = {}
    for (i, j, k), c in terms.items():
        m = D - i - j - k
        require(m >= 0 or c == 0, "degree")
        for a in range(m + 1):
            for b in range(m - a + 1):
                add(out, (i + a, j + b), c * comb(m, a) * comb(m - a, b))
    return {(i, j): out.get((i, j), Fr(0)) / (comb(D, i) * comb(D - i, j))
            for i in range(D + 1) for j in range(D - i + 1)}


def solve2(d):                            # untrusted: collocation for T h = lambda h, degree d on L and U
    E = [(a, b) for a in range(d + 1) for b in range(d + 1 - a)]
    n, g = len(E), cheb(d)
    S = [(a, b, g[a] + g[b] + g[d - a - b]) for a, b in E]
    N = [(g[a] / w, g[b] / w) for a, b, w in S]
    pw = lambda q: [fx(q ** i) for i in range(d + 5)]
    V = [[(p[a] * q[b]) >> P for a, b in E] for p, q in ((pw(u), pw(v)) for u, v in N)]
    Vi = solve(V, [[ONE * (i == j) for j in range(n)] for i in range(n)])
    ViT, M = list(zip(*Vi)), []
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
    h = power(M, 40)
    return [{e: Fr(c >> 160, 1 << 160) for e, c in zip(E, mul(Vi, v))} for v in (h[:n], h[n:])]


def certify2(d):
    c = solve2(d)
    W, q = common(*c), []
    for part in (0, 1):                   # barycentric (x, y, 1-x-y) on L, (1-x, 1-y, x+y-1) on U
        t = {(i, j, 0): v for (i, j), v in (flip(W) if part else W).items()}
        for (a, b), v in c[part].items():  # correction from F3 - F3B = (t-1)^3/2 on [0,1], (t-2)^3/2 on [2,3]
            add(t, (0, a, b + 4), (2 * part - 1) * v * Fr(3 * fac(b), fac(b + 4)))
        BT, BH = tri(t, d + 4), tri({(i, j, 0): v for (i, j), v in c[part].items()}, d + 4)
        require(min(BH.values()) > 0, "K=2: h > 0")
        q += [BT[k] / BH[k] for k in BH]
    return min(q), max(q)                 # lo*h <= T h <= hi*h pointwise


# ---- B. K=1 Gaussian: Hermite matrix M_ij = 2^-(i+j) Phi^(i+j)(0) / sqrt(i! j!)
def arctan_inv(q):                        # enclosure of atan(1/q)
    s = sum(Fr((-1) ** k, (2 * k + 1) * q ** (2 * k + 1)) for k in range(100))
    return s, s + Fr(1, 201 * q ** 201)


def sqrt_up(q, bits):
    return Fr(isqrt((q.numerator << 2 * bits) // q.denominator) + 1, 1 << bits)


def certify_gauss(N):
    a, b = arctan_inv(5), arctan_inv(239)
    pl, ph = 16 * a[0] - 4 * b[1], 16 * a[1] - 4 * b[0]
    s2 = sqrt_up(1 / (2 * pl), 90)        # 1/sqrt(2 pi) lies in [s, s2]
    s = s2 - Fr(1, 1 << 89)
    require(s * s * 2 * ph <= 1 <= s2 * s2 * 2 * pl, "1/sqrt(2 pi)")
    phi = [Fr(1, 2)] + [Fr(0)] * (2 * N)  # Phi^(k)(0)/2^k with 1/sqrt(2 pi) replaced by s
    v = s
    for k in range(1, 2 * N, 2):
        phi[k] = v / 2 ** k
        v *= -k
    A = [phi[i:i + N] for i in range(N)]
    w = [Fr(c, ONE) for c in power([[fx(z / fac(i)) for z in r] for i, r in enumerate(A)], 60)]
    ray = (sum(x * y * z for x, r in zip(w, A) for y, z in zip(w, r)) /
           sum(fac(i) * x * x for i, x in enumerate(w)))
    u0 = Fr(int(ray * 10 ** 22) + 100, 10 ** 22)
    sc = 10 ** 22 * 2 ** (90 + 2 * N)     # sc*(u0*diag(i!) - A) is an integer matrix: test positive definiteness
    B = [[((u0 * fac(i) if i == j else 0) - A[i][j]) * sc for j in range(N)] for i in range(N)]
    require(all(z.denominator == 1 for r in B for z in r), "integrality")
    B, prev = [[int(z) for z in r] for r in B], 1
    for c in range(N):                    # Bareiss: the pivots are the leading principal minors
        C = B[c]
        p = C[c]
        require(p > 0, "Gaussian: positive leading minors")
        for i in range(c + 1, N):
            B[i][i:] = [(p * x - C[i] * y) // prev for x, y in zip(B[i][i:], C[i:])]
        prev = p
    k = N | 1                             # Hilbert-Schmidt norm of the entries outside the N x N block
    tail = sqrt_up(Fr(4, 3 * 2 ** k) / (2 * pl * k), 200)
    return ray - (s2 - s), u0 + (s2 - s) + tail


# ---- C. K=1 uniform: (Th)(x) = int_0^1 F2(x+y) h(y) dy, F2 = -t^2/2+2t-1 on [1,2], F2 minus this = (t-1)^2 on [0,1]
def T1(h):
    m = [sum(c / (b + k + 1) for b, c in enumerate(h)) for k in range(3)]
    out = [2 * m[1] - m[0] - m[2] / 2, 2 * m[0] - m[1], -m[0] / 2] + [Fr(0)] * len(h)
    for b, c in enumerate(h):
        for i in range(b + 4):
            out[i] += c * Fr(2 * fac(b), fac(b + 3)) * comb(b + 3, i) * (-1) ** i
    return out


def certify1(d):
    X = cheb(d)
    img = [T1([Fr(i == j) for i in range(d + 1)]) for j in range(d + 1)]
    M = solve([[fx(x ** j) for j in range(d + 1)] for x in X],
              [[fx(sum(c * x ** i for i, c in enumerate(p))) for p in img] for x in X])
    h = [Fr(c, ONE) for c in power(M, 60)]
    s = 1 if h[0] > 0 else -1
    BH, BT = ([sum(s * p[i] * Fr(comb(k, i), comb(d + 3, i)) for i in range(min(k + 1, len(p))))
               for k in range(d + 4)] for p in (h, T1(h)))
    require(min(BH) > 0, "K=1: h > 0")
    q = [a / b for a, b in zip(BT, BH)]
    return min(q), max(q)


def det_sign(k):                          # certified sign of the 3x3 determinant Delta(kappa) of README, 0 < kappa < 4
    z, R = k / 2, []

    def f(m):                             # r-th derivative of c_j, m = 2j-r (mod 6 with a sign)
        g, m = (1, m) if m >= 0 else (-1, m + 6)
        return g * sum((-1) ** n * z ** (6 * n + m) / fac(6 * n + m) for n in range(30))
    for j in (0, 2, 4):
        o1, o2 = f(j - 4), f(j - 5)
        R.append((f(j - 2), 2 * o1 + k * o2, 2 * f(j) + k * f(j - 1) - 2 * k * o1))
    (a, b, c), (d, e, g), (p, q, r) = R
    D = a * (e * r - g * q) - b * (d * r - g * p) + c * (d * q - e * p)
    require(abs(D) > Fr(1, 10 ** 90), "determinant sign")  # series truncation changes D by less than 1e-90
    return D > 0


def cbrt(q):                              # untrusted: q^(1/3) to about 40 digits
    k = Fr(float(q) ** (1 / 3))
    for _ in range(3):
        k = Fr(round((k - (k ** 3 - q) / (3 * k * k)) * 10 ** 40), 10 ** 40)
    return k


def dec(lo, hi, n):                       # outward rounding to n decimals
    a, b = lo * 10 ** n // 1, -(-hi * 10 ** n // 1)
    require(0 < a < b < 10 ** n, "decimal range")
    return ["0." + str(v).rjust(n, "0") for v in (a, b)]


def main():
    i1 = dec(*certify1(22), 24)
    log("uniform K=1", i1)
    # closed form lambda = 2/kappa^3: Delta has a zero between ka and kb, hence a root lambda in the enclosure
    l, u, e = Fr(i1[0]), Fr(i1[1]), Fr(1, 10 ** 38)
    ka, kb = cbrt(2 / u) + e, cbrt(2 / l) - e
    require(0 < ka < kb < 4 and 2 / ka ** 3 <= u and 2 / kb ** 3 >= l, "kappa range")
    require(det_sign(ka) != det_sign(kb), "Delta changes sign")
    ig = dec(*certify_gauss(80), 18)
    log("Gaussian K=1", ig)
    i2 = dec(*certify2(DEG), 15)
    log("uniform K=2", i2)
    for iv, w in ((i1, 12), (ig, 6), (i2, 6)):
        require(Fr(iv[1]) - Fr(iv[0]) <= Fr(1, 10 ** w), "width")
    print(json.dumps({"uniform_K1": i1, "gaussian_K1": ig, "uniform_K2": i2}))
    print(json.dumps({"interval": i2}))


DEG = 16
if __name__ == "__main__":
    main()
