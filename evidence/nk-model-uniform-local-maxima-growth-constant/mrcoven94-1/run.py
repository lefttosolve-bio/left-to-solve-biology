"""Integer certificates for the uniform adjacent NK model, K=2.

The packed data at the end are untrusted trial parameters. The certificate
does not require the software used to find them. See README for the bounds.
"""

import json
from base64 import b85decode
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, lcm
from operator import mul


@cache
def tables(d):
    return [[comb(j, i) for j in range(i, d + 1)] for i in range(d + 1)]


def flip(a):
    n = len(a)
    return [
        (-1) ** i * sum(map(int.__mul__, a[i:], c)) for i, c in enumerate(tables(n - 1))
    ]


def zero(d):
    return [[0] * (d + 1 - i) for i in range(d + 1)]


@cache
def scale(d):
    return 18 * lcm(*[j * (j - 1) * (j - 2) * (j - 3) for j in range(4, d + 1)])


@cache
def kernel(d):
    L = scale(d) * 81
    return L, [-L // (27 * j * (j - 1) * (j - 2) * (j - 3)) for j in range(4, d + 1)]


def applyc(a, approx=False):
    d = len(a) + 3
    _, m = kernel(d)
    p = zero(d)
    for i, row in enumerate(a):
        if approx:
            p[i] = [0] * 4 + [
                v // (-27 * j * (j - 1) * (j - 2) * (j - 3))
                for j, v in enumerate(row, 4)
            ]
        else:
            p[i] = [0] * 4 + list(map(mul, row, m))
    b = zero(d)
    for n in range(4, d + 1):
        diag = [p[n - j][j] * (-1) ** j for j in range(n + 1)]
        for k, c in enumerate(tables(n)):
            b[k][n - k] = sum(map(mul, diag[k:], c))
    # subtract degree 3 jet of primitive at Z=-1, evaluated at Z=-X-Y
    for i, row in enumerate(p[:-4]):
        for k in range(4):
            v = -sum(map(mul, row[k:], bottom(len(row), k)))
            for j in range(k + 1):
                for l in range(k + 1 - j):
                    b[j][i + l] += v * comb(k, j) * comb(k - j, l) * (-1) ** (j + l)
    return b


@cache
def bottom(n, k):
    return [comb(j, k) * (-1) ** (j - k) for j in range(k, n)]


def transfer(h, approx=False):
    """Exact scaled T by default. Rounding is used only to generate candidates."""
    d = len(h[0]) + 3
    a, b = [applyc(t, approx) for t in h]

    def moments(u, v):
        # coefficient at (X+1)^(3-i), i=0..3
        def lower(w, i):
            r = [0] * (d - 2 + i)
            for k in range(3 - i, d + 1):
                f = comb(k, 3 - i) * (-1) ** (k - 3 + i)
                for j, v0 in enumerate(w[k]):
                    r[j] += v0 * f
            return r

        return [
            [
                factorial(3 - i)
                * factorial(i)
                * 3 ** (3 - i)
                * (x + (-1) ** i * y)
                // 3
                for x, y in zip(lower(u, i), flip(lower(v, i)))
            ]
            for i in range(4)
        ]

    ma, mb = moments(a, b), moments(b, a)
    for u, M, sg in [(a, ma, 1), (b, mb, -1)]:
        if sg == -1:
            for row in u:
                for j, z in enumerate(row):
                    row[j] = -z
        for i, r in enumerate([1, 3, 3, -2]):
            for k in range(i + 1):
                for l in range(k + 1):
                    coef = sg * r * comb(i, k) * comb(k, l)
                    for j, z in enumerate(M[i - k]):
                        u[l][j] += coef * z // (6 * 3**k)
        if sg == -1:
            for j, z in enumerate(M[0]):
                u[0][j] += z
    return (a, b), 1 if approx else kernel(d)[0]


def swap(a):
    return [[r[i] for r in a[: len(a) - i]] for i in range(len(a))]


def shift(a):
    return [flip([(-1) ** k * x for k, x in enumerate(r)]) for r in a]


def duffy(a):
    # x=tu, y=t(1-u)
    b = swap(shift(swap(shift(a))))
    out = []
    for n in range(len(a)):
        # sum b[i,n-i] u^i (1-u)^(n-i)
        v = flip([(-1) ** j * b[n - j][j] for j in range(n + 1)])
        out.append([x * 3**n for x in v[::-1]])
    return out


def duff(h):
    return [duffy(a) for a in h]


def jduff(h):
    return [[flip(r) for r in a] for a in h]


def weights(h):
    """Integrate against every t^i u^j, with the Jacobian t included."""
    d = len(h[0]) - 1
    L = lcm(*range(1, 2 * d + 3))
    w = [L // i for i in range(1, 2 * d + 3)]
    r = []
    for a in h:
        p = [
            [sum(map(mul, w[k : k + len(row)], row)) for k in range(d + 1)] for row in a
        ]
        q = list(zip(*p))
        r.append(
            [
                [sum(map(mul, w[i + 1 : i + d + 2], col)) for col in q[: i + 1]]
                for i in range(d + 1)
            ]
        )
    return r, L * L


def dot(h, W):
    b, L = W
    return Q(
        sum(sum(map(mul, row, col)) for a, c in zip(h, b) for row, col in zip(a, c)), L
    )


def reduce1(a):
    """Strip one degree by rounded triangle projection, trial search only."""
    n = len(a) - 1
    b = [r.pop() for r in a]
    a.pop()
    c = []
    for m in range(n - 1, -1, -1):
        # X(1-X)+2, -2(X+1)(Y+1), Y(1-Y)+2
        out = []
        for i in range(m + 1):
            j = m - i
            v = (i + 1) * (i - 2 * j) * b[i + 1] + (j + 1) * (j - 2 * i) * b[i]
            if m < n - 1:
                v += 2 * (
                    (i + 2) * (i + 1) * c[i + 2]
                    - (i + 1) * (j + 1) * c[i + 1]
                    + (j + 2) * (j + 1) * c[i]
                )
            v = -v // ((n - m) * (n + m + 2))
            out.append(v)
            a[i][j] -= v
        c, b = b, out


def trial_step(h, d):
    t, _ = transfer(h, True)
    for a in t:
        while len(a) > d + 1:
            reduce1(a)
        for row in a:
            for i, v in enumerate(row):
                row[i] = v * 8 // 5
    return t


def generate(d, n, k, p, data):
    h = [[[10**p]]] * 2
    seq = []
    for j in range(n - k):
        h = trial_step(h, d)
        if j >= n - 2 * k:
            seq.append([x for a in h for row in a for x in row])
    grid = list(zip(*seq))
    for a, b, rs, ims in data:
        hs = []
        for q in [rs, ims] if b else [rs]:
            xs = iter((sum(map(mul, w, q)) + 10**p // 2) // 10**p for w in grid)
            hs.append(
                [
                    [[next(xs) for j in range(d + 1 - i)] for i in range(d + 1)]
                    for r in range(2)
                ]
            )
        yield (d, 90, a, b), hs


def bern(a):
    b = swap(shift(swap(shift(a))))
    d = len(a) - 1
    return [
        sum(
            comb(i, k)
            * comb(j, l)
            * factorial(k)
            * factorial(l)
            * factorial(d - k - l)
            * 3 ** (k + l)
            * b[k][l]
            for k in range(i + 1)
            for l in range(j + 1)
        )
        for i in range(d + 1)
        for j in range(d + 1 - i)
    ]


def coarse():
    h = [[[10**18]]] * 2
    for _ in range(13):
        h = trial_step(h, 10)
    v, L = transfer(h)
    for a, b in zip(h, v):
        assert min(bern(a)) > 0
        for i, row in enumerate(b):
            for j, x in enumerate(row):
                row[j] = 100000 * x - (62243 * L * a[i][j] if i + j <= 10 else 0)
        assert min(bern(b)) > 0


def build(seed):
    d, p, a, _, values, _ = seed
    t = 10**p
    stream = iter(values)
    h = [zero(d), zero(d)]
    for r, w in enumerate(h):
        for row in w[:4]:
            for j in range(len(row)):
                row[j] = next(stream)
        # The differentiated equation is triangular by total degree.
        for n in range(d - 3):
            diag = [w[n - j][j] * (-1) ** j for j in range(n + 1)]
            for k, c in enumerate(tables(n)):
                f = sum(map(mul, diag[k:], c))
                den = 27 * (k + 1) * (k + 2) * (k + 3) * (k + 4) * a
                w[k + 4][n - k] = ((2 * r - 1) * t * f + den // 2) // den
    return [h]


def residual(seed, hs):
    """Return the real components of T v - z v and their common denominator."""
    d, p, a, b, *_ = seed
    t = 10**p
    out = []
    for k, h in enumerate(hs):
        v, L = transfer(h)
        for r, u in enumerate(v):
            for i, row in enumerate(u):
                for j, x in enumerate(row):
                    y = a * h[r][i][j] if i + j <= d else 0
                    if b and i + j <= d:
                        y += (2 * k - 1) * b * hs[1 - k][r][i][j]
                    row[j] = x * t - L * y
        out.append(v)
    return out, L * t * t


def gram(v, scale):
    a = []
    for j, h in enumerate(v):
        u = weights(h)
        a.append([dot(x, u) / scale**2 for x in v[: j + 1]])
    return [[a[max(i, j)][min(i, j)] for i in range(len(a))] for j in range(len(a))]


def trsolve(G, B):
    # one fraction-free factorization
    n = len(G)
    L = lcm(*(x.denominator for r in G + B for x in r))
    rows = [[int(x * L) for x in g + b] for g, b in zip(G, B)]
    # Bareiss elimination, initial pivot divisor 1
    u = 1
    for k, r in enumerate(rows):
        p = r[k]
        assert p > 0
        for i, s in enumerate(rows):
            if i != k:
                x = s[k]
                rows[i] = [(p * y - x * z) // u for y, z in zip(s, r)]
        u = p
    assert all(
        sum(G[i][k] * rows[k][n + j] for k in range(n)) == u * B[i][j]
        for i in range(n)
        for j in range(n)
    )
    return Q(sum(r[n + i] for i, r in enumerate(rows)), u)


H = Q(109424921, 653837184)
m = Q(62243, 100000)


def unpack(s):
    data = b85decode("".join(s.split()))
    out = []
    i = 0
    while i < len(data):
        n = data[i]
        x = int.from_bytes(data[i + 1 : i + 1 + n])
        out.append((-1 if x % 2 else 1) * (x // 2))
        i += 1 + n
    assert i == len(data)
    return out


def fixed(n, d):
    return (
        ("-" if n < 0 else "")
        + str(abs(n) // 10**d)
        + "."
        + str(abs(n) % 10**d).zfill(d)
    )


def perron():
    seed = (D, PREC, ZERO, 0, EDGE, [])
    hs = build(seed)
    es, L = residual(seed, hs)
    h = duff(hs[0])
    e = duff(es[0])
    jh = jduff(h)
    t = 10**PREC
    w = weights(h)
    B = dot(h, w) / t**2
    D0 = dot(jh, w) / t**2
    w = weights(e)
    U = dot(e, w) / L**2
    X = dot(h, w) / (t * L)
    shift = dot(jh, w) / (t * L * D0)
    R = Q(ZERO, t) + shift
    W = U - 2 * shift * X + shift**2 * B
    assert Q(1623, 1000) < 7 * (m**2 - Q(132, 1000))
    assert H - m**4 < Q(132, 1000) ** 2
    assert D0 > 4 and B < 5 and 0 < W < Q(1, 10**325)
    assert m < R < Q(623, 1000)
    eps = 8 * W / D0
    p = 350
    a = (R - eps) * 10**p
    b = (R + eps) * 10**p
    lo = a // 1
    hi = -(-b // 1)
    assert 0 < hi - lo < 10 ** (p - 326)
    print("Width in units 10^-350", hi - lo, flush=True)
    return [fixed(lo, p), fixed(hi, p)]


def cmul(z, w):
    a, b = z
    c, d = w
    return a * c - b * d, a * d + b * c


def mag2(z):
    return z[0] ** 2 + z[1] ** 2


def spectral(data):
    vs = []
    bs = []
    boxes = []
    centers = []
    t = 10**90
    tiny = Q(1, 10**6)
    for idx, (seed, hs) in enumerate(data):
        d, p, a, b = seed
        assert d == 40 and p == 90
        z = (Q(a, t), Q(b, t))
        assert mag2(z) < 1
        centers.append(z)
        if b:
            centers.append((z[0], -z[1]))
        es, L = residual(seed, hs)
        E = Q()
        v0 = []
        U = []
        for h, e in zip(hs, es):
            v, F = transfer([swap(x) for x in h])
            bv, M = transfer(v)
            bs.append(duff(bv))
            v0.append(duff(h))
            u = duff(e)
            U.append(weights(u))
            E += dot(u, U[-1]) / L**2
        vs.extend(v0)
        assert 0 <= E < Q(1, 10**58)
        if idx >= 6:
            continue
        # Bilinear pairings [v,v] and [v,(T-z)v].
        jv = [jduff(v) for v in v0]

        def pairing(W, s, jv=jv):
            def entry(i, j):
                return (
                    dot(jv[i], W[j]) / (s * t) if i < len(jv) and j < len(jv) else Q()
                )

            return entry(0, 0) - entry(1, 1), entry(0, 1) + entry(1, 0)

        D2 = mag2(pairing([weights(v) for v in v0], t))
        C2 = mag2(pairing(U, L))
        delta = 4 * 10**17
        assert D2 > Q(1, 100) ** 2 and 100**2 * delta**2 * E < Q(1, 200) ** 2
        digits = [76, 70, 60, 55, 49, 46][idx]
        tol = Q(1, 10**digits)
        assert C2 < (tol / 400) ** 2 and delta * E < tol / 400
        boxes.append((z, tol))
        print(
            "Disk", fixed(a, 90), fixed(b, 90), "radius 10^-" + str(digits), flush=True
        )
    G = gram(vs, t)
    B = gram(bs, F * M * t)
    assert len(G) == 15 and sum(r[i] for i, r in enumerate(G)) < 100**2
    I = [[Q(i == j) for i in range(15)] for j in range(15)]
    assert trsolve(G, I) < 40**2
    tail = H - trsolve(G, B)
    assert 0 < tail < Q(1546, 10**11) < Q(125, 10**6) ** 2
    s = [cmul(z, z) for z in centers]
    for i, z in enumerate(s[:10]):
        assert mag2(z) > (128 * tiny) ** 2
        for j, w in enumerate(s):
            if j != i:
                assert (z[0] - w[0]) ** 2 + (z[1] - w[1]) ** 2 > (3 * tiny) ** 2
    assert all(mag2(z) < (40 * tiny) ** 2 for z in s[10:])
    # S(c,u)=10^9 Vc+u; bound perturbation and sum of fourth powers.
    perturb = Q(40, 10**9) + Q(10**9, 10**28)
    assert perturb < tiny / 10
    # The top-left error also has a cross term with the model matrix.
    cross = 2 * 4 * 40 * Q(1, 10**28)
    budget = tail + sum(mag2(z) for z in s[10:]) + perturb**2 + cross
    for z, r in boxes:
        budget += (1 if z[1] == 0 else 2) * (mag2(z) ** 2 - (mag2(z) - 3 * r) ** 2)
    assert (
        len(s) == 15
        and len(boxes) == 6
        and sum(1 if z[1] == 0 else 2 for z, _ in boxes) == 10
    )
    assert budget < (m * Q(187, 10000)) ** 4
    print("Schur budget < (0.0187 m)^4", flush=True)
    return boxes


def finite(boxes, ends):
    lo, hi = map(Q, ends)
    assert m < lo < hi
    assert boxes[0][0][1] == 0
    c, e = boxes[0]
    assert c[0] - e < lo and hi < c[0] + e
    rho = Q(187, 10000)
    # Use a short rational approximation for powers.
    ell = Q(62243605568320926592, 10**20)
    modes = []
    for (a, b), r in boxes[1:]:
        z = (Q((a / ell * 10**18) // 1, 10**18), Q((b / ell * 10**18) // 1, 10**18))
        assert abs(a - ell * z[0]) + abs(b - ell * z[1]) + r + max(
            abs(ell - lo), abs(ell - hi)
        ) < m * Q(1, 10**17)
        count = 1 if not b else 2
        cap = Q(294, 1000) if not modes else Q(87, 1000)
        assert mag2(z) < (cap - Q(1, 10**17)) ** 2
        modes.append((z, count, cap))
    powers = [(1, 0)] * len(modes)
    vals = {}
    for n in range(1, 25):
        powers = [cmul(x, z) for x, (z, k, u) in zip(powers, modes)]
        if n < 3:
            continue
        y = sum(x[0] * k for x, (_, k, u) in zip(powers, modes))
        err = sum(k * n * u ** (n - 1) / 10**17 for _, k, u in modes)
        if n == 3:
            a, b = Q(1, 4) / hi**3 - 1, Q(1, 4) / lo**3 - 1
            assert max(abs(y - a), abs(y - b)) + err < rho**3
        else:
            a, b = y - err - rho**n, y + err + rho**n
        assert a * b > 0
        vals[n] = sorted((abs(a), abs(b)))
    ranking = [
        (5, 3353),
        (3, 3323),
        (7, 3227),
        (12, 3114),
        (10, 3109),
        (17, 3057),
        (14, 3052),
        (9, 3046),
        (19, 3040),
        (24, 3025),
    ]
    for n, k in ranking:
        a, b = vals.pop(n)
        assert Q(k, 10000) ** n < a <= b < Q(k + 1, 10000) ** n
    limit = Q(3025, 10000)
    assert all(b < limit**n for n, (a, b) in vals.items())
    assert sum(k * u**25 for _, k, u in modes) + rho**25 < limit**25
    print("Largest ten b_N in decreasing order", [n for n, k in ranking])


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    coarse()
    ends = perron()
    boxes = spectral(generate(40, 117, 32, 330, FILTERS))
    finite(boxes, ends)
    print(json.dumps({"interval": ends}))


# Base85-encoded signed integers. EDGE contains only four rows per triangle.
# Each FILTERS entry is a trial center and one or two short Krylov filters.
D, PREC, ZERO = (
    148,
    208,
    6224360556832092659251149782969454614796726917619702852096474790450740079315151454827601363530919847950360351468062429789766393620224339430696931693158985753619157800130723267930533325328765235209133603515745,
)
EDGE = unpack("""
R}Yfl!&7)B6k2x)rEJaks3>O2x|pZp+Owr46T5f>bio@WX|#9qC@0J1Y$?l5*9_2W-xvDKvU#_7`+wms#Y~amx`Kc5=Y+D%O#u9n
<?)!L^%*BbR}LeW?h0flA#CEmx;3QKX&1er*(Y3IT8mAtwC?N(KRMp)xETIXo)}(W0$L%8x6HKN(TLekaggx@xF$^(h_4w3Mw}x3
{RK~(ZPfgZ#5?a(sLz&aR|AB6cp5zblc#uda~&U1f3m~1ndC`g$ma>3k!IN%QAZA?5*t5p34XIfk{J=S`cyD%?jhOMQ&|7-Xv9A~
=%!Xgm(~A`X`N7svPY9B8*|P5<s^^BR%XE+x)aOj7%sT}UmKGu>d{){3qO{2$W|NWg5S!kP;#-<+1T<6PL)!Y0K9V8Fy&xy0lIZM
`}|UF9OG+2-aD$>&-nYhxnVQGNg=Z_>9K;Eo51^4K&Y`=0G@K~qzxGcuC%l69qFPO=~M2>hz`VGh=VNt_afr*PhjKzC96*$78!J|
{Eg*&2Z8qL3N*W?icw{g^LL@Y>w0uH45kx8XNj}WNR;i|Dt%Q=Pjz&Ml^I{{+w~lka&v_zX1&GA^rQ^VxPu)ic~gfl;7ZpcV^n2E
i!J-|dWKG$+_et50eVBcA`X2U=1l5@ZrFTz*VkMoLneUa0{s3Q?u8J;Rsq&+M~<?U%9~ixPDm_frr*47(2?;~>vQ#@+6HS|F;FW|
Viex<d}fK<R4i7kh_KD@SXauCrqm?CGE%}lEZe`hDoQ^m#VRLc-R5+O$xl_^CVF~R2Za?^GlgY|A~3w7K`a=E?K(b_g2S>XcQH-P
R6VW$P5D;{+FgG7Abdy*Yg80)^Ay4bAA`PHTo27s<TLN#+6a=5Qm6Rzi-aw{I;zc>^8A<+TU7|@OJhe{-n(BH4o-P>B)J3rGI=8q
1KAp?D>S2y5E*aQZvG@r*zolx+?nsUkS}WBQ^G+35yZwT@5Xf2e!t5pqm9m)G0H4P{NIu;$Ws=8HqC8RcxC-pYEOzicXbF^wwJ%a
uP|iWjwrxoNITsmWmZ>4v<ch%gi-Md<DazRe-1amqB~x=CeFcQ?l>6`Ak~K;NmWc;B31vZ+3}VLR87b8Lwz^KR1%5Dqh?!T*};|!
B2O3+XWPe$kVVMFebdrYm7Vaod2uZYqH@$ewF6ctjK^8HU5jmoqbdtO2#|B7?p1Uu=RI3+#c2Z<&Bi$neUN)P>`R>A0#oK}iRIkK
gqE2AE(?XLYz$4{O0h?3JuTQM4X9upj{bu9REhn_w<1{fIUDK@8&aw8*Jv^z_(*y;ReqH2Mr0SNQJHSVd9gP%$c~D33b3Cx$x|{V
L{VEa1(*}1s$9`bmK?xSG|AzKDky=N+!@4^yTY8u&JlfTS<h<O@Z+G6DAVPWRjuJ@IjM%7S<?ae0=7V4#B?P_94|nouHukS8#c+E
Ia2~8aAfkIAOVW4&fgNdxo;pv5J7HY<7SwH=74Sb?USw<yz%6y)4yGU;}XES;)Ow<Gtq>*A5cvh7i7cV?SRxcV<vWRVtxfSvl2YH
ukN?&%u-Y>phXLM^q0vgtrcwc`QSC`Z^UmDK{K4}P~dH{U{Qt#<}|Qs`=@LM{&Dbj7J@60Iu?+=my0xJlI*-b#n1D~+&7zA1DF%{
3y8Bwt?PRNQUToo7CWGAznH(r10}i`^`99a{=L?dBmy#P;nSr`6n6c4nhk9hRAI7Xoj|BYy!LrP?0D%ejTr`8w$|fsAM=n~t#{LS
96wdnBk0No5D#%tl{59y?OOQ+)sqJ;X>oJbfK|Z($MEg7&xf`z8AS3U$tW^^r#+_ygb28?rF%^lLI`NdN0W|O`lP}e7K~TFtn#)2
e7Pf=-(pm!WAIzepHTu)m9lcK(dMw{lW<<`mx$XUVu-SM%e@Ot7B!fy@Xc6MXbIqy8n9|Uj<IgQ=69pFr5G~WUV>DuA6jhkJ40{l
zcX}GnU|?q`S)uU32=o_s5x8%0`PlLK@Lq4|A*gwFiI-h>K*PC?>S%b3QOf^Yr00Id4IAn4tR6-C_tk>SUlxzHhEez>*QF3N+E~=
?7e=Wn_d*4e_Sl`OmB&TPz8ygUI+a<2lOz`@FBb)KkQ)IeQdHQ)p(x^gPK(7Buk|_l(uCAxLfo<Bc^p`6onme9MX2noJYmf0wed(
ouuUil4f?xE+(}jpGU_Tcu%*wyp0(4BkP^^$`W;FFI(F^WIN<-l4?O@Tn7ta8r|h%L*NN_xM02h#R#yi)Nj#sqU4QHW}xmGwOk$a
{sig6sJ7sQ)&IrYqXor|0Z#}(fEK71MpLvX7EQ{G_hWjlTCI4LZXBP2musUyjjK~;v+YL+8;2<eS0W7#G}rf_Jt6qOD}iFWouB5(
->T;s%mTxq6Q;bBiYNmU#ZH;}Tw@d|zLQ$xJ`Lou%BNUTTk+sWc3%Lhvpe>QaFiu7%38?Aoo-0=pC3+ijixNMQoWItwp#3GeqCX4
TTD=+;AtUlAtsQ=cHOR6P6sJzChZZ|JA?WHwDAOZl=e?y>^iV5yn493kxvv(J4*p7fnBtVTZd+wpU6zHPQj!QCmBw*w_7<iZ;8i3
Pms=o{kOYJx)xSSLcE4ewRx<jN)5N+04n4dv&^fd21K_osBYg*&Dwh5(1A!jC~=V(a)*3=TH0y8*z|79V+RhYr4}Nv?jV*wNt(HB
VIAdk73AK8vjVh-VNC(gk6bBb*GMmyq1@R#9cvog@Lw!MSx+bCaSz<a7AIq8<|Q^NQQ~Jm+zQcc>3@nwh|P8;6A)<b2ekhIuAmMS
kpxajE9`d@d2aDcc8JZM9EG6C)9oZvhpQfj>ijhbeZNGzs=IQT)CMW^GE>o!Es%WOU~ON?1r_$(Fo%W3?S}}vD@h4%srGyH^oajI
B;@Od9H5VWOaV_=vKr%;#hq``s)jpauh?3S!lTrnfu`WasCV+4814Gp1c_l`xhEh-;q0Y#d-1|haeX^818W$vW5fM;s#7K7L3^eM
&i_@OWJ_L+y*R`5uvREclC-A^mR96&J6?iPO(136s5M_1Y)tn(4AmNlxzZpf1vW!@d%PsNi37Do{%lNek%y=4)9DPB@AgM_QJ{l~
Z%P5hk8rhw@Wpz6GC8~-tJxYXYZLlB0{){l=maCdBoj4d0b`UH<hnym_j8lF?s=ZpAB=OsoBbtKGMd*j_Gc+;I$s^{d2!@CN->Wa
Ma4>Vo6ulgA-s;cgVf}Z_FJ+rQAi4}{*$WsL(qj%r|3*DsC7kSfGZW2h44|HbnO1aT|9zotP7z6XYT00)E2A8-7A_&h{|bD;*<Y;
tMywJXxYQlrx1g*IoJMTi;1sV4LCX;d3t-3^I%0N61pkoZkn=8ByVwrs5Io?zd6(S^;2iOecEyCfJ#Zfu1Op}SBbHmX(5_4m<TyK
LY~?N3(;=^5;64&djz<(P<Sf+gJ97uxxkQhLcP88&G}KJ*v_Oh*)|v5arDDc0d$^f>PaxDCGvSl$2?ilq$WM|-O3~+b1<5y5n<Ru
@v~ioo3NzpcZbEnsWuTujxlZ_Ei&R1JTy7D@Q7UX3N6Rwx!0`u=~VkujbyO=gXc~2NDG&(bdhMH_G8lT{$!YT-OJ_fqmgcbf2HzD
yj&z&m_pX|Kxwm8842-s(B?^i!C0y!ttY68VlY$(`o^(kNoAA&rhGCg@JD}lXi(?|j-wfy%Kr`Rr|{xdHrKxPe8QP8yHzn)Z(|JK
8z)+mWn4@?2P53vQx+2cki+HlC9&oyAl&X-tpa&CD)f^ja7P7bXhTzDFnBccTt&65E#DlDCH-;Yj>WvGP##2FC(Gb{d*ecLre5Zz
nxl}jKC6f?BPW(TT&L9+Gi`fwg;XO&<3H`QLq<sfIlpH#6V#`>gSs1sD;L7>gd=2y8O4)IZ6(b9EFuRCz_<FdJ=ht90k;h3(}hAM
vZ2BRb>Qd1HiU-eQiNd0$nJeDMglKcyxmY|41(MC+f91?o_`9~u~FG%>HO7vAnOKZ{Cz4W(n%38v*~<jt=Vi`(osV@arK8XQ|~MZ
$DbBlK-8Qt=4I+dA&7r<ESGR~8v1x1c*_^ck87A6^<!MT><YPyi^k9!g(Bn-ks^z-K}AbFWu+~$ChFGGg=>368lqTSvXSr&vwu#t
&_w}@+pN^^e`)aGMVM?Bt<a>FHy^P?Sa%7IpX`9{%K(N>iIg&yX~>@Ea?7hQYjd-kA)X_U^jdBm--hXQp|^&U{$jsG2K<~#wSmF0
5dQRDPvnRRF{%cv`nI*04%hhM8Khf|9U(ZIi!{q-v#NCu6`SM$Quzt%mk%g1Cy5_j{{V~N>A`;qLygK`m~j9k9{Gqi4jh6_x3A}4
7=7@1rIe8p1Uid>I5iFoszb-sOCFW-OCLjoVfM7enn&3=2>AF?`}s_E0|POdLjtOdGMo5`pc}4$I_RP&{~Kt0zW((hG+>zEh6d*X
E2vQeuF9#~>1Vo}ILliR-VkT69OSa3PJC0@yXIHb;5B-vLO>lY2MPixt+LKY<$o{{;<V8w<Ui;BiY9d4RGpH?o6NlcZnHaNsPFRY
X2sVfHc=ax(7<V_GtfQTTk^_s7Y<KBa%3PKtn?d`^&7fq9rSQdE$_aV#@jWq@(GyTLrQz+$sH+yy}iHU+yqZ$=;l1)=Kwu?VHH3*
@`S%4CpSh!#X%B7vD_=_0F2Y@IX{+UcmE=NO}~K0u^tKM0>I@w>0N47C+8C7&NMW`JoFbEm;4BbF7X8FPPhHL)Yl!4XI3IWO}!h`
JNHUk8mi%D9zo6Sd8AuCY1AhFJV~bDTk^E|>C#OS{fDRk`6>b6TBD(e^`v2GTyJqt+y7((7AAJGKn198yYaK<;~f%@j_s|6?)Y6<
*3yb2@j-seFQYHzWy*h@wE+lU_q~UD1XlK#qt;(^A9UD*e}TMNxP%*MJwGc{S|fW=$@icIi6<odLLiZmTzC)qj6nb*DJ^8kb<f~Q
)KQ0E@%y*$1CC<K8vMlsXkDb!NmaL?no_9L=|2HY?PyCY$=|6Yx&fALOTbnvxuBc_9umzB18{UU`dI~MA+Xzsc28Uz=nvF-1+I6R
sWWgBt2!9{S11aQYCaFuQg+SJ0I*0ErbmMYS3#~;>xqg}yehPIKSirPM&>Ak0I*563=`PofHz07Nefd`zep2Z`9^5(`x7NzJzPtU
dopRyY5#a{Vh2eVJDxdrDQ(z~RgVPfubYo0;s4qTFY0V|iq)1->!EueCqE(sNm8tj`T&+m7ePG*WBWjo;TW-UZecP-vC8V^=fOK>
{?aLoox3lJ!Wcw9(uSdLBSFyFB)~i{zhT$=+~}M7J<ymHy-TebJQq@bA(tOFsEFK6ml$W6NgorGB5v5tn=2q|zCPfgp<_cfnS2)q
U|>PwSP#lJ$V_ddIioTwNDSztsyqRuDRn;X0Xt?;M1A=I>RAw+eNjhO(benu)ZDRuUR66o^WD;>g;*H0G4bMOlNl~V1c9wng;}*k
>Q*}pdmRUzq@zb2|8(yf_zPn1@eM<kq;bJPZfg4MHBPQ13$dB-J_84nF5^G7)0AtW&hx9e$m7Uv6lXd>QNAt5{;FE&$K6(h7$8FC
D3`3#J;Xc@lF{l3IpK^o%eX|DN-2VxD_gTJUIk6xUPdVXf4n21u{r|u1$$8h)~m=~s4+&9i(5Vlx0<>$+@mZ75~-sDc0GR(CyagT
Cm1vGxX#}7G*f&b*(d6{`Xw7SIS{6of5@CR+^YtssnK2lT!pS`F%d|EF!CMzLlsSMR*GfQZW$@9f9l-3t(y8+kvdwdU<7~UGuSxn
77s9KmIl3MfD)eHrASVmh^X~+v_-)wvXDq#J@5gQ=y)6fem)O~shXxg>}4{ZCPIrMRi5QI0!N#-N&QENVV^!l5-_>RTPLkaK;sz3
PKkPHriiV7It_K*Stlcgk#DqSsoN@9tD=_6X6%7uH!KZa7(c*oI4EnW=6xIPwW>Vz3jIi9a>W-gs!Gl&<_W9Sb>z$Wj*s&Z?28pI
6_`=mdW)DIHr4b!TcO#wX`_2su}^puUhQNWsBW3u3vyN;dOPvR2mzdb_Rwtj;4lH{5u`}44})(QA&s~;2<jQlDOcix3L|&u6KxCP
+y@253-l^v{wGcmUjQ>e?+w=o3x}v{300%G<~F0oD~2>uZ~rw%MyM$qdWCk`zq_bY@RTDmP9z6Mo36<}xq_3N-!CRmvc$a%k-oXG
NRqFku;L6YRP0Q{H33&STuh%udWcSY+~yJ2(Zr{N(9`0Y4BB3tD7+-&^BXV~fKAKB+5!c(nSzbity!WuGY~Wp%oJdWM%!5`&Um)A
Zl-76=OD*$^K(?4t^whVMy`t%9P$=INt)C68BHOuV@2C9fw)XFKqSn)zP;Sm&UXt9ek|iSol&3@qbtZ27|?`n=q{uTES_#+Ey-6(
TAxIh0($I_f~7w*1U1UbbWMw0#aXNzFRqMF6sI7_hPCCER`}ZsTiTnpf+bXlRBKEn;FZ(Q_`rDQR2o$>3qyMISMK4`dt+O~&ZMj&
n4&$jKpNOcN;Lx#A`Wa^=WYzJ0F_r4_>joBs^J818MZO>7&<)LArrb+(;1yOwTNlgpCQ1D+ATB6jt%+3rRT4J&eAN7XCq7X{8kAP
QqfUfF$FdkZgG6t?}SOmn!J5>suP;O;+^G>Wn81;_&*U>BrI6JiINyD%Kpc?2xgZoxAia_$=%!TS2q2X1Ei;_rck!=1{s?gHG2Nt
=GF_6=NrxV+oj<!0L0LmTJpLxJWZu9=0^#n;!IzyHir=<>*r#meO{b$9#prbFzzW>C4jGgkAxTd=&U3g^zcr;d>lG21(Rn~Ru2u^
smaU0E7@zwXLt`wZ(AaZEC{Y^+J8NM$r15_Q6#@ikl8HH_-OVnHtQ3&97}qW)m<$)z?dgfuAHIh!ZLZY9Ht*Ny&Dklqp&)KaR+tk
>2Ue2i6t$Y^Xz1HIBzl23j}0aG~t{cy=6A?3r}q|#3Qr8UC!={Yy3(}#PS7&{o)|wEeByy0OR-Cz_8iP0L$~f2asP@Z6XwB3O+F*
<~iE>@kbQ;;vkeNRjIm)LWV3Rk)e=gSmw8?2;Ye<m8?Dn3@AB~`(KJcT|95JF@l_9CTZtNfzm_*_oyx`0TLW~yyh3z4X1)B`B9`|
*!VBAXDJ3C!2VGF^EA2F!K|Ot1d>h)4cx^CD+ui7vy9a{k0l<tvWJlNOI;anAytU7Pw!L5<^5|AqETLHzXF@W;|rmKDjeXyTu(!o
B<<4c%9#d}F>32-yRSX5-9ey{)g$uq(;VU*X~#_K_lu+|0jdTQBZ)oya6Gk{ZmNWVTD>LQ$ujEZD}vxcNg&re7y5+!|F=oNX_zSk
<y4cp2^jkYL=;tFW0Iz?T62Pv5ak(hz^WhEtHrnYvfE8A<u)qGC`=FljitI4ITc6;zBbc&(p$6Hksg#6c27T=Fk9T?>YfbX+D94C
T_=AX+d{?bMHeq(GF?6*F&q_90|?*zb{!AlhlNP@1VHA(h>-!q5GM_zt1-lPiHtbfh@FWM8%W%$$r`s=W@MyAbo@4&raAO7%|{Lb
x+Xa9aelPGIG($hq0<b`aL{~Sy?MUH>G836!>QQnSSs{e4u2#YCIL(GZKrYqF3o-2*V`AtL)6db8ZZ`4OO=}IPXgq9!7N^^pHnL(
2b_p)1!@MZCwYzn##8PmiJHT|^VRO)vtB3m!F!?&Oz$}ER3tL@0&v=~0@-qwr|cg~Hw(9Xg_rqfz?~M*?@4~Mo+EfD{4^v1dCj-m
<r$r~e%qXG5H`@qWpG!=vz(Q&yD#MZ6y8+4<Hc7a1d9LY?ziB7RKwnzm=pA~3{0(XU!7Ly*VdoG>dAK4pjs&+Cbuy{1B7Yw?AWC0
$#Q*`DKN((%eG$MkB;2B#yE-`JK`bLy}wGgF(mwi@Lj>kMIMSjZ2Ai}zwv3(Z|3MULL5Q}Ap}9-zTM5xWKJ7b0Nj0&>zL+|Y+q7(
9n+F{%A(@_Fa01THTqsul#iTTN0ul1gIKM_ZS6oZ`{^Nz657nRk9M~oQ$my~4p_}zA$l<(ztk$7nfAZA?xax1{dxtA>>ySj1$dKb
To-%16S)~gbtFm@v`50?p>wP&vVDAKCdEb`2v<TNnsmT^P6Dqlk?#AfK_035zN4!|ziMq`QBxhpx@BXy<?O+8&MfzDMXpHHeOF$^
!rZi<Q;`<`9K=wXP3{s<q48~yx*2<1Zk*dTycL(HGd`5nnj9T*QZe0KoCG?nP&pD~5ch<6$Df+33Wh66BN!WDK94($$}>iwOeIlN
{3<F-<&fIr>g&J#cuyMwQ~MIShtlmP<%{WN;8rUcw~ocrAm3R?`HLC~c$o7@v7Pz18=eQ+?xlNr_bgu=H0vxuTp3Gg1?UhLbEUqY
i06OZ+v%wbJ?7CjRpFW$0l9N4Wz90rEC~<3-X=#x-&})hs|Vpms~82G+BUQeoNnc^2PR<h`TTmUSc=0WGXWPP)1(w6&3dd&a;~Ki
5uI%ab*@lwhZq*mr=HIdK7#w$4La^u<3h~b%Z%5Oa25j?X}CIzlTxFE*}YKY@^@UA{YZg*6&#rh(vab9(wQlL`=N5d$nfMgQnM5+
QQl1Pj#CO3nC9ej7Q0&<{z~W+190q19|-Da92tjw0)s+KPpI3B69Y!rSg3ukU=M>?{d;YjXR8cb5@zW*C$7AYfZNJECV6@)nYw2Y
GAr+u02cg?k$NUR5}36E5)lmhsG>d8g4$S!*j*Bb$!sbRBDj&M4}mzjJ@s~R*N@b158uJrh}yPZKk>*7a3*}44+9tsc-ZZ1*oG0j
2$+RV4j2CTjYPK&;5K1+8Xpb~a*CdS?^-!Ma;E)KYYhQ~P=vBI^|fEtqaaTV2aiO58-yY2Yua8?3oY^F?>w0z(DnCb3Wku=d&huC
5gQ>21unBpkPX~e*{=x&Y@<uWfeE>e2!=V7ot3l`#s@~#;=TtHqX!K?6q^6Rmj(e>mz3@l1_5-KaseO(12chC2Lu(q{DA{Kns5UG
1kwTs3jrMf000000037A?!%FSTKD)(l!8q`0d_GN$l;r48Hbh(&wN$8S%$^&=lBc6CE!tK#TZ8_*BdKvn<eavL)s*!t&)o6;0z{`
^N1jy3yO7?<C8T;1BxaQ24<VOOTt$Kn5Z^)^Xbm6fbcnK)~+6ef_7i<+_zP)w&a5$pEk0<_o%#HTb$A^40<zMNR#_kafBjj#8``!
VdnnNSpqiubR;Hepf#~b%P49ZnfOEFswkQ%bNp7F3Gj(hVSg>8W0M8>^9p+}>i?)cjVNRP{dHrkb;rziUN#=%S(po_QBcS%3K4gE
@6;0~d{yUG79sfCKIZTA#|Qg{(t$~C-}?pO2Y)nHiub}PJ6569V1YFwBrJpci<7-eKP3VcOlnh8Ago{ZX|QY+n<vm|h>#*w^1)v=
{EAJTkyi~e<qa%kkP=_~Q@j{kUUpNV0|}PEAV&wC|4cFW#s2gW#*v37Rta5@Bv0mmw~^9F?Kk;_+PC*DgA>sOGW?)~h^^4&6R+#S
z&6YCY@(Y?yRx5qxJ;~?xRHB+So19>-uk2@mwwcf->3gNE}dE=Xutac#_1VC|7+n^1sY_nmXbFiRoPeW{zEe7AN{(}M^K;zr788N
tCQ`XfU_;)w)*R4G#^KYx81M-gMO8Snmx6MgNF{~oA{;Y*ub}|7BU<T)8cklhQOM`*s<}awuDt2#%=W3*Dh|s5#{4=5YKMoe>{+P
=}Aw0k5g4a#QqXz<S7{RH$t4PM97>B#1LT8iXl|}KuS|F!*GJNLvg)Koo_GXUzyz-;@w$i*aOJ+_lah7RUYcs06%fHj+fkUscikx
tmzQnc9P2^tw*d@5f@)+14_13zRIfCoDJXY-Ukez2rU@%A*V4~HrvRf9G~zJu(^`GnFW<sp)gMF1+z+)1h(j~E<;rT1`oIg>4XRf
D(z#=4wedn^6mzp7vwlZ7iyl1%H;%^6RzJ;kc5C*N_3)R8HTlt4#b|f&Ufk!D&9VgdcRg;hKW(9*=teYLvc~v=B5Fik(BcOR78pj
`2E<9o#or5P(ogz1u3oP-UP1if7r&6PPisw$#HWLao6DhqM^}BGykiipr{=Rt!T)wKV|%&Xp&mm5*$<hrJPG9=iRUL*7Iew+Xch~
np6QSLSv>mi6$2Pd)f=Elbup^7yFfokKN)@#1gJ*{;kB4y*U_tmo>z*BGycD7R36g3SbHir=%K<*5I*VEa~GSkPcVI^^2?xY@Uo}
kTjBl<&#sm7sXfWW?9Q#!SxdL+wNPaX411%7l2f3cA_Q!uqG(2N%*Aq)Ot9Kck~6B%48s*6QLFR#lN8DlX4@j$q<2o*nEtkbTVQO
e~Poat#Ha~w98Wi^iRD3wJ1CD#pK69x8{|J<k2s8rLU=Gig6Z)LNB_^^J`1TK5CQ)FZb&yTZcAqc#rXVZ41!`@cDWY$6`%}2J`JG
eLK)k4FP<1TIhT$?YvU~2XV+7W<1SUgB;U91luvSdOE(#qu{4saD#iZ<^sX+cH|xM5TehyOsPR~v+3N_Uf&SQ9a2R^vbXG*RK=g7
%UQ>Ze>ekT&W$xFaF9b14MI`_L>bZap%I+j9i)?rT8%R{yPz!ligfKNT|l>hIV%1DUzNi*tu+*(ct;34V!%cJKBWvn{TCB$<xyW>
>2vm0{>qB=P{#N6&G(R7aTk*~CsF~zoyWHnF|PC})E4Uijd1V==>gmKRL<2KM3p)fC1l`k?iJR7zpJe(VNIeX^>ol2MaSC-tr!NY
F%0dYaR|j;i;ssh+cAm)<Jk7@n!{fOQ3(#7Mw&E}$xbK&Lttj*GZpZGWtP#m;&g7%D;Z&WnzCSMM3=b20?xR0CjrBh0pqZT?6C)}
vxX?>OU20jc^|uYZXzQq82x~A@LvMbrpZwO@V+&1ykxDY^rbhNAPp_>!-do-aUR(TyiY<RR(6fb&e1siG&8E~@LX91D{r4CM#6?|
l{TD?_0-%8M--**%A>B2&z)BP({OJIn;%_PP!h?s&%eLNzS$^Gj&CGMTMB1>f}1%XY+EH^=M}Ad-@}~(dU3xsIk47$G76DFJ<C=`
8Hx9y=`$69r3J}^b^PZ(Eaotf86%K+FZItyW>5keujf>S^So8<G&5@LN9Tx|z~P8oDk_l|CJN5R1X9ONkiON)1VZ6}b0rdqI*#OK
Q#)``TDks$=UnYH#}-3wvNjZCc`C{7lUSJ+#RpFs`t!f}DD)?Px)n5X!hzT#X952%wz*6y?GV|Mo#it<A~H}8*uG5i+LTmRMGee5
)i)!ilRaUWK3Nf;fZZ2-+bN=)QV=*fhR!^EWr0rtxU<y;(IvC<_SuEtfQR}6i(=7c$_EEL#hbs@@T{Cc$CY1AG%*(tmz$y#@_HRq
peS-v!82c9KOmS6*I`XHjNPd6>U<#NOZe-$R2ohgqRGwxzZ*Z)b3pt;WvQu~^wjsK(rlce$v}9;Uvn$}R(sY=7JJVP{urbFdMR-C
*h<Vs?hyZL8fL-yA;X<hZM(tn2~3bUn%F6u`c48V6eYlYP?6PEm-g*#LKd^?K_hOo)x2!h%o>(Tv+>)G4kWA%R0sjoQmSbdw1x)k
<@zBbDF)|8vjYPu@-oF*4XMoJTIx{}YR3e#O$R6PyHd;^3hMAtv3v!91dI><Hx~rz2sW44t30oI51f6ZZ;DS|=}BJd+I7JAZWL0s
pn+cn7n3|K_fPPk!`LnJZ<PO#Bv}~$00T_{WgzbORz$#K35IZzM8~%dgl^L4#@`}Dsv|fbo4t;D?)l;UC4QAnNqqLzQ9$(p2;0@r
Gh&pgg7I*J5wCnRVQS7P(l{!k_d39iOa*Ciqm{|ZZu924WUYk6W5dm!;qaTJewg!V#Riqj28*XW^{6Wd(BVY|n40kwx<{s_LrH{C
6<Pzu6&n#D!dx0#UI7?*wbv##mP`R6xGxccLZ89>jT8t|-aWn?2jTk&42|p)5=C*2rjtU}Z=%Qf^<0>}?O>jbgitLAHgXf-HLSx&
zh09#Lj5xD7T-QHgf0M0z4uC*P+x1jO^9Q<Jn?d)@G`~#1R3({GZo`_*Nqqflohbil!Hx=lAQ!`3@`iL51j8KU70VAy}-%azq_ko
{c5K0OGH}6A>z=Nze<&kGXCMp|MlnuN$<XclUVDa+S<Q8jWzUX)$ZOKj%71{cx}A+6~C^2bmoPR@GMTkUCwv7nEk^FSv7NZEUj{0
{<OenjSopyN&)ONmviZ7F10|24Y_nc!dxjQ1oC+1bORUHf`=0e5ZAQIB+B`;fjG}9qq7yB>LaoHpYwzDniL>QUBn=teIfuPr5Z4;
n)-T4R2f?mh&RcM&b{6%8SC;)Vg;rtg<w3KTI=9k?V(W>Gpb0Be1D-k^ts+%_YNpRCPb5;FA}1XBcWpIM6q!vuOc|frfj!u-$?>{
r-0HJht@s+tr7p+@w{tCm>XhVZ@O`YZ*31@G^S!4m65=ly8JM-(j(Q-V{Wi@r`LUJ-d5q%8y_H=c5yJJjIAeZkERDmA;MR6+#ov@
Xv4PF@ZdPTxc%fg(m;RY->Qd(o@+Sn-!@3<0oLn4@1#nw8I7$bMs~-58r1a+nu^RYuOsc%rO-cNk)3}qNCA+!vlZ|8<3oounLr>H
m-p&^H;h)xtS@F6LY=Ecv5*HhpFY!h&C15&{@Z_$T5x1bE9YjWb1*_%8`Qu%Pi$qH$B1yC=0^{s^-+QDbXiA3PRtm{<dan5i&P}~
hP>oE^X5&X#PylJ#J?1(qQ?H1q2B1?Xs^mn=S9N|XtOxPKVTP;&`&$&k)sx@xklpp{mKK@C4ZAA*n@r-YKUt#VmXf2aG8V4Fl<#3
A(zQ2>;i=~<M~|j5$(;-mf*_?RHT!aI`P6ic3q6ZH;R(Nm_+aCMg}W8*lHK;q!I4y#c;`<!m*0g*apI+l<P~u*xtjE$k{xT^7E-y
$-R`mw6|VI&Zt>DFi=!nc-CVuEnNk_2*ms>R%47sYXG=iDpeC)Id?QuxGIa8g)rC7Rm5w!F_9ugg<oxLSq2^UrdVvW%i5g{TQr;;
I|sJnjGE9in({$N&ciijoo#T7Dn$gPP$Xt|B`q~<iFT4`lC@9d?OCP>u;7A`A#C$f65}~8dS}T%i*o5!iwJMs;@d1%|DIlRTajw^
ZK-u;Z!~l}r!vDt7UEh^seR+SqnMnYG@2*f8d^MScq*$lh{_w9Q|_&#X%FqADI)pR=J4h1ZkWzcGBzDsxEdOcLj3IIO+m(c;~ILU
L;<GESs|y=p6W4%M6l$PRE#xcZgG1=rZHE9R8{Cqu;QkP@)#!cMM#&2X%02EZAJSG-&Zo=+#QiDis>XMPnfs%EJFzFZnkvO2cJ)I
cDxIW8{)^rt4))7_rMyHt~shJ?t7HA5<6F3Q*y8jgN_tyAN<lfN=KM5tE&nJyt3z!Pq|>=$U?%Rjp$3=j;_sVRm^BAAKVI!035*}
8R@f}6M<Fh!e+|1D&}5HMl)(=SVk2HwJtrJ)0EDX&>iOMqneyUf<b0gLIIG2c0MQl9DKnb%t;%Mt+_k%$1iR=s1;@?Z?{^uCQMH~
3JrT1WiuNZqT070{@!+bicy|*9zaR!#f~-X?x<NoHnbq~AP3D5*4^txa0dfP-u<OGn6501iZ?!o^0%FRhYI$Y--VrU*zq~Ac(CT|
Y>trBiKa@)hIa>=wTgeXdO-SSg>WCOyU6p7>7_US(Mrht8jn&qeIC`k0O*S?fkgtf*VFoq+aMkHt@GGMh_Z{X9O9>c*m{URzW9xQ
7@$B9zKVYFkl%s+PrgG1zzlND{L5m#kBW;!{J2<ZkqIk*>pgFxNp7PKD(r)ZX!w9Xo+IZQMMN$i8zwdmNNtxthHD;pkwtDs%I#!b
pqCGFCYk8!H`{OnEMGVyTKcYjYO=V@Oo`NN$M-AzhF#|t4j1{Y<b@&2f}8>BB%z%@1I6<&1je@3+4UW7Kzqux%%vB}u;Pt+C`kU8
>Oqf1?1(L04Xb@^u^SCMj$g_N7rSjwNO;+OkR1m@hXe*bFv^97@B^2u65pV$lgF(lKM7!H_T1;`gXPuQ<oE3r&}G;6WrX9d)3dcH
<9kv3fIErL5~K+kHae4BOENwI2z=?BHk~4GdSH-RE*`gMT|5eaNduG<{L8_w%<V=K&Yp+qV#$=v9*Rq3*^}|^m^-j{x^5rR^=tFN
H$4!6c*HNZRJ>+mOM-Cw=r}(ag=KivN-!sEgB_XxTbk_&tBPbtaYC!|gDB<koJ>^0%|YBU+1TkNbf#N8K?7jXY&!hduWy%6S3OIK
fk(5t2OsE3HdOcprD47Q;ly_kjgmV91wk&X^?C7OgubX)8C(U$<TD`RJOv^Qbbxj15b3`>-Y>17Bqz^TQdkCPB|H+TTb4pZrCT3Y
L>wgq(me#sLkeZAQP%p>q{6`qV}l}^csnIOWw5O?<o>pC?ZP=<V;lRa7=wcKp~K(ZN%b{T_2hRJb^U^N6l@<%SPxPW`4Ic!BpdtA
);}@q^E%5H-gJgrF&yQ_yA6>&V@xtUp@%BdusVgPdf?QOcYA>?k=U?D!_7!V>zS~B2qWiL(8!)p-19=uItalL6uAy%OqXcRlHy%r
P-7_HyKQk5YEgXcNlUbx6FYpPK*GPw2xGD}d#G{1AT<dM&<doc(7jSQHBG;jsmbGGOO#FhiK?Fz2ly%k3_)@&8N=bcA5tWBmK?_n
%>2m`(e5@{aXjHvP{9Tq&TKX)RyhL4?twL_t1TqbWc^@)O3;?hx{iUwZ#0$_(cqt2%&-(9A%leQoHa(UvWiSTbj*YKaR~MBMLwZ8
2V$Y~UDPXFJ#u$1Fcf@19Ye6F^9Vw#O|VVzC^kB{3{DOWT#tnw0&{<GNa^;-qH8^$rnv+CH-kwEOv8S*NlV^T?cy8@q(QpTHMrE%
w6L5c01NB2nn+lI%gUL%nU+At0j+SDR8CD&__jQ{Hv*mU(4(j65l=_)QdozkS1z(wb!6tnY737PTmeI3cWAZVk49=*%H?b*mTrRw
#>#(0ilJ`WHX1`hGtrrsz6Aj^&Hg_K<wig&y3t&+1FYzy?gv?w?Z@1dPqj@P&V>5HVA3#f%f=PE41hy5+KYrAOq^iL*OO}tdHDd+
=H~+vLE8@sL?4j}Mjr4VUOhMgf{mk(6gxW0SkNi03c<a(hcyG)`ey~j`Uus9qS~eiRkY6N@?NDi+eg|8(9!I7(<8pd@?cYqJoZX6
`yi|**Nt`egy70FHdj$=7EZmOsZ6>zT;PbIPa@DKRJR08HK^Z3I&7ZxNDlU>WGQ`J#2VxI5~s@RD@(noGqv?v3UAFK7<(uuf-Wed
eP^@xTGd={Gan@4rFc2F(g_qXT7vY^a_|}RxzcOBqI$2*GYre^S`J5y{Btm=ZJ1~Anq&w%C*76`76UZZTe@S69VRcJsP#s6@-Ka9
?z~(+!(jb&G9K7Nqfx1yc|=ekk^Mn2cx2`X8H~~8HJw_$ZghWvDuJXi1fa^*7I-{4?(iHlVrpzM0`XAn;}rM*B0_@tdh91qRM;Q^
)9c+WWIaO`mlhH&(}qs+z&stdv8c{%;lGJoPe3sbe3<*9ZoGf)2__E5YC}Vd{#E_WN8yrzyr19oo+hE2W%x<YQs89r#f)o`V)Fhi
Fj;gQNlhA?&|7j-kCo<~iSVI9{(9k!$d|!1*2*_pZs}!nF@Z!4M_OD1o$dM!uP_3q!_%}oEyi5zTBIBXDC-PXKTuMkBIe0ehsl=8
evljitt@m%25U~em9C3zA>1z!fgXCH_+@syr22C?jAr3|GQuxt?{G#*L={zmG3;qQ!AfF|(GpWTVI)4QhbAth@9wCJQi4-Hp?~*p
Q&l<hr_D`TIz%`duOj4avFv$0ylf?pI8K12nKR>=?=AuBm@l)iZPz9UEsUM|uB#f`{%Jlv#o>s-lq{7{Fhxzkonr_XD3Co(>>&(q
EfwoChL2_lOGApc1Sw#K0CXr6=yfr&0@gA5AWpp!bPjjl!~tkOfq9uNEkZ1JF7B#f(c=!a-w`^?kE58V6@$=<!t_96Pid&YM=L}!
W4^imO~F)uqjf|q10<?hK5Fy8IU6)Dxv|nxKiseZ<_>UGlEWI;pRnI}I?;h}F>TlAxDl#nD;qG3DX~p&$dC6XWBH;3Sc?T=zUM?%
oK3knA{?zQEnvK1$xl&i$?H?=DpE~jPG_U{F7;xg<B$i{l-0IB19U<7*K2ck)2KAXjNZDTnzq@}2Vn{-1r6sp{djZw$^-QY3~!Gj
KU6`~w{!dwX_dy}kV<mJzAi2_Lu@Zk8VV^2=tBFR1JdRN{25g=chye-07>7@=cpAxMpkcN%f&F?49nC>&>|aWDCR3UGAFlC1p1r&
FUeDQ-`q{u;HcW1DA;*fHn|g>>&ZYBARmJhcPIf;MLyJWIdcUQz$JRN_oN~Q?g70Oi0q0KJR;>m8X{P@8<Fach4d#W(f2A76FYdM
*aCqIDOf|<RWUILY<9cx20m!DelOGdnRu6dHt;5>tREFAq0AzG-=8Ndy}FW!3>=m`Fuu}&q>tky#eyo{@YGNKpC$wT9i^b-<kVRc
{fOiTS+;0Zu*R2j3$4g5MD%>s!SiKb*2Z<aB^G2$U1+-t3-pD>VPq~T=J?QTg3)Sd0Z|-gH!oy#-F?jV);=VjKi#c{&!*+d{*~fI
;6Xv}S)>9_x$ixKsr>-379t<*)bBDR1Z#*QD%|PE!&TM02zdOVHM(s9*^i&FWduD_!w}522D&DPBMu)!G)XciBf4{k_Rz)5nBbO}
Fd&78pu7;#N6~uvadhbYB66+|+_*AP`iin`E`9hz3xl(bk@o*bOlbeHtl+gsg>}dx0*`V>+v3f3D4+zkEu4lRgP$r~Is-3f)9F{n
U46iwd^#ZvbrEQaHJft&74DtwvN=Bq&tU(w03#fOBBhvC<a!~8AaLUa3Us~iy~U`$0I~Sq;XVupY)Uh8I(sO&735kf;UDVeURPJ-
Be`6fduPq2#Y`C+&E&DYq#kD=yJ_UA3Lg-U0C9O?j=%6G1ok_C>k}_X^XFTw9onEOakyt=VjdRer_I(hY><pUY$#|2MAJ(<Rc>tv
Wq;>jPV81W9s*a8M+q|h##jbzP$}OskGS_Ni=t>%M~|*j^l$MU0q#0ggHgt#D@lrmF%DosPpt}Am8n^<U$DELJ{(!%q@<(HSNGYG
oRQe3%mUvCHZvS(L;i8{A@CdlA6jE#;WGmcuWW+!gm^99AL}e5u)Cn58=YSp2OwzI*@iV0f*qtqky)1?cH_z6PWlT<;@!C#9<?{x
|5-+|VdiWeAHE4PM^X5fiqqbik-!<~gg8l%RP*T)ztC74tG66Q3SpC<_Ys#?83iYHCFHhGh~Bx}X$2$lLSf~}$1j;9o9h@6O&Iw+
1~;Gea_84};CZ||SKG}_og{k~Y2x;w$0?a)t`Qjt*_LtLsb}lrFR0!Z0(qNwxhge3iZqmjtodTW^Q`Pg&l><12?sT%>y5E4%{`A?
XAv9WyoYFxzTXvAf!jI(dWa!TzWec<Z(z)iyQT@}6njL<R&Ur=U%rlgVDSA<$Ota{h!hHAr~;W5YPS%zYO>*pTay7OxS$gVvR+{2
=*T+mpQVy9?vHUjV|Nn)HO@}-Kv$}=tPNsa+)_-nfngDB7$0beZUsSE)_Cwi(}n#q5hsIgr$qG^T^<lRF^T-=MJ^C#T{Th(*pBc+
w@6@S$Ha3G0;(&;;39>b(*;4elQY>X4+#s3pcdp$`L1#8(sQ?34oRUGB$v^;$jxqcs9d@Z0aed6p}4BcA-FLjl`9Pdsa40g%v{r*
_Yz;R3>Hi*nNQ6$z*tQwh6{_bxLP8x@pifEL<<3jAt$n@SkO@8w+auWt8?owg;GjC2@b&VS)x|pkEjU&lz^zfa9lz-2d*-4rtC^d
2Pe;Qqq_2k1<M!aKHUZcYgwe8&;<!<z$vc;LKz3q1G9hZ0|qQG0vGoIR{;V50000009L5-D@XGLI}yi<ohx{CzfF!qw5ZAw%DGsq
C7wxHe%E|N$kPI%_D?aLDh9p-ob~sgr*6|2%O{a*<y_dXhk4Z;g>+gs=T(f3We{{c7n~|k96nEoR@5=9<A*ci1Afj+i>r+H(RRKL
k6qdxV*-v#*BF6Tpc2^-ftkG0L{*sC@Nx)vblSG~eV4A}FCYCC{_8{396t1nmiow{y8q-PDj#an$?&k2Q$jUXn3lq?{+*Ww`|YDC
R3J8t1XZf@^KJ2R4b=}_eO~abd{^56L^!bCx88cUMpOVp>tp#dj+3&<{k=-aE;BBIkM<14LTCxY-p^chRC+1i5n;>cV?9<1JUUhn
8YOjD4d^>X#*1${8X^F>d6Pyl_t}{T6lK)}SV87)mk`^pr&d7AqUA=|`;^D9EWzvj2fk;IyX%8t>N?T-AsnYCC>A{yWoIKt-kfpe
iB<&`y>Cqp<`Rs3|C}|NW+eVKt5)OCg8<qoVqXBKY2sjQVTF>85boUETeezwBH}F&87Lu3zZYg6jzL7eE}2O))9wzNHT2_A3o3oF
#&K?{<oB%VRXdHvtr=rKzb?;{{qNaR#V1>j?6uH9#>y{Grs15sy;t66x~okGLqW{hFwJg!Jg)qJl}A_4IKLACogm<?IvLAq<*1iu
$_`T^x1f@&^X0v3q`FlmI$VRb2OHEwGQ<TjwJ$d61AI&VRJX|+sn?W;RD35F4gtM>JpZ}B&=O60#12ubYzxu9a3%r!{|K}`sV`Hd
dPMa?1+LQbxp+tX+Bs|<iO-1XRL1Z<%KH*X+FSfHt8j#^r-)Q^+mi##d2~V$m)@i88kI_>##zAU&k-1BQiSuPm?+SZ%RUUAAT9nW
T-6q|=HT(UIg3E6M2Rjc-W=A-^Ws$dMpR|bCJvk{`ND=7wsT^RAWx1NuyAt}2IRt51RIFvl;2YRyk}Edb4YHKW-+x+{;WUA?eCX4
<vdpVweoF_p$vGvXi^tfq01Ip*uFT^(>ueUg$z^y(|11<C#eespl6y)eI&<pgSxpl@R>xAz#x#5|6)VG>`Uj39|7QmeK+IJvdhv=
+~=qXeK(j85gO0*x%YH28ETBjRw~+v!!Mv(X$4iA3*@d;0RZs7eY@Mg6P?3f=K>R}Ykm2<c)b<h-VZcE?w^BE(OmV!MEXGLCQEwD
(gOtIMVvux$h)aaKZ|p%I(sW=@p-W6dEqUWpI&DHo_y|vq|#;^Qvq$v8Ax2Rod}R~JCMN3qs>mL7>o(Ize%Az$%Lc7)9c4ZDq`ux
QDvZXuVf!l+Vy9y7KUtKA$rF*!_F_}FMLOZci5k@P3F>-8U3<w17bd{QvoM!`!y?;vk~fkc1EXWp|h=eI^*J)NEIgE)^Y}fJ{{;t
B*xeOvX&jXTl&KwV1EK7uoL&2<3@fGvkRwv<C-`Nd5uGVcAi)P1raqf!wfePQ64zms$FAu&OpOYM-{7^MF(#V<(BuH$%ll9qJ-G0
x<vLzr!#eV?^R>2A||3#Zl|+a(F^<fqfu<taV(D5A6a%`e7@aiCx(y%1lSPq`_57U?I5hauBUK(W1BCEPCk}&GeJ>nqb;Ga^SvT|
%~Gf5A|X9nqb4r28IfRN;bK#07`u2T>a{-Ny6Z~~ISe@pvo1J%w&tWO9pPLW0$L{KyHN>3^`OmUKZC{wH;05JIK)?!uQT?HQ1CcB
Ie**b-hSq+O0bZ!KZ6Nr=XrZa(JhGrb(ou*p`Q;J&r78R>oO4aHo6iK#fj=KYgv=g4;@8O0s*Ta-%sL3$7~_!P?~5*!|Ypiq-o<H
`(@$V?;1^+!eXVw0uKVv<KHRni`(D1=6LbZE^KQp_uyC5<`=yqA@6mEH)%$cIOPP!sE6E4+E5aflr`)^(f(7Sx3j@zVBIhVlbP6%
uWt=ywrY0?1y9Yi;?yCF<^Q$(v+g<aPt>+ZxXY<W*P&{84A{f01-dZa6~RaC>!9Mv0~~}H+p<ssB-_BGab?}EF>BNo<b5qI#*qzR
gp(5dww^(Q5?ZlKj#TMo!Hi^M(O15*fVejrtq7Y!6En|Dia^|A-@o(9mEh>gF&D1!Fv<BAm$-XR8ZiFV^tvy|Xc=pMfu2bm*M~(|
Bk`PHpiCZ99#cki-MxZ-_}$WU$0Ii&YXc^m)T&%+(IU$tP?TtoP%4IpV7WyYb8D0G7jfkip<NMA0mze6dI+J~KkZlDA>+%P9QzE2
y%8l#FV{+PdR7efP#v2cr<il=_{gKE3e3%&+~0-d6p|k$%!v5(INnwfM&2OrBG`m&pFspUDV@$v89M&isr<-o+U6qLQSm%r<H$-%
umf-!i&#c`uCAljGHqRedLWPfwr>%S7_Y$$S1h&M0+;KEh<h=tmR6F+>(x{(@KssG>Z2h;m8MPtVAtiWbD9uI_1C4!|2mE>FC!S2
-?y`?2E_6F6d=3*&0#}vn`Dc!fcsKQAbl;m?1q$UE*ZAHs6j*SL{!6k>a|0{l$IFm#yC!!IZX${vOIIT)D&N}DeZct(<K(sbJR#q
p8euVxetp7IsbcLxO<J-CV;)C)@5gjov6r^Vbx4TqiuYoT0yj$I{^Ljuo&Z%g%@qPr#od$0gCitj*mM|)^>?mW8@+tOSJ;Mn-z-u
@AOOl@X(~G&4UvJ=-cEI%5Z+>2VV9tbD0*m^c9X;S#KxpkGp0`X)ViF);l`dT3uxWyi5j1B__XQ)I`RXHxSeuxZS_(c~U#}iKj&&
Mu~TXEGj+3{=P+{&uaHj?L4~bo76gRCr4B4PcE?U@{DZ~LSkj<mrg)p%Z#k-I7UnXNneMRCVq>sZHWrvZi<lprC-vqxLKagV%Mj6
?ocoAOGgR1c+BvBZf?X->A-K>u98yt@HvfzhZd)XJKz1pN}RH+kH^5D&2`aB0Sz@I+K-A)BOe*_6=?s5>M(w1byZ7Ktw*`NSiV>D
@3%aor?^b7pRHsAjeT`yifjDh`_DKYn}*vD*b!sjEEYAT;YGXoVv|!!sFAYlj1KkW|CBAd7@$Hp+|b{fQ>=V-o$ODsPqtySO+gHk
B>Hm4<{r*|CyC8|3o5k$IWN3wwk`gV@)qMotd;-PdcH=@uU<+4@r<;zpaslaZR*K!!@<?K$r;!BRChDcW7d{;QJxRX@;%_*MP_@n
@;&$2X(V)v10B2Q+Qgoxwz9xG7>bfA?tH*FdRe%YbV*&OtY0?q3Ww9p*l*zvT2H+FRS3^9FdjOgAuN@a1t{gP?sDTk!@)DO>vV8r
HI1;~Azl{|8p1-hhSOr>5c1Z7Eql?!o6EaN0!oWKGp!^v43rq=ddr~|0k=pDr3kmJHoua<l#9MOt&X06$HNF^B)B0hwtiVm9g7U0
pGUN=UO8$g@8upkHrhr?kK8P_dq^b315uTy`V}ra^6FmG<zSxxf+d!cX+cMw_^D%R6NeHLs%=}?jYQ%#>=Od7{(iLoS_=yyw(w7^
m$zTBtTkoI$S`SV!SF}{ZVMxffan9Br>g)Z06Q}8<CMrNUicEHSUZTDw3L;ZG98pX=%Gf^&R+N8B`Z$6E*>Njm~Z}l|7QK@UL#~2
&N1_nS{=Ga5ct7nQUfihBEYvYJ9C3o24rPpG$59}l)?))(pqueDeMcyDu${OX8|S^VUm?nWwdr-@0?1xNQ66$9Zs_u^FGVZ>#Nm9
%avE~DwPmSDG{qF6+l;Q`9jv(rWr^t(x8zl?U!h9fl%BZ8lwh2LXpb9*YpnyJ+Gfo*);I`zQ(YN2DU&*^&XN+ud_x5l-kmYHHq(y
j*<&4m-=v9#h8qPC-2H`EJz(6f|{w9f_@cbg&fO`Z+z;x`_Sl~?A@Y6{RfZ&kt3UJ-`<ST1gcdGQbl6AS_#i&e~~`*YM>_KtIR0H
4yKl?ZvhIgvf^JXuda2AX+!K<7wlVhhZiGx=6uZQSZuXZV^_sLX@0+807BW&tYn@=1xLjs%&tCyKTV({tjiw6V_Z5WEbX3#tZW+`
J<l)o`(&^Xdd~*IM?XmDF(@|Lxvf|_)>DSZo&^~&y~#+HAX%x`sYDe}?^FL^&&F6jr~RxvGh&f;q{n(xkU_;-<|&4B-gl?uIzg~8
hbjhp82awAabGI8*kHd=N^H&zt%nSv<TL?ZB*8=h;KtNLD4T9g)}|9VcaG4ahEZjBX(XM5^6^Q#JgE8Qv*Y$z!E2Z*|1Z95wda4o
*)?T^H!!1|geAEX`;`Y_tfK@&2!hhrn~yD}Mb!XeDx-gHtd(snqhhHhqw9_W%rqV=dae>)*%O_NlTNec{Ov+QbF)r*gj#8ylS^L&
voqG#a9UtO;Uw?oj3m4#;!&zO-cTBv_?Z&Hn#XBc-r{=#7StgHor4E|Pu}byX$oChU=a*~iy6kQj)V*ht;X0a|5lFZyct3Pi6#qM
N79gtz-EmD@R5(7P&4FNi0+2E=)y^^TzD;XvzdE!=7Oh!L;&iHNWzv^Odk;j?E@{Q@cQ()m*U$t+d)3K(Py(~(YPPbpA8PCCFktT
U=nDvn9E$Ug#29?4T407@Sraj2(qod?m=Zih1-F5*Amz{p&Z#=-->$MJ-=!|<;(Ej4lKbjPfjSjq0}C%3KMqv3Ye($=xHGfm^ALw
VOo{(%J8iYbub&{tPxEu@q*--%~X_w*Ew2W$N{~IKoa^hT5URNb4iDvoFY-Nbks<`nB%vHHWP|LT-aI7_Jsjgz8pcKm1JX?Mvswk
-t{5+XO^N!Oj_I9{Iph7u|IZ_)7N6lDLlit_s@yHyAu(I2y!QpSxK1da6YM|9Myen*5wrdHkb#s2TwG_LC8?=gYeBTnU)rj@sK$B
_df(JC{nIGoC&}tTka3RE<X?c8OUT?^a?I^f^$nFOxes2Ken6U2Kgj?`T`VR0A5#;GL-2zZZ{2NuyTM8m_91j4g9&YMYLr+20@&!
k|17eN(n-!LN&srcQf~UA)h$Vm_V@zl>ex#j_<*`v-nE&q9N-0s{C<;m&B-sJ^>=SloT<5(N%&l4WUf*_>5-7N}S1N^E`ew;s~@5
l0G)kN7QDU&zpcqZMR{YWtv?0DSFphPb2<477ZUg4o|HXbmmOQ!l8?YQPqfEx2Go*5ckngBRAf?K*`fDo4V{IRtg#WHDcv)q562|
l2(aI95(&JPO**3XFNsN{?dRx-diK@K^m1e5u27Ae|^^~VQ2K08fH>J7G~j&6Wt^D2jdUusR;Ak!=Od}5e6cKeW|>{my|pNjG(el
Wk*I8EiZ5P7jqd;W4*l-PRJ3XB77EI%m<K>>hhDoum0MCVF{SJIPFCH|9Zr(#@gQ!>um@-D#ix18=%`HW68)zyOA5r4entZbr+MS
`AY%tp{V=|{f>rXrRf#dZw}6k`xVJvM%&R)m81%H1RpCpwHaew*7E!RpORwknUaP>w5e4iL{r6Zj;@1Bm_}&|_?c$Eg)Au5AUR1e
bDNO7TOSIwEYeyIIBhx#2qyA>pqLB}kE9Mcy$wjYJG9)$f7SXQkv1Ac$c7eu*M|&~))0Z-XOHHh%m`@0@J?wh>$K@)jyW(zw$@4D
#L5hMD9w~W7m;#af0P-b=$@v+w|dZ3>SR|AcPf=mxM!h5`Xi|US3lcfYYo86?#IkI13VAjS*qMxBn{nTncf&dpE=T(i7v<&feS;|
E&K4IWB%itomkXsB8l~|ADy^ZDPH&%9S=?Q&o~Cad)N{!R>GUYea|L`SFKM0C2O5x^H`?MekDh;G4Wu|h#Wy?V$wQgJ~KiGt3K9H
&En`J#?v>KU773+y8QSGq*ty-9}j0e{HWO`MTukx8?dvsS!|4{aIS9a8HI#YO`;D*&*Stlwz)dXd89W2P-q)Khv%jW8I9x}j(m@;
)064?NDXbVZC$reW>JCkpAduOKB38cf2~>m`)d_dDn@eTMkY2L?)i-Bd9okZ)$gX&g-`atf%S2O(yaHFe#~XbwppjU(Iw*`;a5bj
CO$08&qX)<7YC(h6E(bS&Zpt3xqzj}pR;R>aWZ#}=0FG-M^nF#H|Lqys8Kc{j8U2_*m=jZgc<zc;Ex_j8M{F>1V*lKm1p_|2?m~^
0uh<YAYsE=+_MKzl9$j8E7`kv`E&YH-b{wFFy2rhNI=6|5luNRxHK-eGOV}z<}w&R9i@47bV#4m>p}Ca!>LV_`@>LJaQNr3Oq_;U
b`A(|d5F3Fr4gJ<!l*OI2e|9L-G+|Dy+vnSK>WF|FS>g=EIp?0;I>=tSaQq*!QjEm2ZSB5PKkg@CDjJ<>D@C5<_8H%K|iUYD!7V2
y*~8dwI@ogv}^WAP*<B_c8kac1_}EGJrj=A^}HduwffU=X%#Xc-5%b@;1{C~QQ|MV7pbwej1F9!&7Q8qanhBb;;&;Q0nr7c^B0&T
DMe-4+n!r5pfUoDYl5Bxni@#^v)IbWY4Km|7|D|Gg%%?hq}}G74VpZ%DXXp`g+c?buqBMwGxNVtF%jHzBRnjdoSi{EPa8yWgU`Fs
+B1pnyTQ=fAqop5r1G<X=iHjXrjWCMyJw7Wdhsw#<RO5sBqj~M;-*<#b>JJpXD1?;^AAFB-owt<d8=`PM_999X^U!i5D<b2OmRst
0}XN6{O1AsQ!x<g{InTTs9JZ$BhYkzEeu-zy|(#DSR|<vV2XCyr6yBRCfgY*FAr>&3ey=s?;x^GTZa-u%CvqftJ%+A8(vf&bOH~l
ha868pHk53hLHqmwQ4S&F2Gs<r#Bma$QH143$2DO=h(j`wwY8BC4rMkB95k3OSCN=1F|Doz*L2z=2fdM0kX$X1IC6ty*($on14n@
26mPwI6+IAtdg>-YifP{+A5|0Fb50&%dyV;g`+JQRmx43ztcyF{RN}uuC?n=l`7tR=kvsxCNr>2wESa@mS8ahJ&;3enWHXlEN3uk
g;}(%<tk(Q7p@ZkhsZ|PI0mDy_H@?#yfpbwXw81%5%*R7y56`9J}d*5InA!)UQ?6s2>7AO=4C&f4c&?{O|FZ7YD0v&V+VHfbrp!l
m_)J;2zx6R9hQxU0nXi$FuIDY;A%Y2;#ywNGCQZ@`t*GlJj*IdVH}$%9>kp!yca54D;k?9j8)=Yv&%=yjkmC_?zme9u!i5aM`@W`
#XjS<b7v#6p-zyR#wr9!@CnMF;6Fk0=Cp0Y!+w=DeXu|^D`-mVk)*M#N2)ieQ7;rE`U%TIDGTR8`4HMe?U8os{k<%qHp!ixemX(%
Z`6Fvp<Nnu30K{Ocu7%<Mx!Xf)hI8%ewL=}QCl_m{UIyohN|eGw?D32UFv)M|Lb~T&I!L1ch)H=0bji$nvP*>$sXvT>FT=Ze4TTX
RMXGH2E?SFJ7Bhm2opm%wm49<CnL!^m6bqXKIkK}om|-ZzWX_GbY2QQ&YJ(Gl9u(|jhq~Mvk4%&Cc^L-R?_;@Vt(JwbCZ(>Yg0qn
`uL1+=Wz&<;}@T-yYRf#6wr+(18llY?Cd(v6fOSIkUeSjtR(fvCpIv!>=~@+b5O5ARmclKO2H)=#iD1b1?oSvtCh<B%W8>K@=<42
97w9onw?P<YRq>~N+mILB#9OC8}sQuHsWGe&4jF9kGDVJRlV(#@7>#K-?;|yZM3K2TqFf4mK@{XZvh@p3>H(An^sT|M2pp?^VYtV
_9VonMSYoxJJ}-)KWeNM_>no1^Na)B3`~?vx@ECV>qpoB_5(VS0dOKajx8dDx9Oe9owd+2@+Lks68&_@L!-Mq!B$*N$O(UxrD^(8
Rw4o~)<tRisT`I{ByIxI`YT#8=Red%Oc{C=^OV8pu}hlHAr3uQlc#g*PVtBoS(2nDJj>oZ3otWYTPi74)&BlWAo(C)5Tq#c;}biD
!|^x4svoH`6-u#|3#FM&Wu<NolN9M70RnY>pt|WWjCxIdiszq}l0Tn(H`bXSw>7|smfxs29}Vp?;c5b%N*=PZlOgCs83LU+qVFC{
M6<cM>71@e9vGH!nALwUu$r(fjZDKtf$6<?3nebQm<a<e0`0RN0rdKw($wOu4V=4J|M+&NfAYO>Obj&?CYyfC`xPAl<TbSM$m=1*
R@XNj@Lv#v^EE80dRk8=c)j*w985ES)aYoN+Tw3tAweKePI!IwA3GXd<-R05wj2RWYv1U9i!E{lKkZlqRr0ZV&;U$o3@#qX>DL<u
49kB3xf&z0GU8R7dw2|i&=whkXg1|sXWbejSlX!fLcYmD%EVxGvv_GKKq;Fu`79}2fEmXZDvdtQGtNqidy?V7I%^`q&me=TkSrn@
1_pp{5}_TyChrjlT^($DLNH_5Q@V@o2^bE~y}2dSC|vj*`1x(pLU6RWJL{8T5!V-bn;EuoO<6K_Mla_gK~&6mci;iASUeX37#M~y
cZIKV)n!Ub!!rQgm|_(UVh$DxP@Qvr`guJng41wno|x%$xbU1y?-fW|Fn%7rJ>7+xv~HJ1>vEoZ&seJzh4EqPHs&dgZ%#V)p)pg0
9Ko|(6bP<`Aol7aDBHq#RHvPfW&%r^{1XWU#h(1~U~S1ZXzrv833ihvJre-|U&PBCIUcMdU9R%Vy}{A&!x2=Fe?}Go8cxKoWA5+V
-rn*NAw?O9S8$CUHQdSbntIl=o)C6)0;eW8QH$(uFKEO<6|WEiKEYot4bv=t$=rzij#Q}+3TKeiH04#lg+PBq0a@S<K7-BNp&_^_
jm`WHEW{20kJ2L8Ix=IrTPt*d3k?JGJDeFf!J+i^9fB<k8PUe3Muy9P38!xc3w2>-Q3q4u5TM9x3jw}B1lsY>w=FII3JnAf=n^At
0?dsG536x!(NvhL)CmDlUFLkQs-GeUq~7G<{d~^{AnfSfz4d<v1-*`>gB1n?v!UdUvIPp|8M-Y5H(szi1I{yW0|hl40vrheNdW=?
0000009I!NIB@!*=YU42eVg?)wV)r;?C}WH!2ysC?SrEm)f@9k>HI{0EVIj=X9JtD2|X~3a~?%sAX!-Gh*zT!xv-Qq16-_;IF^qq
+ogmlVQgurgpg#dR!IBUC$-<iYG@WpElAEfD>KLERc<LH|0Vd&(+biM<S9<qe&I-6D;M5B$s_62&PI6GvvlvW(wIuEQJs)RKy<q@
IiDa@c_tjAB)OSxoZd1-v@VZU0Yjp6V6XI0!YuE3+E+8<!P6~p*y1Z00`<)!c`!VhZt&bAsLT`#8&hL)05EIcWG3Lyghhj$v|X!G
Od#Y|ao8{}j$5#zE{98)fZ6}Q>KubS8a-A5sd2LY7!T4(5^lZYt<TIJ^FRO!J7r-opl^0(4Hb-Ga^f?|rCflYK%XFl8hw4H&8N{e
A4Y2P88v!PK);i*acV1;Di1+lgk*@|a?;#X9JriIL{$VG-t$*9T7Zq;ty~rXtgE;_<#9v#Vj%|AGoo^g(<J-FHV_)W2`gI6xdCU9
Phe8|S3j2!K!n}|VHpza#o~Wvkn+6z%*(;A&}wjKY$IgEGlLFQ6*<&`(K(*-ZcNV1NayKH#e-Xh&)u(e5+3J^El{bM$xcH@^T9~9
d7n1r+B`#8@4n+%Q0A4z!9bcUS%5h`dMC$0f109}__z>PqUS#BeY`yWSyYAq30HYo4T&sv5HOlR>i+*pmvJ|#D9WjsSObB2634aL
2frreWL5fY#a+Jvtt;k91@YOc4Utp`ZD=O`ve%u*-8}t37UPiVJSxZIE^aMI3EWg#vqS)zMQVAy(+ekxRBhv4Y5nx1mSq0qn=hDI
)f>s-)?(Dasnv7sFp{~4&wb_N<6;!2Im>;O#P4IKk$GuQ8V;#zyu00@jCgw2GB~<=NpD_M1o99Vq3IL~lMsWPfTV5edy)28dB@-`
4Z3<rrU~8UG`)EfQ0(i<dt(qm8c1$?$Re(2Oau`mbJCBt#>jA@O?J_8Lfz`@nu1M%4`(`W^8TVCQ?dJK2!?4sy&jyXk9bY%U9uWR
9kC4SCP2>O!x@+Hpc_*#1n>lYVn%y*lpz608K7frdZ;Y}h$Xwt^_~L9NybAq3|Rtb>8f4Z@f{Pg;X7*CQwbuBDbk|4{rfs1VC0Ec
Ur|XS*A@+TbjBlY!BSbXY0}Uy>-#b>M~81Cars&tsN~1B=-MQU+GglgqLmtMAnSosC7I>He81?qXmxNEla^jjQl&wMrr@RFNp?}C
B<#m^cZ4?GWbR7uLx{(EOM$=<Vkwnez2KVFc(aqG^*|>D*+mHCqDV@lyuB%EmW3wbuQn@BE+O&SP#M`wX<cWND~Q%o0|G5#3Pw#0
P7Z?ml#(cHHus8LuQfb_Om12N8>*JK)lz5XQK4f`6Ni!f{uRX}hkBi+4nbU%h%(uUG7P81iZ&iFJVKqd65dpI2gCfMDOgegHxAQt
#Gi9u%jB0nMHe>cYkEAEHaCA&o>@9ikj|gAwdM*@J29^ObA_P_M$V8nI`g@u6W|X4&@KTeGh#=lM<lUD?)&Eh@KMKN>k4w$2T=!t
8bMxDjQ$j&aotXr=>J4t?qMJQCR*nRi?bQA%Hd=4PdaJfThX`2_@JSeq9cvP1I$wo8|#G<ysy>-hA0`)eyiMxk={4%R8C>f1lPV%
0RitkKYP$?o!BN<_x#w4@m*~J>tLg%im^uU1@K*9WoWJxopcD&{bx%ycYh#?81SGKx#ra&8E*$aYb+@`ubm1phCcUzV{joRYRhW)
1W*aU?$_gR8<yj$6wYNZ)G>R@Fr44Lf_h|>;9VM2vBz1nf(c#*!gDM|=mf4y-t6;8;Fw!m{rQW8G-KCfhvMujVs0iir`)v6YNo+Q
Jt0s55Gn7>8?D6qpdW_`>Xa{m_s23Q<m@7e2CZ038F)xs8aL|Ar!(XNCQku6{G3(rZmrw6dHZL$FO=z44xn~VoxmWMq^dtY=VGiu
_eGgc3)T@^_+sE$1CXVz!qVMxw|k^O^$#plrro4+h1$>f^R6QF<sOtKfb+37nV`X}^0UF>{N=_BNzj^hX6)_oQ-_!UH)$GMEg^4X
Z7V)c0a`j94yi#s^+y3~rNlwn1$34P5`ILh->nPS&g+MYa(9Rz#J)h!d^gnD?V^j36f|zS$Pbg}@lI=TxMnk4LXl4#FWV$>IZ}Uo
-orvp38kUXVbkpH_;+-lEQ_zcj20*q2)g?Y%7C2_G&qZ+_s~p3sXF)Y_=%I(aQsY9@XG!?4)ve`P6wP5xE8XrAHqlgz1_K!z_{OA
AA3##@b0L__?R&Qi4nJ(ZujUsrXWBa#c^|{az;bAjfbDC#&LG1{C)544YG5lm1{Uf_uVWN<XM1qI+b{8B(%0#cEx|Lp_4{-H0F(E
$4v$cO#}wV)MnUC6@i^>>y<hb0zEz$58)ic2m5VZHR;+e{_>WRC{~~r$t<@wHW^CFur!9HA$X4lXyobj^AU>O>cS^T;>uslbc9Mx
0f`u)$0<IRrLM>#VE%0#QcwV;$e`gR&~x<EnZs~!l1@0QAzCu>mM^m8MDyzp?dkE?5~w!0Pm~;FQcJ2NSJnBhuk+g{awFY(3`_#x
o1uG9Tr)-yCQ3U{&=vu*9>>+8DZyH!Cuk&{Wg9(G)U0$+JL-8j(`jbgWXS;>iV;I@382-g^OlT*;<FmIRw8j^oJHJtm#ItvXZi!T
XVcH@>9N$k?GV*&Tzn^fBUQL}l;I}mXroT&ry`WBY1}5ahYzOLxLP_}b5{XxoRH<0Qax+Pv{>jOEy#Q{B?M<VWO!#w0a0+LH8lbR
7`F`Qvw8m}v0V?Vl&Mv{=5uHgv?9DN^v6^mlbK^8lrEqt49Y6>*VWC+5|8tJ*`2Y{V?OYDAW1sbZzcopZalzB)fZ2soZk!$>b)uv
#umBJF#&EUcQ=bS^7cYq6DiCK7Dj=APSO~oh}J})-_Of*Fl?kK1Zx72RJNJZcSiOVGt&7zQC%l^8AM6~Vrv(ekfa?=L6i%iX}~f|
tmrsAh|?MpFq(-{{nQ^RUW(7I(NzF=on10ik!kef{Qr>6QtAV7AV;b&c$877QXAI|-!^m`!%2Rr(sO~h1&rfNL2H`limeL?=Q5C(
3Z!gqPa_eY#TGtpNv?J1tF^<w5oUvBk}zvP1{L_d!-d`cw_znn0&j-$z`)1nK@BBI0^1&EYabsrf@9AjicPqornK^Lj_C+x*_e84
VN9!wWotx|Pj#KZ@BPkHsx*cgAjcC9xQbqEyep^n_U&xEW)#W$pY%}!f=D$WA7YCXlR%oWM~=;ccv_T@gy7XaYMN;QH*X`}C09WP
xbt&#`p>-=22m|-`45)Ro3{|`r5N2FwWiL)B0Y*{kPhQ|Q{G4c?<{LxqZYE1-qNkaZ)ox#+!RXXYz8_a_sCm0o5l6$``OzU<7ad4
JPar*?J8Fm^N+u?^;G#Wb-9W~XA}kF3w6D#EX7+#8Qe=-S1FuYM}eXrMrzi{doj$cUuCpePj33huLP1T)06(4S-tfWcH_}d{I993
%~}<*t(k*l?(e?pc2MwLQh-&83Y>380W%tiWhsvGO6iN#D12%MwwX*#qU1eRrc*jdQ``MZ(AzbCAl>4{kuFuucfWg@$ODec|90|6
^FjYROPjy^yEEr0Zpbu73neYhY%qyUz`Vk!3?8^$n_nxCaq8~9yfPoR_;Io1xI6dSWwEg;QfWwp?^BZwTVtPrs`cFcpJS>~ZA;IT
H}c)Vr=&%f3#)Fincfont=Zafd=v!kU1MjL6l@!os|65s)E3(=Z+YCx1%F2xanKswyPoEAOu#1Y={dB6EZ7Io`P2!J)Kl*TMF~MZ
9NuCip`842a>OB+zl2_)nd%6%kTew6!2NhYkslN!WvtVLS;g|h29`e2^#jwmo&TP6Ce*;9tK5k#&WF;C!!JZ8^;riI9*56MP^$Yz
xAgrK5$=T!VgYLZ_x4jspBC?<e1NV0g$pH%j*fY6g2pdEjDxN8IZkYy@7|(?XQ%Q6<H>MD1E8@EzagFlS?fO16+*YYh0;0%jU-WJ
)ktODceH=%3hd#dPD7$=Ew}5Yk&!fwk<E7I_P(>qjeBe667^jw&7pmKLl1LJQ{RGF^mZ(B<BKv-t5kYuOCr{apE85}Vq+ibH(8Qt
9QrMJjwNsa)I#ZEM2T6eB}#C3x8_gX{{X~63{!y3LjlF;q2WudCIP$%l+=TLkBSZ|%mmH_2%Y|OjW8!3Ue3Gm7GM+EpHbCDCdNL^
G~vd}`AF=Hq~h8<h>&iI@iN^XLIXrovezEpPb?Gd+AU<198Jvq;C~j^7DRX1gP$K0SI98F_xVcg_K!6m>7oIam<rJ`cD_w2*5@x8
-%rh!$q^($hjtTJY<?qBQr_8>8Z<Hlc`2~7HaBDo>r=Y9{a*3tvMgZKL+#U<^;f>13K1V#4kfMN;Q8uCZH#*3O9@8GRzU&)f<+bw
>Cw`*RN7BGGHIRNbZY09(eFO$orJ&YRm8jta`<=0j}!aWLVsO~KERyi$3Hk6?C$1t`eL|DzAr&QD)Q$w_(Af@-gzN{G&9^j;)x!t
h$*&m)p~p=mpUV4m_9jWK>>#W&p}|$Q<J+V4D<NZv1aMzHI;TT6Hq9zKmi@b<}2cYZ64{KJUe><PCe@@a1L!iQ7g5}M$BJe%O)2T
fGl}Ok34GJO1Cjt!WKOS5KnLT{=moo>0Av`j6VtQ!b}Tm3D)!1xL@ugQ~<E4?7#A+&WjJH`iC4s6E@gIS9wWGCW`LEWf{7go+ZKb
0~DH=8mbOAu~dKZKt61(fGn-aWbw-{zS~ss!YC-cIW-YH$P%WT2gdG?FNRS}_GwO*{x!ZGwVYob<?KZ4n%q3i-#@(8SB?v5J_5>5
$k~oBXP+AXDlDD=(YxCDVjl1zC!8G}vM8ZKTb6-VF*+f#&+<A<nRe~apC-a4_YwWKdi0-^b&0(_Ck{<50*a6swlvu)bpu0AkHw~v
AsS5n%d<pF6*(y%+L8&XyY~Nr2=WcyKqyUaZ^LY3gr`#5AF8qpggm*j8%n;x@hFYQl)Ag6AB*BvgZ0XMBEOC2)rLX+{sH&NwfBmv
n{K4Dhe_p9iBQt3y6H=kHoWA)+r~T$eILc5Zq#ayGBNCtDV>kzhxcqsis$-V2wva}^I@CONtbGi<rotADW}HY3HLFKbw!UnoU}gT
q_p`vaa{Ib`%^)NLeCI|wuW3h1Lo$q@<jpufSN{g^BIE|KNqduFL{aHJ=1#0-g#wV&lTwFZmqP~$o>gC0vZ-oe){G>;B3dn)O%U@
B}eEnwu2Ftc8%p~qG3g>`d6Oqn)I`2A1+^Pljyd}P$@LhC>3%-ols0V98QujR8m{<)D;AjRL=qJL3i@P$36eSIl2VAU0l@IxhbQ_
(9FJC8=CIOyC=U1TR#ziOlwS~kGwgMgyVpfD&^?ZWxI00J&}BK&&co2RDQI)mcl&;QYm1>C{$*;P+`6yCPmetZ+d22BKJHEXi=oa
ISE<dhIxj))(vDcyJW8}=<K(WJ^m==`im=%sn0sBH{76pII_-J+4D!vCH84|1{uLRlN&vhauqlgzd#IcR{Pncg8!Bo3+dDy@Ix99
RYpCB3A+R|&776LXZj=r>6}HrHUWxB#`o%0+XIPVBR^m`0nAg){u2jqOO=JiA#uyli;Z9`wD}=G&?74UpSSpWc?32Wr7Tpz4z9E$
lVs74_<X3rKqH)9HwWF&u>%V6+F8A!g~r{7)6#{SxlhoM8x;ouFq~GnL;vMqyBVsT*>#%o3-;|2IWpy?5R(r7HeOvFQfmH}i>Tl#
Nni=gp<k`-??m$lh&U1Mr4bJy&W+xn{$ov*D8mUr!^uv!?ksc!fW0L)0;^_BlQ&pL+nrjWgAj@VxP%%W(HDqLZpHQzs>T^VdY#xd
DT$s>4v$?()*F7=>Tdg9*~B#t7mT%o9ERM!@_NCmaFO)?=fsd<c?J<Bc|}S%)Wt#rUM0oi+I#w&i-}hFBQUsOZ3VdUG_Tk>AS-K!
B2R+@MPCzP#{%!zWI48mQ+*6}&q6P9(&mt_1EXC&=9}*ouCl|KVS3$gbu<E_`j{0Vp4GY*>t;xa3JYXp17`1<qThYq%D(P-4i-)%
TnR|_)WMLdw9kLNE#p;k2!k^#K&T|wKF<dyaLvzq5>~+dd8GC}RI7PX98d~mL4K6N$25dbX*-$&PDUHIs9FEEFQ77atqRWx=R-z^
*n7rR*B+J5d3O0A45NKA1^_nV{w#aDdL2wB*kejdD2eDuq*R@U!ZHddG@Z2pgW^I$V?zv12Zi=TEFfPuv4_2e*X$haa?ds%Jz;`i
l(Fpqc&R(*KYY8#F+Uz;*nilfLNTQ=!0wx}#R4j|_4;Fq$Rg@y>Sz*hX*|zZX*SXxopY=ozm~_ak_RyXMcB4fMh^Lk4Zf^%)0LRx
(z%eh#2Env2aU4E@sT4=d&#glpmfkKh5e)cd3!x*Fbh%@WML_ipoNN>R-5qwwn*F(qG{4!_sjuExWG*!l;#J2{$kp4UcPCGD3z~P
XfHtv2caM;_}%`9s@+*80th)EPx7hr4>JrBge3f%fU|m!53vI~w-?E)ov0@g^)CX`m8UmLj=3BgTHwueLwsA+QmkU^KkV##X<;ff
p_u!}J1+Vi%E-bZ7?r@_H7*B(jcHwmSo3`bFr6mZO;);;VfF8UvBPiBIG-(n>fytONRyk(2V*yX2Hpd*En`q}j!*2ofru!_939)G
oB%$DC2?df;^c`<+?bvvmd=tHBmJ^@AA_1OZ*(mI-2&bT_8FFgR2nOleNG#$=lmk8?*3+@rRbhO8uLG(cxt`l<52A00(ELdEDnLG
WK76gxlRH&&>hK__Ob9&Ub3snR40HLed8n(+#GaaDTh<@HhQbd11oTLR)z>X3aMyHdoBPT9A8QJoZxnO>p}{&5f!COVG0WcH;A-O
g^c%8>?;9)zVm8!3itFaG0;Mssebhzea%aM>xp|bNTBzI8oCv>usPVr0nrw?uqqXJe4NXXm+IbjO;XsJI8!aJ!y@#B00>JVQpqJ&
i>dX@@0rf59iFWjDKlc6gMug5KIP*PshI&@80@TI`H1-iq&#Q(eY&%k`AQHnRM(TeHk~O0^MqlZw4~PgjXYFcV>)l<nyu;AV?c>j
>0OD=nSRr5S^V!VfF7#)C<b*Id<gT@?U)=I$dAvgD2nACnBK@@0W<yO-I!Deh$67*D?u`q-Y2^0X^xg>E$Ag)DEdWE^IDkTHC=w$
D~n%FWjx&gZ21E$)VzW~^CtsbQT3MG{?*SUUy63BJfLd8Z{YBKdNt41$BQM|sV2iF)`CDri6#<{9MgWfQ@OSNSx4Jo<k<iRgRn4g
SQ;D&!3#JsnSFZ%;driUC3bOVJ9y3467Nn&(zrusoxBT^#@<9zz9ar<1j6ahg~lcC%={$+>?9V*4Gc!ju_~TCWNJo?e@l6L`#`k>
+x?8Yq#zBywJXNKBp2u?c7lC_C~m`ua|m%ID6*=VC;0s_n?O;`f-~n>;&@^SjUz=+k@_*qCD94cV!qgh=(Gx8e!VO31ZVg113})Z
Of`u6+9Lvd=Lvbzrdq)VjJkY4rhe~x%O<+5=l8%E!F5aM=<Cv`!XgaQG}^O_S8Ha`Z;fWI7A&u>66))cqBO23RzD{m*+0EIAx1Hf
!M~Q~5J0d12fSgso{>5<@A(GCNo;U^a<{z@@FyVxMJ~^<f+;s@pB2h^nu=R#C0OXX>a*&C%@&P-yV^&LAO$y47{03T_;E5I1WYIC
n@onqb4fs`UMBlU(i+k)-XB*VVud-o;;jV#MjloJXiTZTsJ4KS9PJDhY`lcATONWm$l&N~hfWIju)=1?YJLNo^?yK+$NFZF^q2B;
9t^9mmi>^VNL@IW&eCSAIMtGk?9tsTK^^nBBx?#C3soMK$U~f|#B#uB=5Aj7F64^GiNK{28)c5kjvWE*E79EUG+6IK_D)vYbu4h@
#uB&Uew?|0el<rN2H!h>;T=?m%vQI3bf?(PnoRH*k>Q1@yLg)a8z@uTR90=sIWMpV<QyU|pK<PAbs+5Ml8n7p8o}q9k8NJK=2#p~
vY{vA7J9<bEKq1THpG+~1veEUqK}g>J>zNR(oLz+*;YmmHVPMX2k#jnBMz?EB%9<M^{5>%-Co6eO2}*i_^f8b7-ml%YZ~+|e^b!t
-_xg^o^>W1Z`AH&h!_I6Oh$0KcEH=nMU)5JcWc9F3%-NhmaZ2L=1jFD&Y9G4ot+C@jV-4FQ#f!^P8k+F5dpym__1BY6TI{T0F?b5
SD?(&Ulsxt4lS}K$D&|ZZ-3?k_aZ*6(&gCJ6$3bK86C-hJ02Rx8@c1pD5JKD0vZ%SGdUSHXOi+9uQ$c#3W+!GbCrz~IgjDyFlacx
U3AM?7P9qbaQVFx2gcD8*MAS4aEKn4te9t`?_;nM0^5lwfJEb&7Zk%n;9F89*)S3T0Q(QF_fGJ}>s~v@Dftsfa}fgD8O-oS^8C_b
gdP#8K9IK%5yuv+w*RparWpg6n~3y$4?<#A70<~bW;<pqtEhIm4*~IqTbYe0e4pE@@zi<84hixk(0>5^zfy362fM`$AVr*wBZbVg
qcp|ZHVmn2Bo2RcJP9GFjm8WE)_B~d9j;Wgkz#2J3%GLDNKY96{?CyLa6>+0(~BS04y*}rQ;~@i#pphI2@8b$B{t)Z+#Lu74jP*P
Cywg~0Vqg90SL0N1_@A&ts;8{Av`!s>)!=T+Frpm1p)j2C~O1;-ETAlFZ$sE%H;wAt^o`H0000009Px93(X@P3R%jy7505YTOJ+;
ha`xEsyz!QJ>?3LzYC3}mMn(=oZZ`T=nmI=-)cixaC{E$R`3zrM2FuynCN(#U2AY4R2o4PNWsIfL9^qt+GS{(zE={)4|aLbm-pM}
K&n$z83VxonsDevaO3WCc0~G;BG6CohE9qz90p6kAfX!LY9!Dp>=nTpmQ|tubBzCC;QS2Q8<D3;T>4$IbkPSfUz$gRwc6DrOIHCc
u@wM<g`YIOrHsZfyJJVd7}Sq9s<~Z-U8(>j6U(1R4q{~-bEf)Ms?vEnz7V?;dgTd$vqO`&#YWc|kw~bjdxw7Ka1(n7t4TG#%b)#0
qk|QIomT-Ei$^w%nOC~nfM;s^O9t1gST`i|@dvmlI5j_fF3lDx{n1lluF+?uN<Qhu*=`N1=Bd#Al<$3EQ2S(-h$u;ugYk<!LHDI+
VSQG>+!9LjB-gro5LO%>c3Y)+&GwRyBGk5xjuy*Ci2VEp)J0r^Ocgx9+jSXO&fEN@PMMCKw|C<U(kuSDFidZ)I@V$e`byaTY)U)%
kCU`>9aN|+m@eMU{Sk%e>nN%qRtnbfTxTgr*Acvj<-gM^t7pigcT{q3TY_*d7{|;EfoxpLT&z$J)=DYm<{UkgpJi!gth~KX8y4e;
mIi+z64<V7iMzCz;&6c+Uwvs2m#ij8`IVbh{XCKLHbiu$Akn00Ln|~S+I`WhUy17igisp>;^yP5Gh}_&xA(RP&On-MD`qfO_nghA
uaR|yJu5L|Tj1FFaBP{W=sGHNieLcvwR^1mFWj}`b5$(Jddev&UmPc;ydzDF?f_;%P-_+YjsovM$gZ}=Yi1If;$?0RJLQyixMQe|
OT|*f*qo6>k)MidgK4jPbYFceaRr);RT-U8G2ZeJ!pboG=tY`U2ACPCjH7hU$F4h0ER+`6?vyilD~JE^dN;CO{$V_UyvnS4rf5t3
6u@!m4oDQ01jx_Q$z)bfM!&`#j|=f0^NK%B_yzn$$iCzhYtHA1o9>kWEL1sMjV+@#Ii$XbY<d-0qH54M=m6_QWBL#sKu}R?Kua<e
S;>}LrdOd`@dv8=`!zB#LJ*4ih=lcKw`AiiOd`qER6B@v)}{~WHtXo!6^mv+nafla?2zIiy=mqmq~VMSLPThfoPmDVG1Y`+LtPsV
RgrN~>@2B#YBigMn-NZ%sv?9a_NLLKUqp@E6gE9+xsx@=<06ei?-5TCjZ=fIq{jK%F3IOpTLyWT&OU6|CQ2p0;mkZj+jkvn;F6bX
axet1A;u7U>-kFx*9B83y3@l1Bn#3>K6W|1KUf-Tuoxp)6$Csy1Y6wE`8VVUd~zn7x^1f{YuxoyHml0WkeBV~_M=%333ze^D{<h7
g$^c1ms|3KR{QN-neom~H*}*KhgRGv!gE;xHHf3RzM$JZ$yu-eN0h)*`|-`7jN9)Md}`~Sx>7P$cUweL0x(?tZgoFDUgS0ays?PX
Px;38bzY?xa2rmy>!Uq9oV>K7oZ<JNEh4tvV%0?Z$?eg2Go0gD>f*+DLY#Y>qCw(+RK{3tJu~Ta7q*_rWFw|hTdktOwC*gDwiWZg
L$DNy)SZie&~JTkO)sUw?vDtg%|^;+OrZi#16T^J37NxL33S0BAz52;<7vypl+0NDZ_{y<npgpOtioJmkdTKF(>qcE?#Ti+Zp~%M
n!&)^IQdHHH)tE&;Ord?cPMx;(A4TP3zc%>r*^SajFRhb<iEYCn=d@CjQ2+;&CXKq`?6h@t@+S{#W@W0z)}rxA78FJ^--(PcR<@X
fp$Hh)8cb-csa+mB#C@axozT=YjzoJ25PY5<SD-><Ib<r;JD<=Tvxl6wivp<4V5v;C^jGP1DuIk<L14$K@)04x`ZgF<gS2Fjry>@
yvq`S{!y&zd4U4&TvfAwrySd15cjR#HFx;P4RXc1UB-++O$&QaR4OpuQ+lH851&Z4Ti2=qP_RoXiW|}0o}`d{%dG-`uzr<=P_F@B
LvKfnidvhUS+){Jcje=gR$7ohC^_L%>D&S@mxesupF=InGKvmyu+-I2d9N+T;(D9&X0!OYQhaDqpNUe4b(&r+=`##;YBpH+pHCuL
>miFkdG9KxGa%$ETx&iJk6$+7vG^y0ZEYqZoKZEaGP#N(4u{v{Okva6Dw42J=iSQ>i<p7W;xI8qx<oF3li;3_Tq0B?%*c95T2I>P
yKMg^)0D<RX~6v`hY}gEzC8Mc)i%<ej^k*X&MN8cOaba|WXR?`dHq8PtB|>_+DK#2;d9{1Q11+Aw-3`UdEBBBIlX{!9)NLe{7(Wp
@KBmf^-BIycdC*-y@}`8QV$4pXG&U-(AXO(+0itZRWlqBwA-GwYr8XElWjF%?df-@M#IYy`{N$WlczgbvAGyB>)_rd)tlX=txmLz
CxsCnqH+ngR%h1V3-5n(0cBr?$q*BBQ1%X8tjr*)EsQg47|h&V2YWp&K=l>w4tU0(LN}Zw%w{v0T21)sCVRUY1DU~N0VCxdO>Kz2
g65<{g8fiB=zJy!rZB}tFXK)UI2mRvk80kcAx4V>PBj2!H-yID5Lp32NggXoyS&qw&65UKI$@tf-Ccz-mPUJnu#*kpO7~5nsQ7cP
1>-X3Wef2~id;6oSESwa)`?eb-^}1RYubR$tfZ`tr{#Kk2n93tGb879O;&t}u|DhisWpx6dW{6opZEs=&kJo-!oMn_O#|hctA6um
?oz@E!rMpAdzg>wl)LUr*pf}*2F}h%MM|5-NKPfqBukyq5;P=6F=y(<rCsSk&GM1~wqxzmo6u+AXHg1hEjCYnn|e%Ru7&0em0~jP
evH0=p{CBja%^0&L@8aECpr!d%rE-w4T%lBc@Kir)g7wGU{+vyMxnuY0D%ehL`*bHqUnb6c3;W?;5=ptrI{^E1L)^MimbF%w>sBt
5NOf*5qFDr-lmj9d;DQLudjHB&#?lIAGah21V#WIRa`z8-NGcB-{y;z$VOH8Aoxo};TFlWqhz^}e?@g^OG0@Y|0(W*#|;;}%oV#_
R(O>QeW^~bxepMZoz#zCN@PP&EOO+753R!gQVz*<rlVfG(}uC0ey<=kEPN)`p`&R3i8fIS8U`uCO9M!z!*uK{oA%M%c>G#*1X@ds
pK~p<=g<d`5~D`~dVT<&IMPq_)4D+G;R^k?T@*ZS9HV0z7{hQ%P2R8B+K}0`rpNY_gv!VYN+hu*g!pk@9N1nL_h1`1OnLL91$w>#
8g-c;jH@PsBL#(qorVp_KzOUGIUB4N$LMjd(Dsp!-gXM{M5dfFRy@p<g3TY%G(C|@0sS#q$ML>zux&FawGs?_KJ25&litA9%8gtF
SgQN=fU{DjZ*>n-FHT-4bg$${A#Fh~tGn=}wJ@eB!0xmFVZzC9DDs|-2_H!yC{~9h{^iLs=RN93(*Fo;F4VD#!%NQ4{l{f}S;5#o
ulTCC`n?T+e9F8YBb!3$EH#{{b`feDl7PIG93%j#OBxyLIP}xVNPD5E+kLDW^B2Vu;qdkGn2%N?XHaxdSYYZ$`Q22zCe1JqPk_p3
tERUu`wVuqaLC~+f_5?}>|cNFJwvM-Qyj{{vPlFqf=CY#eK{meAc=Q;lGCS;>9Q?R9lO$G4ouY3NGB*shUr6?$r3e9TUl<kY38<N
qN0^e^0cAcNfR$h0vKdOU$?OK#38{6bo)m=P0?U1L~6#0p-5b0H}rrkuld%yd<p#mT?a;+@Kv4P%>B<9w9vr|Haot@ggkKIRd8aN
J`!Tgn64Etp}a3RPY|&_kvB&Oyou9HH=&KDvrP49O0N<HA+VWr^{4c)P&(-jkA#mLY2K=R-J7Jmne(e?i=gKZ<>8-<o`sY5y+K*x
i>*UcZF#HpiF!r}vnH)i2MGN(3JEm*wchmDlMZP*FNonZ0{N6f*pX~%dPB2;@(AYvv+{BXi{;rDz|kTKqRHz%Nyu1msHmr6J08|G
>_!7b3G<YX3I(8N{SiVK0dbZ!iz$TPdtMoZRP1~cpgoAsg#a|#Q!QSG&qbxT(bAN@NKKM&-oSrREjI%y6@kMGr|>w>MGOXt5(ANO
Cs{5^#Au{;N`q-cMm=i$&aNxV9lnlJ5~u685Wc(5RZ#ZS9})E81lK#tGBe3#@wB;yU;HYZjQrXVXz@h>Q|fjOREo?5d()?Bg^TqC
RmA=K04c_k`BTFpfNHF}F3=697NNa5y@Cqn<^3pmM?LC+v%Fvr#nSbSiQ7>kjK(zdL<!Fy#HCLf?d1M^6-^vFPivmVW#|mIU@$t|
925m#F+b)JA!hezXp>c6?4M}vB{A%0N_~Ndh?y8WEJlj)jTPb~&O>FZINdfZs~RN~y}}T4!w#E;aM@{R<19MMo}RF}1%b1Gej)=!
fn+6`=DsgTi(?tJn)-4-nGpES>Io?*pv7Py4?_f(K6?i+?JKf@ezDKGfcSDEa9P8F$Da&cF{8F2#6vIOWqkRZM6<kdO0j`La=nEF
OiPx3Vc7tRbYe^ppQvbCLqa2-0TlBf(`{j!;U^i}tgMpj^#dQn*(_VBRZR*?s1#tR7nAq4D~Y6Y#CSqtW`#8bY113fs#!D_g!{8b
gcVZwLIL?}<LI~ev=2|)wM^ol%6Crwu?W1$)KDX6>AqJ}ok)z--kivxA<%w9cr|B3cU@D4Az*N1H~iVn_jDs+*tC#A3n^<k5`JGi
4^eNG(k~=yO)N-Wn+~eSB@s++IEjzV7c1mFf-;Y*;0V9*Oybz*{P$J+<T3O0;uo;E2lqZQeL%U}DEtlvbb2L3L&$~KEht^j(5@xq
o%=CIIQoQXT8=0?22*j9&*4EkEL6#anU@F!6g^y*Qay4{jVom(&UHWry!n_cU+mh&-^r-P+wNqA8&>zt^46H=nZ!K4?gP{KGP5X|
O>{g^wiR&uCk;f06bIQ!TVX#=bF$Pk@WA{(AnASo&+ryCUq;CT^iFyL5WS{$I<m7!V}IFtwpQh7k`3`%Eu4WsV)uxs@OsNMJ!)ee
WsJX)Y(|8(aZKz#0q$zsU{FdC^+-ub;(ED3$7I2;n}01WgSw<oB`en~SbH&+dzIafr24&S6(St#)TgP>>*B)}S^Khdc%=b83M?WT
YOQl`VAR-X)1kkrg0wgowzqh2Q_%cKfX9FvzlO>Ewgw>t^Rtn!yqJKuW}j!N<t<2VqYxtkM*%&y<}N>5srIDuSMCdC^R6H;Ykc>d
AX|KFpG^-IC6&UVa-W&V3J^u-Bv&gwc@>5Vz_DgoNvz4V4l>+?Jpql)GDI~%_kPQ=&KYGcdovHiVzQKK6OC0l?lrN0Qu{I(>Y<By
UB72jByE^7v*<%fS|Jye_aP{3^Wr=yi4yo-fS9`GczS|%rb*{oJf7|fTS!P*Ehn2MM4;ywZti{ri>&_)%{;?PBV(K8cP9T^&f}?{
c-2!ozEfQ7{4xDf+H6+1cgJ8^CD-YU_WoimDj-nQ<7o!f__m|AQKFZU8i^=L68ugMHRa}pZdiLY`mVD(3O>Ms7pr0W%|<fQWU7b~
e;;_+<+}le)z*tT^oxd@DCLX}@dU<250Y(N7y`RFhRZO@a{`==6B2wnPxX+a{zpWzds(g(*E`md^11~7RpCa^*;i}heOH6f)g$)z
nFx#oh|{LIf}sN`#z55=0KKMxvJN@{;$6kEHOo3y<leOh`@PCJ?`8>H^gak#_i*z?bK>T#N0TTqeclj(gzp_ZIY7v%)7-1Ki=2|K
V>uVkX-3^gm=TlVKVazC-*HtJL$J<-lg(C}J&yWK8(~kO_ht2TQ30U|0QvxT?DV6+i8jSv3GgL2Y&$x6BrxkW_{#mdaWr_`at+KN
WsoG4iIMJM-%id57D(gdCpOjaf-Fw<SIXvNFzxE+9$s+vI0meD;`m-b3H|_r_Uke-*}L=YCt@SuB}Q~D(n}Z>IVdio?pQr^ULjeU
9UO5RKaYU+Wqew$1UD9#-WOB~Q45s>h;`OIi|0L+*u+vo2Fo8Tip-WuInLV6ow!15A8>J^;fGmod4<Mp0s_$!!#4rEyrA7>`}grC
CPy`{T3i`L55U1}%{v3ni)pAoyT0&$M5f#bWcB!|NcMQWNsNP1;pN2hX*LTMo2QAhC+6L+XT_rlm&d_sM<JW9D#|b63xe76aUK^5
IChtYns@X`eFelwxEe*qH-L#iH9JXV!HMCd6INE-zqC`yK2M5ZPDnufkI`OhT|0)FqT^KLAO-M)4Lk@uE-kw5icenFD^fKAIG)`I
xln4V--+U60CE?8<3I6M(>_git`|tb+{+qg!H77Vr&Z$tn1^DG>3m;6(Wr=>Gz}-swNh3r#Jh1dZ;H(#1bZREdd{qD^^Y7^Sjs~6
d-V5z;+=W`8h?jrak3F08ri8RH8YvXms|FMTK;sVArl1V278||7J!J;MTii88yvvafZasqr4(^zHqIkeFgRrQ(HZWP1Tz7eP)(R7
)0IHJh)T`oa0BdZRaY5AX?sPytxP`Tf~q3%Cv(|F?EIHC=FE|oA8KDXdNLR#yZ;n4;Q}8SoS*R^9Kr8$29+Isb)a9Dw68Yn5(WVs
+R>xp6j2^0!Dc<F%AUc|F?q8za}<=OlgfuB1M6ZY^lY<65>WcBq^LyE)U2`SqbF*#SGDw8c>1&<`5A4Ih08Gn8fpn`g89sEMu{({
$e*LI(q9=%N8QkqFR=wykfqVO{1>;10u1mmTQb_j#TvL0Fd<?-#u`!*)(^_|&*TMf8(*P2`)glbuj@GQHkZS8{5A>$lysQg1BIn0
jSg^-k}rd7b9Ve<W&vK*HSoTwnmxR1z%tV7h$8jxPuUB~-aWMTHQLn8Y&l}jrCavaJue3&kwYc6nO7$m{yCE`tH6{Q&Hx29+C17?
>UAGZ*;*-jyDe6D>ix6OpQcZb6D}0Cp8{+OLs?biiQUcM<0i7c+Q0l%ef=?d<zf)|OwCptavCp&+|5`+n01tTE&+8K@bF}r&|Q|>
DgtPF%A>XKLqVz>Wd;(Z^^&k04mq*!e)mmfR}MC0h3uLw0~ZY^EJI4yVjm+{%pNDoZ3bb6gcgb)4(QF!>)`4B-o`_lXnSgYStHki
CoD?1@!H#YTXeTQv^Q(R^GP%V*W>Vf)PAoKzTb~3y5ESGq<8u-HeIV+o>wdZV<Y21&6&;iS-$9i*S{LXGL-6h<Yw~r$1&*-6JjN;
T6re#r1&jxMW?<i2j9%wj#*a{>ZVMP<;l3%ZFYWqYdG~UR(u%$lDq7bCA(`1S~scjU&}BmHK$?{Y+K3+2*5(SA(Vb)o<+kUyD{Yy
wG4;V&s>y8_yVn)K;a_XE|n?)S(q34IKJ=R7J2Z+gy8_qzO?eXUriZE555x7x+QIahH35<^6!}vgDDGmFO`xcgZ&lm8Mz4k^w$9Y
3&~~MpmkfZ!P{>Uy>HH|yAoL7to6VsA@;--ZS}05<?6fw<4zf*z*BpAz;_-V$dn^8v{}5PcBY8&?Unn$C;?W#*3e&X2qHDQ-3Y$v
2=g5R`+OySljQ+;q<-=Ll^^{!s*41VaVG~ZuPOm(Ezyyf2)rA8-m6*KAbIH5RC<LRN_J3Ib>6pqo92sT`6eq8Gplu`y|<wHaBmT}
LBbvAaKc8ngX>*y+_t4!>Fz;@0f2v4CIN0^n9d%+<EB@9AoOUUVKRV;?TR*4Ye_pZH2!epZ{{qcYYi?X1KRSOGy`@3gjzA(FojVM
LTj*R3*9B}3$2*|xtcz~1+qApfh0UqCMgKLtQFuw&S40!=(W7NP^~tsvh?)AC&}nZ6koA%s6``kPh`^~cn;<kqQCH26~q6<Yvsa7
6-2fY4l(ZLRF)6+^L8T%j(aJebiQC#oL7=C{Ze`FurT+0d+(1>qG*&-2yM?ucj_VxZGB<W`qiVM3u6KI?Y`phO6SS~0>#%i9HXnQ
Z~qkAwITtH5R;BYrseLX?nAQg!<iHU-W1%O(qhY%h;^O(9U7mfAqBm~2Xk99`Z&!~LyEOvJPuq!vG|!Vx>V1*nht3rMWP@gPDv_U
$Gm%lplp#9Cv{>4a%O*c2>Z%#dT+9ays7jbueNl7K)oQ)hRn`7ag{l>X|%bg^EoTrnLs&<p}!j+1j8Qm|7_H05ZXZQ1ZONTBWEBq
VC6f*i_%Xc6e#x|A48?Ygp3$G6b5FyNIE&NeT|FziRcKVV)vlrS$G{{^yX07T9!Z9#_%Cbzb9Buk+k8~(JZ@ud0GN~9Rk-{=X4DW
L$uxXIlHvRe};SD|14UyLcD+D^J^Rs3qAgIzKyHg6pHZ4)V?F%M!&%qXuQ%rO#>+#Myh(IkM>ZS)NO}u6F5Z676dg%uqsW)Z}{jN
0(jvn-?fH^V0@Exm=IRED^(`fKN&kH^4LTg1fQ_o3a6Cmkf4yrm+m%Dn^kRm0J-dtQxO?c)iNJ%fcAy2wGx(IgZL|<5KebOf-mS{
7-jUy;}l$$i%s3Ldv+HcNY<^R+8X*y*cb}JL|&Oa!Y~B*LR@Ysgjw#0whKLc#4r~JzVA1=>VtB#B+=xi)*`a2uohRR=YbaicVe#9
RMkoCdgQ0+$LBn*3@qSscmWm!Sz@i7W|qr<s&_cF*rl6qMmH{u)D;_11V6C60+Rl}xR>D&taLSMd@dvuY|PAJ_-9(v>Dp&2aKs>?
Xc!#F6ay?QQ&M<<gOY_&(yzqmia%p+MH3La_@Nb`fYOzCuEjGQ2Kz21+7dUPl&}4!1_QUB1wMDr!IND25&<~MDBd}!AOjRSA2rvd
iEa-O2R!7!v91st_y<{Gn#e^Y`w$p0{Q)UoKXw#9^QudjjIIynAju_bJ>Pb4=Z%O&&&Ce{Cz>sIGj7W>?lem|>wyj#PnX!fiYs5!
C-ViZcMTF=atR|~4*oLHZdN!A0=6O2CGZ%o)G|_QybHug_W;Ik0h^ba84FQ}I5pOU?d;7V6AHz7voc4tOq5-A3I!RindO$BWldZO
5F+&3Ppe8(MF@fW#Vk&tzkvt>HRc&gBpqr82c<J8tE~bCA@gwl`<DgN0z@MH1p*=B0c->n!c9^G5@=Tg0tm$cxB)N#000000037B
HMN*LHv?C_z0nfY#4L+j*=S))g&@60=iH3J^~th6s=VuOwi*pB{z(ocjJLHNfiK=;u$-bAX>qi8YuXRtwH>JHDA?;Pz4)2~BnUbD
Z?v}gEFD(?dFU+UJ`+2W{9#jj7WEI+)x=V%S#9xMo**!(`?Bx*FheOG!MTm)g7mO@l*IS8robLHs=092%4X3_yvfnH3u)p9uOV}r
7x7ysANfxLj07U>Z%0=Fmg3VP?Euw(lQ+hOkmY#w)m=u=nJsM3-sCRXX?OyXn!IJ8J29AJMY~+zX{gih?Eg}i-_uX{XTRqMu73tg
-RYnvP_Ug3r<RWU$75lVqqyH>Q;1eW?&6YQBg#HeB>bivICi)(jPkh)%&lUYP0wlo1_W&89LjYh;`A@4!V2ZUoIlYV4(}M+wU3Oo
FCksWbxKY}F+5&*Qrj3)zA{Iqez%^Q!;eFlR#p`~<x7?3jgUi1W($Acbmo?T;P!*fPAP;WQycXJ?`oM5lcj6Uv_}un4Oi!s`A8Py
p){J!b~5u4zmiJm;Pu^)@~2?l9N>g0DaLLuPD>h7DdqS7RsxoXZQI_S5*~<vP!!Zq$SIe5)*P?=23#d3c=_^V1jKbnY~X}wLx^z+
%aCQX0>ihSCA7jgun5&%?%YPxl@Y;RD#&<Un|CHj6JoI|Iq=p|l#+K<adWYqsBi?w^UxFaBF9t7VDX$LQyy9Mq1<xpg{(p~MyXpb
AX;Oqkd4ksG1z@DZQ%6bf&7gU3c&kQXekyFIMo<6v}n_6EJ4@e+O$626$0t-&Q%g&8m61BuqZK}>xQ!>q}*)H)l|IuKV8y({fDIv
?Njbkw2*CMWIsZX02W(Y#>uz#-YZH_D-)4>4en*PR^zAYm_z)&qVg20axAZKSov`yAfF^ux5RSIo^Zwyks8W4M?~cY8o!|iNOxEV
Tk%R9H!EqH-bU=EVo;%W?5kb9E?)9VyBK%^x(R=YJgnaVBK{smoS*Y0Uv3c9d*tKvZ3Lv<g~zwMR7Mo&e_$`&cTGJ>t{R`jjZM%E
*E9T-=m+2>QwFA&eUsF@qv{QWn$f6qGsPd)plm$yG*S~&8SIU*==2==NgtcT@D4<}%SF18=PiKuw2JpilT)dw^X}4`IA%>vfM*;I
#EfF@i*osASS^Pn%>{_6|5PHXF((TYgbp6J_9-KKWyPth`{xnRL{>fjbE4#j-laFD^Xhr|#NkSy2d<>NHurA;B~z{BDT&!DMS?3}
_1qb_Do_hX0!;!)I`O!dxD(mXm_DN8ud!9pelUBNk0}uQ%-r7l&G8XsBn4=-zhk}5m^p2(Ka1D%aI6&`-$i_HCa!Q=BvS@qjiF4S
2=&c-C+_DfUYr2li2(38%Ps@5nAa`s=tXx>AV{$)U#^s>Bk-~|g6g>~U-<U2T|x4Dd|1ozF7oS(Re0NgwH%=YGYMYMXRm0+W>WzG
efzDzKr7^E5dxy^r^8<OBY>7WP_xV2*B!d;a6KShfhUo779bg#)U>SN4t5&$=h?G<w;wpqTxpw8|F%&o0o?Ysv*(m}K!N-)B_Tiw
{Zb2913Ca>3d&>4?u)LsKGb(>A7^kFMI<(&ju@0r2pBrZXncusSF6a^ppFUwlk%aR9yUGo@fe13!xRjfSPJ(2Xiy%j<U^G6A;k)u
%otwXQUVoKXg#sB_xpbhHyl>Jg8z*AgLk)ir7K&8hc~G}_PScmGPJ8IZ7PUjXX?j2FaX6`?+1LY*9ycpv)uCQs#@Or%|>Y--n1+q
8!c&HUb*~G?~!?f{YGUx_UFujIl>yo5^lZ0LE3H`d>-QM%_HH3g1Z^(Ot2}?QTj)K?kPl=AdrRyNFnAPuTFbcx4>5`<qYS0FJk>4
KT!u)Js)f)Q34ciyzy((tZSS9Ewt&;<j3j#AZc-@j3#g3LaMb7dwCi^POo3FUX>}ktYS`0;VCNv3OE%n)|#*CYeYp|mA(gj!PcAg
G$Y=mNgso#(F0HeJf^$R@d6cm)}AoMDIC?S3V6rZvVZL=9OaU_L~|>JUfF~=j%rqkMI6-rC4X+;lh+<_2_mI+mWQE(N~g$3=#IM9
wmMVft+tkA3c+De0;)`3<YCij-{>b$aN7V!i=?AQ?aXS(o7Qg6$C=z%`E4~z_f>I>#=-zWh~;MEMMyDmd6~cn3_H14(&&m|0Zk<B
Yuij5s%l&}jZ|*5PXwG$ZWsS(A=i%7RVZ-z97Jz+iT^Xn3Yu<!0F?{GQ!Pa5Va=S-x~qrs^Ni8+(Jwlw^8K4hlv75064mE2ntPe2
rWqjnvtc&6r>W9+PXZ=4AZ>^af3ol&7a2}lhYVH|xGGF;x43@cJ}=Y-Yq?KSP_oUCPiZ8qABbL}-J5JWWLWoRMFxGAnk1A88dqKL
VI#5locX_=-rlE?P6Em-M8-OTrI+8$pO?0a-LOlEtcJ1>>87X%W<J%`?s<$}!my7Cfg45JM^b4@?33Hh>F!rU_K*WnJCBby6ru13
ouYu<vH{jN%UhpL0p)5xQx_(A(TRlKKOHuXKIskq4e4~4_P&WB{ygVi6F?uKMbA!A=N$TCh_*BCTyGxJ7gIttQ`snztI6%=GHj*O
UJe$O-*&+wpz=)&sKg`TERzzcdM#2x7JwKnLCG!es)_Z>i18!|1^+NDwnDGds7GS9+AWUFsT_SnX#B&!PTUDx_#4D8z-*m8OhuV+
v!pRE_6ynsO#vj(K$weNe)KuRCqrzMQ)40?6^cJn)v$$tpss2jq-D)x{?fxM;9Dv?!`MplcisV%6`eymi3}y+3|gKc&v!aI6i!99
-=B&l)Im%PQ^@+EuQPH8v&{cI)bx+mLgq(2?ze23?6274lXASG0}1}#OmyM*!*1kEqUVh>a>Wg-np!WaXPD$ai}IcAR3%A<FCLis
m~@d#z_i0HRpj{X5PI}}V~N*X$0-=$FSr-4V(=<vMmb)lUuRLz<Bnq&`(|_-r-EDgBUEWdpe5dK;Qn}jz}QQKfl`ne#09{{R$<yp
3PL50XvbxV)OZfvX+2A!2>1*HvuIu1xy{OmK&T#J$CQ@ZY*2C8|56|jzHNd=-n2wKXm@qI5_KvYOa+9kT&V(8368L70yQj3XU)m_
mx{ge4(N;B$>BL5M}nUMdG3I5Ot76+O~lSJT{m=tEI>;3>~fBVLLQCH;|o8xxSaECl@RlTb@s>B1IK}N8<rL9m+?vla1i*-j_`(b
zxjm?R8ra8i)SO#HO@Js(N7`e1rR9Qt{Cry0;!Fpon($CqnSl-et<#7ow2_>=A`hyIXPDvuj8@ltGSbjKS^NBV;{!p$CedCqo~o!
ci*ay@X>+92gTCd+wAo-AaaeaR|feIoobc=Ara~+iI_dDLw!$cbVj7Kr!XyX83txX#~?|r88Wg-0ivhMN2CKEU1!`ptwm+_k;PoL
Job7;pEMm#_jS;;oOM7vcrx0~Mb=2{8)6b#*v#iG5+E=@6o6`!>zf#{hDS1?b+le(WJoOv7Pl43B_!CF^m?l<nptl$F~MaT4kwxV
%cP-;R^|U(e8$&$=e&<`DiHiyn!*=oRA)jU;M|g>%5q#CP>XxFDz1mhnsZ0h<fL50T`_-QkdEvR#QZ8#jx0ZSL2oOPR;mVJ;rJom
(#hP+yu`zeYM4)VPV!POT4bRctYUfZmp|Vhi`F)gQkIF9Tn$GWtMj9lvSsg5)$Ik=9>8hCt13E<!<vvw(<vrs!PLHpC1vw=N7v*i
{$z>%lJB*E01N0vig~B>E>7+T29cYtF26BUnBYbw{a|$m1QJl!j&$lG`{MrqOZ}tzfX;+Y4p0NTFyUk(Ps79lwbk08W9kd~cx-h{
k%>e1(GhcgRZ=avj>YNvZ2ucjFh&X0&ZWM0Aj<rt^F#q-n@frcrrulU+jE*HA9+HCz>Eg7e=)Uk*7Vd?_3eyC{qr*jkCz$Qa1(~`
6T>onf~nv*UMmehMJH;n*HSAqfL&+<Yog)_&1LXSD)*kq3gZV8tOE(BZ*4J-6W^_Howu_gZQJqyO-40oKmV`b4yw0pgsW`PZzlra
(_KXa^W>`;*$mtO(_P7l2sJVx%KA-bFAdAjR2u}XV@8XgoFPNE6-?hY-#<5K_Y!kOOna-^lNkGAj#3ESK^Cp(lxnw>L>_-9y73E;
ppK_dxyPDO_^z6iYIvNUAR1m5E|C{!leb}@Ie?FosVt+94a}pPQd{;{H6p*BmV^jF3OPZM?LWS22t)xWanM>_BtAQXr_pr;O8lE_
i|lRO;e;DI7=Ccatwl|fiBkfS5oKuWFpSvtQh>6Db7VKm?Mc?>;o+i?nr~3F?FmB;AW7*D8O%Dz_b92FmH{3Sl>F->j))YA5B~ee
w+)Nix1iQ}VBKA6F_|Eh%33@^>xJ!kkO_IC9bLK}=XkZ;3vWVZaIoIy=sDl_gyra3+?sqx{WXVi5K)aT;dnFHjb2b84qE$24+oKd
Ce!(a_zh_FzWd@oLr2%lq30ckVwYm4%0dPVBXQCARQ`*j{D#i5M?+!T`x7<MK|kfzI;Lm`#&U@~27vW(M~Z$AgPtw?cE9Ahdaq_H
+s9Wg+byx#3pEG`K_5#Y73_?A)}+LYocLdqXGgB9_X+fQa9DqyZzTy}xnFj-Mu9%*={q5t?>K#whmHMWxTy@)<vaY;*|glKr~yF&
Mb;^n^Lmerh_vHg4IH+7V}>mv8xj$dX@tZiCJ?Bc7$`J&Awov$QKEFrh=_@T++X&JFlS5dFp4X3v}00(KolUqeU{qVoP7C&>Ka-n
nrAWYF{6*+ZCwTcRAz^>@j)K~qjKF*N33o<Uk)uZt}MRu8(DlUHyFJ3>RWk^m_KN=N^i!S(r_Jt96EF^GK|2FN*+9X4dO8$B;1vO
tSi+anzJ@(&p=5>g=VfjN|eS&({P@gd>s>vXSUnsSU&~4Vz|@`o;%o$YM!%F1wauBm-v=2Lj%};BjqzbQJuTXsQh~mdG)IQHohfA
x`@fWK(+MYg8+K*@(_*ng+3tYAxX=;>*?r0Er9VU%}lD^asFCEqk98qk$3k#?U=nYlMONtmH|VJHEFfV1-+8t-d4X|F3Fo8I3gqO
J_0FcQ!kxKSut3TsM7G5&Sl#FtD1R_I=L8^aS#ZXPCaiy<jpLiV)w(*oD(3DCAHJ^hIBS2zmwFky^~};1sr4~BHay?M@TxK_|Xw%
RsX01l=<lPIITwW|12vL*_;PdpGI!*^IP}3t5-(ElgS=#A+OoRzva*X*gSkiZCeO#a#GJ$8gR6LSV-#7NYVl;r2_-dP`{43`bbFt
UFKUS6h%@Or|YFivk7>6PvZOwx=bKh!D&1KRuj|kRQ)cB)3xRb7mCY^Gt%aBMqJGA5TYMHx=FTcO?a6l3f3Q;VGe0Yx=s}h5jo<2
Nh(JdNFHZ99#YY=tk;>W5%IE2m<%;F^cc6@_QLu~AwrXV&f5<543QHU(_3FqOQS#RrqP*`@}O`uN}<!Z+=bpc^%{b$5aE`}$=HmD
NmYR++4cu0pal}f*4odSMB{thJp~Rc_tn*~dwWHklOW1;4x7M#52x%*U4%LXbdOR0aqkuq=|e*GHx}EQSKQS(HjVU*jstdaG(9EN
DqptQid9g)TN~4jZMYBuf!-RCE%+E&2RTTHtGEG4Ij~h^X#O|3^{QScBRzh|^7{R+jmPK(Lw!ipY^H53#I>ojO1>3ZU9fv0)@!#D
nb1)=0W@o{>UKR62zrUPTLL&R`D{OK=|M}sH~z-z3FXCc07Kvfp`^+a%ySZ^#72xpJ7H7MGz9ZE_Ba$o!G_gc)kw-Cv4_s5m%xp7
&6ftNWV;MAjOxD^BB?bk@#@h<YyeXk0_fkcn@l*YYBP%eZ&)`zbj9urm=4``mRG&}0q_SN!w9Y^F5C$hpl=o^-f!C%gan)Lp=N+|
00+*9Y56?9WX&SCT|YMkU7tT;4UE6PVuSW(@^K<oqsx!g2A7Zw2G;<<P9H~KM}*PRg!xy28H_NX9rdWmcA^UpX(u)y_Z7z*Ikmpa
rKZ<`R9z0J5z=q0^y%@%>C^R8o3I@+tW@P#k3n#8nFUUz!>j6j;E{Nm$~CyH&=GTMizJr+WTsoN9D!^`*UpU;B&97g%ND1nRkPny
R3sZ$(3n2lP5qRzB4{K^ke+@u29XIztfk;(S=m$`jR0M^okY}?!_4i9v&YNhB>#fm*r&_R3{J7G!;<0RCo1dVQhiQ>c{C|@^yluk
tTdpt9mSpq?G!`Cd2N|dY;?(5^lNB*ttA*Wki`7jc;WLW6P-7Kjl-Nv7Oyk`&hCi9xoo;kvk1uh;(Uz;g}ip|EPhw2c&PsakkaB5
G_xdEP<|zrIn_&i|FwJ@e8M&}1rpd;u-QACdwq@m%(MSz!>+nN>fTQN(bTaiO9Hk|pO^J~7h0e?Bclgn<K`JIvHeamNAVHVe1_;E
{FLz4O`V*3hb#k-Ux`ooAL4VkHn9C?a_M0WN)Lqj*@?v(Xf{H0(*-gCcu#V!f6r<2>Tr^JDVjk$L?t;pc;IMO8_9@ehj;q8d1iCY
slIiv+Y6PB|5UBVsWA)~JYhkUMs)LSJTrNn*Cw7*EEPMk`~7*t`q<i*28D!T7gnMVzXYCEB_BIDBm34cWt#1+jSys)C6C(a>QzSr
Dj|n_FH(==PVLtn&_UpsLoN;+P3w*l!``gpNDKmeFadeb7p7(_%^7R)lqEQe-9IDm!ggul%aJ^m5ap&LYiT6_CyzAA`c@ko^HR-3
Z7&t1VK8kQZJtf+M_R+*l;*p#&a^rA<`sPoIgl9T0AbOoj<Qd#n^MTpojC`pOD;NJUFmUUA3MgCfA?U45p_SaQLH>FX_Q!QKtX9|
Q=xT0L{Y}$Sp_}9&4!HhE(B-CmDw8^!Fe&G?KCEPXg_WS9VL)eslGMEzjB3t?_fl*h+_SiRY^TqF(%e62wOLc#b7B(ptJH%KXe!S
XV(AVq6-e|b6a0_v!t%BW<-ZX!U&w{cURP~;Vk79T)J`RuShR=MiSLIQ=tdZ4x&7ucHkQHIN-(^_~bAs%3LIkt#jL9W$P>i98k^o
&0r9|yX6GGJV#+1eAU_Jx-w2@uMex?P<3sJg(b~bVY5M=TY0)G7(@vS+lTAH<?`i@#U1BAEj5uMwM%AM<>z<;FqwrGc4TR=vpC`j
-RkBlo(?R#Z0gpZFEYZa^IR3S>lhBP9sd4};#!qte%+naUsvd%mQbuhAe|}%GWS9`C**fDO~j|4ZC`69UqCg2{rC&3YWWlCM&fJn
=GBEtC60**@hKu{F3JYC;X<zmb<-?{ceL~uktn?I7V|EC(yr&eaaHKfifIMa2p6CzX|;6E3QWt&EVss-BUg*eZCs^2kgUl*D>TR|
kbW;L1F{EKNJT!<C<FQly6U+OAz|Br?KO8_GF=&^uxKM+)=)?;m<ZuG4K}~3#)wN??<W=nwdq`!vh8jG;~S{z0akZAlf|rUS>BL_
WN{)Z_CEv`y8|qWqb7cbZs~cwawh`c#ATMag<Cl8nRlb`MGG18?WvxizCa4Se*A^5CInVa+WE@N>u5dm+Q2V`k{L$PmGFCp5#?U=
4K@q%=z#Ws{c_qR3jM3q$!W3LL04{y_SYCzYx0Uaz*cn8h|5x@kmQEw{EMj!l_a($fej(zCR7jAGQ{Nv-=j{B=Ks=x-3t|2OBRNr
RZ@={+EF9{JuCI@3JTB?`Cv#$6f0$hKmJOH)U5~~rBwdLE`rQ=k7VE@9LzqZm`N6>rB-=aFm(Q^b5#6_z1EiT-jCWm9j~3)uuOa+
AXs_IcMaazANlsJ(HBQIJ!RB&^bi+THG4<15?TSRDD5HyyOw>o*)16kw0-U~C1+{mjmOcD_sY=K1DlJ?Dub!hBOws?rc)NFbJD{2
IPK&a7lb<nvQMQNgjgLAt<bf{aVU@=X$L925p(&!p_G(2XAgB^tlIwxrt;xXmcWey5tjK>AOZvdkR=l?^k1pI?`|GUh`+$N#%|+F
vHT5BJXGVX7atC>)2nVMMwV|e!%0_v$6w*N#jY6*kU#mZeIAJy{~leGF%g?jz*n?8-)AggS;3cFiKB<dNKY+A^cL*=9sw~DI^rc2
Atf$LA>ggbkg*Q}c^skAD64wZIV-ds2x~3f67Jxdv6qL-Y|l0GjyO-7?B#eMTIHYY(;P7D0@fTB)*b<u*dZ3Ysv+yuCNxY#$9<Mf
u6G;G@s{84JL;ZOrCp(T$#Y;8-$o1b`D3pwQ?wfgcueiPfp#A9vDEu03u%)+EzS+1)=zH`xE2}>3AvSAXytXRpJG^JdMymn{xT6%
OE|ds4;lQ80X|7rIkaldmM`%;oB-;dwfn27pj#gq0Tb^`Xvh!bW)N|3n>!6gP-wrs3fglIo){omqKL@ljc(JGvR~frvKpElclCc8
vOX6QfYGe#nYOH*%HdVl(v;2yj5V%|oBtOCb+J5FKDJRoii-j{w5VG`6bd5|ARQJA(&qZ)T|o!q*0J)HzPa1V4H$<zL={s)z7ZGW
1cm8~i;+95zffP<L(3i&0X~b+s_ocv#Pq_}ZrYL#x;T+TBNPd|xR&QC@9mv<m=b@WDN#voJX;en|Gl>b{)+gVykaa=5K>KBpcE3S
a1R8LUZ0Jyct>?~Z*GRmq7nm~;1&m~M!s_G`XE2vwL#rC5f%Mc^Ny_P^Bhx6IK*&4289qtp*}GTs10LhbW8)4AhC!L0=47+Ykd?J
$@uawjWe@K4+Atl=7yPDE7`G~=We8N4on_>oa}A@H_>)jnK8KyFJ9vATBJ}wMF9Ofzzql^vZ&eb@K`G{1dzZC0YYi9Ij71RY~?Z)
3-@2a$<@@uX9SRa3j#$2&+WxdYKkq~3J-q^2h1$gRtK^PFBu8TIeIzi*9ifQYfw)b1J3mb2AE^}%0hSc2NzS)c7rTf24pet7QxL1
0)JrMfr$kMGyc+?1VMoV$^$XF*8>I|4*~(60geCw0000009OJ7HxL@%aWz+9t|(xKTYemU&0GjvP#sq>99=aXzj7pGOla@4D9I#}
PXSasH+%CbGZvn1wM>bQ=S(LV&Tv2v_rcbdI-J)~XyMkp3js)6hrA^E*H+?v0y8TI`<*D^fg>v9_QjNW#t2dC3uZ*`rMNNk5{hz#
^zQ&oqkpG4G0+^WM2+(sUAoOr<|BHUlov7}fV`*mT{Ha}e;gL<w!?XO7?YWZ5dsL1R(pdt99DRkDBSOFs65v?<+M=08+%07ys&%s
t5y1(!DZh+wslDgxkGEYglwL9g{t1sbgD<=O-sEVSdF{AXn~=D>%gcU76Df$5oefpPkOp}&w)r*4(4edy;bl%>2Mqcc7^+UQL+E7
3|mGf9`NUwg+k-VR2$nVr-RuiY~MRen{Y#m6=C+yn{XQ`&|X6Fbx*sb<fe$J+sgp|?x8RzPQN9Gei$0G%uiMX8Q4@|P^bLh_R=Sc
r3dB}9}aiam>j;nKbbu9`9n{*rk@9u$;3>*bpt*Hlv}U}?6TB_?e&c57%-8|;!X%;i9=O^mBBSyX<0RMKnqtpX9+CQqg7T*7`Fj*
ZJ%4KztPt?0$y2WPa~G1Ag>T(Z~K-m_yS)5p8rV_Xp2Sul&F8w+mkA$v|%W=uB6>qSEdcE2_tl8QHP7wXm0}NkGBu7?ddIHzF^i>
7|xp<<0{r#LVbkuv$_sJF|+bqiP;nloH*i-*6;~WVP<d|m(HN{h$P3ln$RTRhSbb7`K4JRT$2NgFomyrjSB=-C+hs4RYT-YZ@<+1
{yjdgx>VJhP+T&0gCMv!AyH<&eF<H7BPH}+;~-h0@nsJYkvQOsQlB-sS-J(%VbEv;->m{Ioe8j>9S4_wxt6Edk-eDy`Ov$C*42T_
Z}m3i{;L_3R5Mg#-!R2juGavhJg!p)m+y_=-HehU?w%VN`K*U{mYlK%d3Rg0j4>e3hlL7v`Gx?znpX(jG~Q>GNr9W==P4!P<E(&1
W@*xlfGagEid=;eZ(*}j(X5NK4B!A#Q;bWoPYG7>wHKbuw3^Lj-Nl^}P3E}p7&>>GkZ;>&0R4nUR|?>4!ZocW>gzX8jDrhvK12Do
OPmezsJHugI8;KiK(gPZBUD&Z>SHl>OL%TAA+}2!w&tp-P5JKfq@fbw5JM+Wrgh&4*l3d<-?IGwbyLkilxI^|eE~0Dfq?ELM+?@f
ycNF$6J&H$LJB*#$&C0+Xs|P#^aeIl0?b<|5+a<E`Z?EE@h`I0o2Gq=nRN3?Dx+~)y%v%r@cOWB40#r)X$B}o?->(}q=*JI)is33
9)4w>>wym!XFO7u6gAGBqG5S<Xj6j2Ax&gc0TPx~ZClpXHviA(6w@6iBglv$XFFlqn68?4;BeUo7dozze$e|KaZKK8cur)$#|Ms7
ww+E_IQ<<0s43fI&*vFQL|MFQ^sJ8jY^E}AL?pvf3zDR)_sUm(hpIi&tiEx1l^Z~$7J}(yr?k-N!%_$hQQU0y2}FImBV;D;w90_g
#@m09PBnP84_2Cnk#FL3exQ|D&z8heFvBWsVgoPP#LZFyY0?df(bxV?pjlWn{mG;utV)MbJPx&*Oju56g_-24ddGZ!rD%-vP9Odh
hjr!#+2uUCEEPij+*d*j5~4ejsU&S&6f>ChCZb4w5#aHZGEoFR>O2dbdakSSIXS@0ahzN_2Ft<3Uyd;lq6S2)iwDLnqOXIs)?(|4
ij$#JfD6P4*!7+<@GJz-AVtPX;!49{Fb*?+AAb(t)+ktT@RA-;0#wUT(?!>knu!E_ML4=GE~>{D>7vENKQ{pz3@{Yg6iKv~^@yt;
e*_BayHSG`f-LeZ#3$_c_BS=egsad2(U$T5qz{fZ0Zr^q8~>QhcTfm4nTBtXmBh@YPO|OQv;lzgS^ULSZtcZGVSWHS9BluMN(Kn(
gGhm<9-SDR&?ZHQ0G}%X)s)n(sTKxfiPPbE$?G}cHHJ<>!^E8jLq$*n1$HT`9pNbor7=ZfZD6xaZyCCg8|vQIn1nLz^RX}<2q}=q
{66rDb)gM9>bDjZhcFL&*)vAn;o~1Mfjv67%N5Cz6gnL0fRDDH=}9tA0Xfb7OZ-ElYCgxO_kH&iYKdF{F#lSyzI*P=x3H$}s_!p2
M6;tNG+t6o9Gv76qVI+J5Tx=HC!JH}3bT-ZMTfqpgz(krQ|BOjG`_7*0&;*O=aJ&+F>0b3qYfe7ioW7cDj2gWdFKM?(1LUyO9)jk
Y+A38Qt0Zeh*T8(UfAaua#J#z-Em@s0!nF~>xdCY0Q^wu<iP$xCk}y51m0CyeRh>I8eh-pH~1;+L>LQLrKIBO@7kZELGM%u-QHgD
%A4>`8ys|Cr*OFfU@w+Rm~}LhMh(<42X!wWm8bti4Txvt0_(!UO@U4V8v@B8Y@d5_9~BT?%fa$N9*$=x<3Lcl=+B)m70Nbr%lq&H
Oo`|K-fA&u!d_K%G+>ksZM3wHh{GBN8g#)1Y81rnu?tSdOdJQtl1&WSgLmT`z>+8^XrOyL3W#A>A-a5Y-20{W#fhNN`yb+dtB4<{
`ltjchPnxS7y`Q7M}>(t_n|C}N=v^}J*6}n6Ka#QTsu=*Xk}PU0YBPEG9D6Hx$HNBErMoBDO-^Ed-&&NLH+OaZ+jRl#2r#0KDfE3
h1u<k))hYhj@x!N$Mfe2aGvw}k0NYX%B~b{jE#W6xZ^JO+e{0`F}KaF_vr2=wt3EhR<Q<oh|0z7CXkQb5%0P)Zad=^T7hj&MTDuY
xl?^K(Z>8(ZD_ES1)qR2=BONicK`v!MgVPD_!L%jqa#buw;D5SxpvWNxp?cLYw_j@>1Beto1Le|oQG=I8=Ox_LuOC-0`^tgo@`~E
M9|Jv8HnH_M(7~6{`K!%NUM67ZF57{OC)n!i}*_kh$K|?9C*5M0UmB`23mXKEL(V`sa#!IlQU;pitgZdcJCggbrI12Cn&a1=2RD8
D0R1=7)pC|H&mnP%UPA%bj!zmi*v>DJJw2YNl!^t-Z3RnIv_1!fZH5w23kuuy8Tq;Y>j6u!6PW`O_t;-k%o}~$5r4ZXLhB0%;9?p
$9Jx0m7tf$6WY^0vGk*s*|Kulb4ms>W8mg7MAN(uy$xmi(86WRP*mWRwiu_(@)UAZ^c$SKx*A=bwL<(X=w4KlH+^g3Hdn;wUtN$)
1z)Bgh%Yg1CE{b+?}r2pNp4pE?N$Wn);L6{a_BVD2d5y-G2f+TGXgYL+44!sHE~L6Q#`}quWCGXfoSZgow{;T82MG08n--vlzR4s
|7Z$sbFz1ss&YvIr;Wq^n0e&NpUC6n&$Hl0>G#5m5xzZnB8$qVZO3OJC}y23MU@bVWSYuY8Nd#NyuP$GZbzawZ@rLW<1f+$=he;M
a-jjzNHbabod0h!D)9=NTJDvOuQL5tph989n>Q;cJNxxF&M^4q2$W_h4>V4G*aglZLycM)%<i2(pkSi6f6u&6Qcx?_8)Odup-0})
!3zR!L<r@0^p%R2$TP=~*1+B3S}5UAm<7RnI01RjXm19!U)dJ57d2UVs(Nh*Qyox*wmeM*UmnU&cqrDjbn_>#=|>*v^KW!I8vl^E
B1YGQ>pt3PLc7Pduy6BTEX2ihPIS@TK!e~3kQCFOk7PI7wdk|WTqeo;ja6OZKn+mK*fO#D7j0x3^hPYD$m{;5Vy)qQ1*^e-zmmmj
mmBQO4~ExRPb)GNHXggpRxvirnOk<!g+zvw);zTY7MjAoln)uid2a>18aIjqkFootMhi|!ln&mpvbrrV!9}cdR7{b!q>Jn;(HMoV
oLrhmP$J5?xNN0nnc3@NhA1b-mhO?FP8c>L2*fY9L9EiT>8Qmz+eNoUCWS`Zi2}PhVVEc9!7$xxi=1w>IkT97SUPokfp7aFX<!T{
zhr)8&NiyK68t>amaK$P$SM)XNv)?Stl(PO%fH7$=S2j6%uSTc9_aVU<0esDC!v8lg_-ZIw1Q~<{Px*ypb1Gb75KKM7VmEyJy|PU
QbX@WYo9KFaYL}aCk;<YHcJm(vuhMY8>kstoS`ZX7G>3pVmM|UIu$nO^nHOg9>$zXK>A)actCe%u%<%aCNk|;89TsKl3g<O>efCi
<0C|eHhj>NB*t?<L;+3|l;Psr&L@_1md_$}i5c@fDJ~((pQxParB|ofm3-t(KF$Ze<cf?rG(3~L)|HK*s}mtMdWS|R+dp6g1c^TL
CqoR2SE%J4<hJrM<s=q#RTz_yD_sSP52s<0qZnf2T$z{Mm5)%}Nnyzh;Q(0-v&OK|_D7gPHT%xJE^A^)ug`26heC1{{Zvp+AO4@*
pCIu-dYjK_AlfV{k1?~4BO1SX1)NeI#LLvyho>-y$`i_f6WWLE5%QOU!;ArvcqnhYFnT>;LIqJB2Xosu;O3Ur%f_z{#NE4Nt=#a%
vg}2uSeXQ0Hi!{gE=kgf#;}FYQq-t@U)ogf(l`aBKDW)k&ed(AyrnupB3X~Sr7wx-DGAbdeu8#ak(r*Pn5afo38=*1WSGbm8HvKp
_<^KPyuh>cv*k;7>P`0DY`F6}%s7+JF;*(zML_}zY+?9e-LtDSRm?n8N2r6ZQ@jy27-LBN{*<F+5PF%)raIzm;^)`EOjivv198hU
-WrKK9_n`gnB0wNKa3kd7dP31OShRQ-E-4BMv>3eJ`i2|uo76ffb0Qrf|Zko${SGJ($EDbKU4)=&*dEtnK**@&<mShal_FxfI;&B
KVU8U8aooGx?nT6&>iBV+odcKHGKEf_$dA&2z2N?H;rTHW18|Ke>j+93FZsLD<@&Uf1PsP)>0qdlJ6<PKL(h+Xpr2Y6`R<8=^=mp
eSqD<%`*F+^^~~iLmbZ9Fq2$%oZ^W@kvx>FpA_r1y(;hMuuW@zDO}4xOz4SCJ|4M#mxxL%o$`12ZG}A)L~4tzyMqQQn~rR8C#Qgl
I|Pfq@5v<9+CT+M`FrOpnYL#2i=sH3N2l#h=?0@d0)?8>39SiU0o3U~DlNbUv<(k)?Mks9d#3A4j2XcmCX*A|&`_ct8n9|b^3Dp7
0{UZ*flZfa8ktOWPry9{<o8dL#cLyM@rEx?W&GJsE%}l*$<3;>tBiGusHMJ0T$0axWXkW@ws5?<>63C()pM`ykUrRv{M?)BJdfI3
d?f}A1kX2P%Qlcs-*!R4a!A@CnmW-6v6vd%Cm;!7a&EFE!)N~HxZ8{nqN<8nqw{{asYT+eFFXPqB1Y@#&|D?m6YOFb>Re7azvP}{
tx1aq3WP1LAw&Lsx7X9m1%HClM=^@A5|jWtDoS_|?OIGIiQPLQ$>?Oslo9bgyJ0{Hxl-9o)*Z0Wpo(<s(q3|0DOVdt6#4~~vtw|y
p@FRNgpARse6_kVif<Skf9^WfaaC7P4o|f-PI6!%$S^QbxE_YPXE`>>x$H}Qc=aU=&PJRfepo3dzeM>0CS2zRyKExo*KPHPQaT1L
c`7{y^5aI1=jj(7hy8Bwl=HdSoe({<i$9fuZwN<^k)Pwz?+`LQp(HPA12z$U2Lb66pyq3<IX+r>3&$mf0DdMGbopL#RjVL2&=Oy1
=?m}lOxHjvs-)u-r6)9=zphv3PgpC*6Oej53mb5avz<8sSM4uBy~Lw?4S;wQF+5*k9a+mW2y32~j8k#dU1Y3VSO|3C3XlKl8^<Q4
ZKusO_@aQaC;AdxI1yC@QSKL@reStrty+R0d{85VR;Y!}JDVBpL6nT<im$dW5sJd-k!pG|o8G)a6Y90KiCZ#+Qa40FORib!9!euj
eCNa&ea^hgw}|VI!Lu|V9|2-S(TDr1O$)tqHC?4>y!#H~3)bCj%r|xHdp88Dm%7LJs8&Fw+qkOTO66vg&MvD=T^s{eH-w8Tg(W?a
*6+S0N9>%}9zJ&xlU)N4r!g)yVKycy3((3Z@Am1X^QEOTRI@hVY&dv^HtTra6Wm0MlfzQdl8Ys6c82y<*RGE=T==1nE(jD>HKOi-
QW;;jV<FX3VTSAb60J<TS&qWEok6UE<_ctS9&0`3zt&sb!7#Q7xVN2u)@d1@S+q3=lReX~XmXl!s^7p+GP`Kbsr}Ms{6i8Z91%Mo
Wh*7$jtdJux33186<78%E){v|;s7E^G$jV8oWA3+9jDuze^lx;#Gd#acW{K;5XnOQ;~7^-VQ4Gp(xnJ&`!T>O^d6@IVU4Qu!88IL
h6H<_>%p$|BI9>&rGZ|p6o5jift<uUgN9O|fW~!Xx|I^3B!CxK^|jQzsZfrwL<}<ok+l^_;DpasWQ%}=;eDhJKA?CraGMrT1}CU{
J*soHy1wZwk^jy3qJ}soJoVh(WWF*}hxu(@e*rFqAA*%eUNg*FzUL=6ArN3!;nrCb0RynqJeb11w&Yj0A^Nih_=mi?Ycc^yZ60eT
uIWxr-Ucaslp1TVbT3?_bd-M$z5{6u?{7mxGN}c$BVMd7nTfLjXO?B7F%9d8+qsrmvre6|S=pAd<~Tsh&MoSfy#eT%7-B=y-X!V=
{`Z0}wB;dR@4ZB~a$+!6rW#Zu$1e!H6K)kUOQ(N7p_^b|j&PG}GB$=G1+^2}om-1;13I}-N@jQVJ(3160jtQmae||aK2#`C-oNCu
kn9%K6l+u|ehH7mOgt%sqhQ~j%$l+z`T0N@+5A$UFA_-F)0POOn%Y6;4{@fDX(``2bb}W0h=lak;C*-EE<?Qx!3pWv`3_DqL*3U8
E<nkV^c`bk#hvbC@PyF&A=$;*o(ZBRdx6Fpo;}L{k<>^kx|}Mq$RJ=2o_5kM1GStZcrZ^{a2)FXh)ZLQg`u{p$g!biF7jxQZO6el
%i=Z+-bXQ^R?F4S+gvRO{?9wNT>QK^t_vf9&E|6>@|a?p0P0vN^F6WmxBQr9qYu=$<_`Kod=;{REW_}r<gxg42hz%LLNVt*b#&~g
@BYI9%jk@v4fOu`sSPcUMbhi<AjMc~3oHb~`xUf}V7asgsJEgH_Z^`!JZ-<9CCM@K(Gz=-o#tsIH|At^<K1qyD)1{5@O>GnmcOw<
jTfMDi^HR7{h>O-1}5#a##|=xLW26<u<G~y$S<o!t{5t|i&UB!a-r!bpt82*LrvIu5u5fd7wm45E1arjdYuNJ-)H9Bgrwd}uPOtm
<>2Ggk;+nls7S8kIswK@Kn*O8s?Ge4BX?tTT;|h`%44$6%O4rZDJV~V#bH<$8IMTl&p08^q7BI}p4lvzE7MkR<Pv{h6#Nwk_5DRh
I!-8DVtEw&_HzzG<Qgk=@A%|2IM){w#{^69FOFEuz>+8T+$LUBPeQaP1fS5*R1-#nUII{A9Bvmj{kJO@J7gv5?JU>JI)338qv96M
Mq$xGClcDBb^HKK>grZ+>cTrtZv;$uWSm+d^mx-Q5yc!IQUS<IUg~r0CXvrSAF0#LP9DsvF0H@#CeH8ZESbq$SO3!4BPSm^u|(>o
a%=V`1E%|aku-Tw7J+qZcqKOu7p(OCZgbLsjcC6z{`EPDn#7yH^nfJ{XSN<;n&Ur)zsF^>K)y2{PF3O@UJySF<%#d5b*rICuc=>0
B$z;3eLoQ4dv!ctjFrabLNpv7EZhWH=g?s#xY|*X3?Q4e9V7u<Luhjy<j;rYW>l~3jUYeJr!da+%R$Q+ad4wsQ!LbVsDdLH0`Wm>
LHj(ykZVCw%mRj2#R_{u2~Nde(rT2QR0Pqn+;$=%uGhZP7_R2ZpoZe)>Nt%r!Gz}H9>m7H3zJMaN+aK^-68}4$-hdu@#e`VS68hq
g!BFDF+NPo1cxQr5p)F>3sTWBArr380&^jbr<Cst-rcX^?MO%<e_?(%$RSf%@n(IVu3#WpVNeaU_Ts=25K60mp#a;HR9X}3sFpR=
3242ls}t}b0#prRsIx}h<dP>_Ce{q#nfjK43xaXYARNR$wqjKk9}JyV*3>pWjx#R(W2wx!)@~_a<lz~3fo5Hi&JoJF9&NW<ua0@F
>j1wLWF0D5k*GQ9W!W1c>h6xsuC%Hi0R`_Yu)JP6b0=&N_ArA3<dfNVR_L`NpJ(Ng5t1DV%lf`@#=W`RK@)3w3<a&{auiwTeD7=;
r8Hbs94TW&9Ihlw^q>!Lz^PZo^?NRbo;d1{)FcO=j~niV#1Q;IhBY58(81v~4T3JTx4rvFr&#>HCL0Dk&vRsY4}t`nHlzleX>$SF
%@(^-WfneT_!<tM9amILU_KTW{5@9!h511~)r_Cnlz^v?8PSs`Q+reJh+KlURe&o=`vhE#*6foAMjsggD6yqCTYM|6=dg^*gNo^$
a{`ClAi)O27#hk=VM7m_!e}{o<0%4OgizihJLuw%WET;jOqsJxTQ%t8gdi_p<N`4c*<FSx*%t%8HJvj9Ot!;Y3u;=rr3aFi_8LtX
2^J3ErFPz+5~$+TQ~_4lFRv*|vi{P*6-F;^(<bW}a%#H@8NkhMKqZAN)an%hZ^ia#Hq2214_3Dn1~*cq`vj9?6bMD!NGQS~RU)X-
d~SGNbeB++M-w`y5)FL(ww0e54#?QMgMV(E3KEc`(!o*m-Uj&JMqt;@@Y9+Q5(G4pR#?l@^-i3%x=EzlS6-PB5^~{T^0tihmOtR4
r?Z#3w-8ZWH#WTAN8P?vLx}d|;{*@_KkkuP?R<IY|HOoBHiiNZ1C4~m?W(oRXb@rH3xh2VKGoWq)doNuQuhxqmmLi-oe^}V73}SS
{RB(E4F<I96s>MXttcwYI}Qtx%QkJwT)?n$r0omNa5Zirp*p(^;IRt=q2Su0R<>Ork9G<S`2v*CqLYPZ5(zd@WC(k@B#=c30Z$@T
=kWEqqX-ARNpDh-9n1$4qD5s4-ZlnwpRugV<pu&3D>=lg1qUMS+IR#uACC3|HT@3*1qJ&80cZhs0000000011DfI&R<y0+-td%uy
LB9D$QJ#Y_)l-0Xp~ofqis3`gyQ9f@k;Zp5*2WkZL@~$feLIl7sK0o&yemm2_7E30bdS)N5tCzJUpXBf5u_^U6cdPi&m>k@-q_e*
Ueps6RI$KHT36<S$0ju~%2%gR8?QD#peS9E7~MpHkq&cj)7xhIpzh&W`Wx4JJiRz%cfrI^BaN;*j=9zR;;qX`sgYrpv&bP5{b+6m
MpZSUYsYi>E?mEkjM4TjrC4K7{%6qGabX1k3~Vtc3eqB^RBtsntq?a!%~r$zu(7$Z*Mlo4z)zIkB_(`ZXN5H)XXFe;I^*S0pd)kT
VhQ?HNJisU0|f*MsP)<9xr-8sbfsm_iR#k+QbwLHu4L|%VDm~BeuME+xEOa&$*7(9V>Tcv2uA4XNCtsKy#nE^)z4BBzszfJdk%*N
Ok&(<6T>nrEehG*?$K2V9PeagMhed-teI>jKmjj5CobFP?Z7Dsgj9;ibr>IZ198lX#TW5!QgjR1!?0S%hKz{`lVTYzEm`Qo1A1Ub
A8c#P@r1u{q1y36>}_W$&7fnLRTT=~Lk-HCHr6!GgO-IqqhA%_zGJ}NZSniU{Pm-BN)#cTpD}nUM={z(h|aW|f(5>#?{bh)A&{Sw
4Oxz>Y_T~UkII%rCc=@qgz0DJ2+*9){?t@oTyJ?!RBL`;Zjc<GeED>797xmOz#=6#M2_uO*)g?ZW}=yuf`BdUT*xnvx6rG|Dr5V-
Jmm6WC>`rnsG6Q2)w@jQb;HW`AfpMe&5TwZ^v@?$TiropI&x#2SpJ+~LN(B_yR;#oM8xel(#~=eJHz0>OIv*v&?gMpDv4=)h6mR~
=(lwJrU9C2!};3KpO3w)>&F|A>1CSh@W{s>0rbBN{ujtUR0I!9J1!YZdT=zVqtgGVb-_a{&xoR~LMLq)`1XG;I8Q+OZ$vM8IcPSX
fUI@Xg>K6;(61dDStpm9weV<D)I4*H$(MMC4~h`?)6E+7ht1yDfK$6B@PS-fRe4iCqF=rQCDalx{$;P%3Dtyeg4cN!F+s8EfmL?i
OGX0<8(N4wL3^t(p<$%j`6Oi3Js8lRO6~X!a8{5Mry3G`Ej`dwgviik=u-(zQlj4MsIj|2%{4W*J0FzqM4WBcv~rY-HxWS7RLH&&
M5hd^lxY#=J}@qY4k`&wrm@z`(>#8a;{9GU@k=aY65S))4~Fw1<Af<pjOYz7%Tl-t7P{hKmsXMSM?Xkg*Ci_lb(`vp@0|#YDbxTN
)4je`AiYCa*UZ?`T=fNba%~~d!uoXVNxwsRoS{&ZflHokSPIQs7$SKt;gy$Kvm_hSQUWgq+jY%)U+5q_3l3zH;4bFaH*JbNWUoaf
&vEo7AY&Pz+|esA8?%qRckaR#qiYM(TAt&8)}L5m;>kDUDbv8oDLHd}#7^}KE6B_Fy*Rc~0k<(M9waX5u>}TK2C+G8pZQ$g^M}u*
WC1}t?ma{QHco8k=dHeCg@aZ_DxMCDnFz{D*}P~@s(D0NDkW17KsJyo#_y{pgK*oMiMEaA2cS_0@l7t}N!VLK@G;{#y&p2Y@gA0%
p8r#Iulfvlb1eYi$O}5J=*P5&yCT}MjyBiER<$G&2AQY9?ng*?NWSov=Ek990##jGMsTYvD4LiYQ30_dviUspbDn2;e1CSL6N^gC
LHl<7JdIjZtgBk!ZTH#*p%!pBtw2P7q@PU>lQ;VN#-*P4dfcJ01oE<`r_M!ZK*qWRDrF&zcF27FA0bc-l`wrF)9+4MSK48er=B$e
GFEaPWGjK|K7xc6=JgzytLe;VTokj<Gu4Q#sK`%m#1AfKRK+bJ{7B#(i3u2ES<{AB)WBxp2a6H_v=*OG0ya%6+FF>Jd<nY(N$kA`
qXrp`-<DV9kcEeBbEs7?c;VTmxFsycm>V?V$M?D`8bK^vzQ%QXL7~ESxhB<C6h)y_RdjTzLgMT|hP*F8PYO5wvEMaw3RqlgdD@Ps
6iNtr5D8tUFgtZT%h`<DF;LK!?3hadpTcN5;-(vtv<>uS`b)(lJ??Due0ww%x2o3w(%>V_`~RtH`r-qMPXZ+6p7?}-ScF^|5catG
2Q38UDtx^IDB1)lq+gg`;rt%-%2h90I{w^34@-rHvg0N1JT;c5*7^?9<QNVVaUJ9-KWvp-6=W}hs-3VAP6XNrH8J;rW&jrF>lV14
s{rMYoXKaQeS2SUVFK7mPTV6VQ_^^5yUX#*d9=tsBvik;bc|7DJ~rhD-g~C(p(#fAq@_+l`wc89<VlxK0qB}bk-ECP$7e{!?(=xk
_DW2zyXn%YNrh=Mlty1P<^sFkzRfH4=L{Og>3Z2<N7Poe9$;WC=^RwX;kJszaYZM>t>hPH*=nj)3zkg+J4RGyd>8Ev(%MKr-Y)&N
_HHEb8uj_ngC(CZa+!_5N_}`6#Pv7tX4lEH;zpTpO>|LEbX!XN5{I4DYpo@@(>JJjS+cA<<=@uhO#wPynrn-j0)Ct^0#hwzK(9WX
g5x=aoG=wnC-M%8_0ul8jF^Rhb$%6)s}6~?{IeBXvDMj(;qHqqTB9PtYrIWc8xydTR)KxISEEb?#c1oDB?fqKri^GA&?3=+NFYiI
j(BqasJJeRxG%)d=0C}?NOmQ#H>g{fRD5Kp5bo_#I8JV<+YmknE@cG{c4#oevuex)*gPUj>4|5h#ksoWc-n)Un`SULQe8wu^+eZS
+mhUpU!kZQEftf{*l@Wa-#&Jc=&SKnov~!YoaMxdMtPvQ&9ekRpYz|d(yBkTCmNbd2E0+z@sU*pQSQ_LH+RXiU_3iJ;><3-V_fnx
!=a{s{meby_(GhIktE8HS&9;t4Ys`<z_Wr~b>niaKNDp($Yzcr%4wuk?<A2*oI=2mRV*-;>-gZpJPh<6+_>M%_h{`xnxO>9p{)Hz
j_wQuX%}KY_&i&agu%14O@ZgSa$KyF^2}8gnKnoiy(Ptmh2-p|K1E6davfvOM>$tm+&<J*u;i#dmH$%$JTbAeY$;?BD$c%^!GEws
i6RtbKX|s3Nn~R%Z^W~>IKwK6A%?r|<95LcZpNb#sAQqsN=cqOg2~_bGYqqt3E!3?<(M$qi5|3ioVeK+k{B*s1EGRP3De#Zh`!pn
hdy+T9f8pI>gUINh-H)&-GGu^aPCZY9SPgN4y0U30S4s}{fRVrzN0PGY@zI!-GLWc<>JR`QQ}Y)NOtca6wgltJQCm`m&LV|Kv>Zt
v$_oV-|Ahj8<*so_s2XrWGuui(zA2!KS)p=5ZO)>C<i%dv9Xud<s6w)!(X(Lt})pCFmDu+B1|ovpI)2c2?G8}{u|u(r|L0#vQ(^T
!{?%G#m`bPuMZd$2y121(gjD4o;t}jlLw%018ElNQ7F%E{U{eYwBx+75D+tEb$81$HcPblWlB@G6$TJE)>!QsyH*%OCg#LKN^BXb
GtB>P=|kY*Y-&d`9F(vQR@FO@Y;c9+&IRJ`uL74tm4)4Ara^iMF(d-j?R<KviD9<4by#WYbs2acvG$c<`9<MuQou<uizk`vwmFC=
?s`TD{32b$swI<M)Om|Je=Yj+d^t`pSZl3Qp-5~8_%I?DZ$p!A*j9Xsw}Cj+9t+hXa@NVGsHzC9j`{%>R_y~yKmw*k`9>3oW^*xo
MaY}CsUWI(@P?&xj9uxY4HE<ML^Z=YrNF5HBPzRgM(jko2EmN5RFE0opzoGP5m-$?^24`IBnf&Y)8l&CMJdl+iPum$H>D-_>Gc<U
cg)(+pCj;;naw$8nK|KN%@t~%cJjF+K!+=fMpIz&;?=DDBQ<rdqzrzHD9?KL5yuhEXA(sSN@%gpAAHcHVSC~H@>*BjBuzk6_@Zvq
>?pVBYCw-08(;#nO3biI;V{~AJwd~s$P64^^Z;Ng*T71yS;m}SDVCi6L@G3uFJAIKIN*U(KnK<Iuc6uuS5ZjPqn$_a7jfID3}1jn
8JU7)POy$p2nznX$?Q7U+7)~o^I+D9hUW*-D3nf)S40A!Z{O@}t_J~7L9)jL<8;z*%yKM4Z5vC9QiS0^{SRGpopP;J7U*%MlT-BG
Hxf~Im;aDln2kq#LV5Ik&C_O1JB33Q5{G%BS;aB)K>qw;_-hzRBsI^+{_J9ri<-m=1l{afMJHPd-lg<LQr|d!_{4uMgXHG>+3}N>
+l)}GN;QlcMJhu0T6?6QGnp`{ln&Ky;ZUO{5x7qEJh|ffh1yBE2G7VvlfY!QhWOFwC3~qDQ_1KLlMnut?ADL)1cfSKV))?+20{vC
&L}(>e(9nY<aK$jg=x&i@8OQU`@GDfphnKM9FL0uQ^N<!{}5;unQwrJ9&X#Zw5Kf*W<_JPiDf{N;rw0AK~ks53^2Ew)nZ4HQJgfY
9NY{J04^;ZrdFNp=-1fht9q{LVO%j@dV?2^{nWoNy{@gWXlo(RZ6sVRpc#%(Mms?S9KbfXpp+zxlHK4s!(s0WrKd$J(c6DL0z*gZ
Xr=2EkWE(7H<@_c3eq~sx_e9opw?B|hj$cB3oMrL-t&;AKsJizY|17Altd@nSeuE)deQP1L;zb3<UfaOW!rk9zwt=ToZy&mbe;+!
j;qZVl`sl8L%!c0!d>1vk7#pO@IStZEth^?uKq!+3)g%At@MEG2slSO^sWv^1D%I;U98&3r6b@ve)c1HGh~lZyC2!qbK2z)xHqa>
v`$K;Wj_!%8OOBmTG$3J9%I-B5A$|RtNAs0EF!ISN`30_yxkWKksRfFgS|NY{z&{&+P)QD4&>83M`c+!6sjo(9X>x6w(L8NRpXSG
qTV2=@ma_BPVyNW);}_|i+4O3&_$=JMv8)ym_w=?0sJ5O6?fvY@@RTgKG#Yj86LJcJ_b??@wE<<n7v|}{vL1j&VyVg+q6tzhsjZ@
#rQMM^&~3cB*_pnneETtkn~adu8AAT?C>D$<FH$zufZNY36G{>CKLzW=L^r_$0~WpDXo)2=d}h&ix(XeDIITYhYUgMdo)1-8vv@t
d6$KNH4%dgMX__Kuxf>BA3XtiQgeS=Suk5pUx@n`lPE^XEJ<<o=&Bu~dxfxrppBHgya^OrT)pABHIk@6XYW6ah#?Qf@ZB^mL>?nN
1vSr!IowpP17ibI-^?%Ia(=I9f!rOH*7xDmhDqlGjxGSwRuAgYap>2vs!=HXBJ{z+!u{&G+ds6jJ71yeu+(wA>iO7MhpUBg$H4!s
E_XJQLfK(mlUhg556em0G5k(zaKcBMkm<z%HseAfu;1XO{sIxWI|5y1d@UbIU1)y+T$NHpqW3kUw)&zF2YWy*91$_S2akv1>w9Q_
PZwMq`vGv6eU)~QC)FzdK6&Z+Iub8A!^#X6=K156*%EM#m!Kj;1%04hG3rCrwXT}l1<OSj*U@A<w$eCn+7~(podxibdiaWgfip2V
zbpfIi1q9@v5suM`&(|>7Qt;khyx@oCW+6+>dtd56GbHOhURBgrv2{HS28!Qvv@ZXts}p4oH+zE^u!7uijfA!)v)v$_o##;U+UP!
N&LC4MwQu|#1YZa6j7__$aFL*LMoYg)&5oVTR=;cRBi+~ICCQNX})CFTbH5EO5%qE$t<V_ym(j4OS2-ad3G?a)2?jK!Kv;BO+_fH
U1%vZU?#2Q6}PivH|aEz;f7LY7sM2r@E*6by1rSv<8AN%9+R_ajsL(`y}e#A4ntPtP4DV|4koHUfw$~xyCae(HxF;H4<Mj5g;NoO
5j|Uu&;UojnxiEtSa)A^b*ed%xh?aPM=`qOevwUYSSY5dKatA}8Zk|zHhZ9Ie-WrevDm!0TU(mXyl-cki`Hdc<&MxvrDX7bM+eH@
V1Nz1^}(w_w~Ja~y<-0kY$F&p0vgr&^G(DO8Pq`7fCYIFfe9;~H_H7hPz%gRRe^pV?u0a7Pj$yfmCB}>y%vfze5JmGq{}rKW1s^d
k|R>uzMK+L2G`udzj0t_A#RhpT+re9F(nr}g9*<O3nqSOmr5NeZfdmX(ytcvG<{z)mHt54OfZu)2bD+PHRVQABu{RqxUorp9k{8A
n+ZGTc`lQ^J57Ij+R*!y=^moyDl`Wubr64lz;%PD-atLLlH-dnxmgwwI4e`CoN3wheO-~!w(3I)q%#s+6yLQ60Wu4gs6;alfBd!r
is8bmF%5$&PX6qaZr|;~m@pN8Mq8#TaCWke;{nD(cA8M6-6juh+c!3mv(GaDB{gqT?S87NGdP|It}&_W7&FD!B>|+HA9G_SE9y~c
Q>VHi#r_w0>IWQrnChCs05viM;6gMJ+TAsJi-FYLL}R8KZ0JAD3nkgU7uD2FpUf6Mo<zQ(w3p|0omX<4OnB}$hA}e18+??L$Uy(v
@00I&KdAMC2ooJ~^2N1v<o)oa)XRFR-zl!0G1KKY7R0J%S<s|00cJz)&ALI8>BLJtYzKmcmLr^K=PRhdt83@mA+w^WKc}JI{x?r`
9!(-YLKTFY?=S{=w54|<JmL~mb*BJTq;ZrPTw#m}`k|CXy7V`uYQ{Q*AD@}Nf}QpQ`<QG9(vvSw!5fJ9^<RQAW_3;Zq+Ah1)JQ(B
b2hAv8jRKy6Do1+E`ZTUo_GC{-yS}Oe%3Dm3F{mOGSWGeGFaM>q&RwrC^a<SU`4e3`>zRFGn<C&dC6L**-kGyXNPi*Y;rCT;Ki>U
#VkEeuL&ELH{eX+%SGD5bkVgndh#P_zQ8^9j)eU-79;&wbMzneku4~C7wR&PbOP<vr1=jGV<&BR2qmYQq+<E_ILrA%6sF1&c$j!z
<yiVF8^yOR1A?$k-}Ih$_Qgg@lz2DQbA1KX<_B@jY&^^2dQ~RmV_bH4#JJ-2iZ8G4U@Q}<^o^?a(^M7&8)JMOnlME#8rBHNX$Nd?
%r#)Ul;e55&!FtE#wG_)xaccjr1g<2lQfdl`2cDYZ~s}jx0Pvait`X8Fx#E1A`T>#y#e@?GFNt}j$11O2JYB<v_)wpMY(jAmb{z=
YE6GT5q!25f~O>sXq<H!Fal|g6XF?SN#iOJEjc<Yg6H=&(iZda`g~ET@3Fd3Te9dz*-0m7G0Q*^eaQz7NrRE)L@BGI-I#JsWGk}}
$uAMGW6;X%0iUoEdBZX{HJ2n=ms=`VO5zyB-C(*Y0k;<Ff$tIa_O2g{S&|LhZdI}t0WZy@oq9z0flfLy-`Y}&FgUW!ohTGh>%lN7
q?(v<o?P+Ob5SQjLtte9LTDit(i%56Nw9qFDHd#OFykj+QJ+09q4l<2lzvg$ei=^daPiM$2~?mx6W4&eq#3;s{z0pMyMiYImMhSi
nkil$5PHJ?<z+lgdWA`d3b2^%*XQutcjAMl)RexSIG!dG&u>Sv+zsS=0<7z%obE(<E$8Oyk$8+F8@Q~wyBkh%IsJY(?<G6YLfSw8
_!XLY^Q{zck`I@vlB7-;&%_hTQjCLzmCMn5$-p@!16)2LX2K<{8+#GUH4r?IkEzyvQI0ov2Eyr@(Udjt0aU2ZZX^czpj&YM{ujMw
+N1ohy_K}LAwas}7FZcp*$GNsc}l&qq#z@VEQ{4M786n;by*$nOKMuT@({nd0mqi5bm7`j!q|XWfHxw-l_HE}lcT!%LO6GsHS@6j
&_|9xZ<`o1W%Ycm33fo<&mtFiAXgsCod239qu_;*<n=r}|8@1*|I2z?;c}EM6Zvq^A!4iY3&NL)7ug_V7=I;9WZFLnr<bJ@X%3<+
9m6a2sxBb{5M?_&qGUtTDf47gwnYZaTC%;$6g!_c)F_f`fkQt7APe|pgZjNc`#9y6-}~~)Y;`xNvf7TQAOs|&dX<Xy*&j=V2I^|c
E`OL-wuf4l5J0EEctovOdC@TD7;dwdS|0*3;uh94nWWf$4Z|xxl=)8x4a|bo+f$0qsz3|293BQZLNdb%HM}~8Z_0P(qi!WyIxVaK
HZdkEuWUu#9W%5u0aa>oQBh}uIqMRakzn#XxR|L<R4K5=DODW-2?<H(GxnhLkkE&|gQ^z7um}h}?T;08bt;Nd90d_Ent%|f8<ckJ
B*8VD=c3Ci!&u2J$M}GX0vjpUm6gvF$=9tG??#}kKb#!;O+0Gpjmp04{~A=%>7K+u52S$$fzYs*gsXBN^g1<UNY0oY8U?L8(EES5
AX@@&p<kuA&#Rx1L+CIqB!og42SQuX4~kgP*~W`X=_X491EeMJU&cuOiWt7p$yQ$OHL(w^3<Nyh(1gmIrM)%6D_a+c#NGfk01%7h
%i50c$${UoWg;k>*v}Ulwa!c4z+I=b-+YXVXNKdr)klr4%VZW;&OfADF<=teJSOsx`~JJL<J38b>=ps}V(REw-qoet0y7BvN;0je
t6Aog6$q{HkcfMm*g~cxqKonRM0h2Z=YbSFC_&7oP8@p}jEj`cLJBH6aA#T+0bmKvdr=-f4&9v1Fy-xE6FNv369g<|9i>41{f5fN
>(t@^9eZf$5*g{o<rucA${|9a6|$2H%@unQjpVzio8u|bwmJO}ZBkGkI1vH^)_VE(iTp(8p1V;stLw-R5%~f^rijw*&@7802M-|^
4;WDF%1{TxQqyYf*vX``4*~=|aMRy`Ip-lFw(Zk+4gq&o;~sW)I!qv%jaI4+IAG0zdciXG+i+ECeGCl{qxCm+pwzzR_uC8x$C+cj
W*-NP)x5w95#l{4ZNL3|G2UJZZW8h|Kv+czPM-<^d2X^i21k142MG%?&8i&p+ka{ZH8Q%ad1)JV2daHY4YLX*2Lm<vUbpNQ1`@EG
i^)O-GrPqC$^`-Sl#JH|0kL(x123~$0uN9E1aSZW0000000
""")
FILTERS = [
    (
        622436055683209265925114978296945461479672691761970285209647479045074007931515145482760136,
        0,
        unpack("""
3kvR`(en*Ydzsmr3<;h|{cQ$U2r^sA(+xf}tI$d_)?#eLV9i7i0R{z;wSe0-8hU~>WX(Jf0Wr{AzdWzeaZ!#CKS_Fa5d)3PEmeR>
f4@7QKh2%c(<KrIPfK;PRRv>mYO?mu`#&#AzY_$mU+zU1y7tHQYe((o^BN*sofH$Eec@)BP*WoDqKYw4iZ{q>Fb)+}276~?&E!93
Aj+Tm_;aNm0^|{T76;%`{;Y^u6&Pn;K$DP?w@i!#02G54aBj?}r?-wJ>b6<gkM)kxZ9Eht3atScFg2BiHQSxw={u!>>n1hqZvsV_
zY&*U8Io}0V<KAzpjxJ6X0|f%$W^nvBmx=1{OcNVJmbo^*IH8{`IeP0J@kMiGhU#UZA||S3mYKU0+)(rZE(1(Ec%aqjWt#v5fe!>
GHBAUrW`wvJCwj!4P*LH4!)cFux2VyCHjXZk*%jNwc8yza~9DSj68CH!;`Pzd=!5tyC$}MuJXftH*@%89ux6cqT_}-)wfM@-k{|*
51e#vkKidHk{11QR7&6<CM7km!(a5ia=3GUV?_GQ8HW1)8reI|>+g-5-$3CY3G5tE64=iTNwlAbnmx#IGV~2X216&N)<aRupGlCm
Aq0c{S}ZA!{JT<&F-X}KkW+9$EKz6jHEU{GFtw&t&I%#|N5qKIPaj@(*4RC9)ZTa@Z!U+85LI!?mWu!#mQF7e@gi?)!B;gPMk$E;
<o=I<6G<IrfDBHrda?o<gl3y_bd#l~BOPojRNO~*LdS%^$GoS)N(x6n0kKV%xrVzXb<s?^nL9KGBm;NTlQN&wcbh_xQKb%{o)B<F
8$z+DbOt4HKv|pB$qB~K_#{%)r!RcHIz^iCBAVzZDeL=*a6=j_J4stct=`jLgk-E<#rq`%(Nqx$d*|KJ;t^_gxC)uh+QbN9_j8mr
kE|%u<Z_l>J)8}FB@kF>`WYu*s`is}mMVpab`LP5Q6iw0X7DSU0As%|_G+Ur1=c15f~X%xA6O8GQO9*~7aoeH+{%gNi{?A5oDRAo
yQK`$vxzXUFeV4F`qe(B(eGEK_2$&NhpQLmdN=3h-r;BUZSK${keF=5%h@D?CMjafu42=tZ0$GWZ)r&*OD5K{JK>&z#kmQ<U-tA|
U}0DYVB&}
"""),
        unpack("""

"""),
    ),
    (
        -47799128135384578060536691420120032161280306313390538605003421853090228802888697733321114,
        176602847112780330249365428933879509148568717447776290734215839609278066929138368862813540,
        unpack("""
9s&f{B6sXpS~P4&A;wr>B4)Spy%H#o;WZb5t@?!@0lir(KPj)%X+Zf)Y#aX!KI{7|+xu?T8GT{cChe~v3xz8QOQtr5A@)2(Kd8r+
LPE5+ao^a&w+?P+XN<GtAuujQOZPK~eIOa%pYUf%wBW$NlA3Frgz5?WAexXclXfCEnJ5}&g%P`eeKmf-UgvvAO*+j<H?jOBWw!jR
+8m%~kRz!JD(`_U7Z#j>Go@0yCReHoeH#RhUcY1Sogg9#C}#>TsU-nci8h5AylAskt4FtW27<q*g?U8Z<gzW4Tgw)YLIyz$DFb08
*9mLf1uFH0O9op=u%C@*gMTuIb32n#JrkjlhPCGKJ}(?Qi6;Z2j*!r>_D-#7?oTaLHGgQ7Ry~-&mEWoq_`x-_TH~!iX8t5YPACte
>`!i<UZlWM<KOZS^=ehfPF5D%Cg-m9dfR{m3i=)}EzJ#fHHs+#y;8j@Kso<Oj)nV^yJ+N7wh2u6sh_l*!tgLryghp;%Is?nOowdY
Dipla=(N;3lH&#r*-~;*Lhg(4imF@lP5DF$$p<o7g?1<ZA;P_Y=tv7I2}h}2*gX8M;%|I>Go*R|M|Ax_=7HTYQp{_5MMqDZJJyfs
kd;<#DQ#jb8#IVfgYJ&H+bymz9Q_phL;dPi4kh1(-cb;0X(6R>m7iQTB$5N?FTdEsEfj15JM8x?bK=0n>#cCpx3zGiEB?rhN(^lv
aZf>7rb?t_60umC7)9wfG0!drao|qDZ~J#4EAwvPgOVrFQ$2aOl7re_*UPzz0hk@W3@v;~TrhhH-$ufTcrOba4WJ&UmLSZV68?3e
JVhSIuj-4O?Ss(3vl}MvnF7y@`ula~x&G8yflS3)S1=0C7AW@e;boY(=MPjw`b5k$5RChNt|b}QX?GQSO@s1O^T}MqYnnu<8f3<>
tI#n6eV{of3D2hE$22XVSIfT#4|yr6NzbXWT=yv_wfS#@9zl4S08}-vLc5Nhm1)DoG6x)#WtTsdH#NMsn2a|?TK8`u3z$Unbs?hv
Fa%UJCFV%AZHJ6Ma-C$Q7bl`XNF_xx0rk#OT+r~7?7vwrP*QuA%ThoYbegP|v{|Wt#;)OFxXtGj&+dC9!>^l{WEc<s)X)So%>-q$
#!W@M?#TAh;j8Lnhvz^xnPunjDsX3#Ggr6(cVeqan-Tel%k9ScQ0pP}&-P$6Z?eY!^q?AbzcWVtGOuAOwNvjt!m()xt;1vewc=97
{zLJdGQch>D{kAD#M&2YMp3}$H5P}DN~?q|QKn~z?%MCRDsB&=)PTGDyEARcx)3%8RF&xCC1v?}Tv4le#Bcpr7<L>J4}>-a&BP%p
{I(L3>u1!7<RbhIJ7Ra=nq651@eq*5>Roia9@^#GmO&AIirV(Gts2Zm(0|g8Pd2>!a-S<d%AW$`fw1LO%E*#yjM5e=wOao3aFWME
Q|`ez50~F@s}6%Sq0;gM6AaeXSjzi!Hxf9Xv<8R7*E(jivlrAo2Mf3MbLp;%>!_(6tw7m_()<B1gecnj&Ujk6Ah&m$01*W&v6A0k
H_kC`J?z0DupT&AKENuhl3|7w$VZt@_;4!uXQ!XuSDx}d?u}ZL=>z#03S(5x3BP*o3t`=7I0!$8l$)rmfh{Od9BpR;M@+fluv)5)
DPBy_b>#Nv&f&TQ$&HyZs`DTvx2+vQPm9;gBMzr=SU8pdhk-Pf<k*h<E6^T7m=DdhUZ4m3nZ1vV5ZU0Ak05MhzZ8MG<J1F45-!nm
w3rJx1hgU|VYoQ~)iSd(^gZyhOHbO68=>sLfhZJeSR0HTdJ~#;E|>Mt_}$uoz$b?pbE&cZ_yLUfCKC8fQ8UmVIRQ9rt_agwd01~~
5M%GxMX@Vc*|9>qM-^r_0svn8QCUA1Y=?iiEyGvJii+zezr9UE@(iURK==
"""),
        unpack("""
9s#bxGg8r9lR(}J4|XE6CjgvrVTCi*rT>H_(s1k_0e*Cr(7|f;?z#_#zK6yq8n9+P{8NlHMgv8WmB4-=36Lv#KRi)a7H*exuXaEQ
-r8Lo&&vR5LT``q_@mpEAt-1--I0XRAy0%|%~|5+>mmQdwAQ<yTjd<NEbetBj~^m0WJH+Q5T+O|+oG^vT@4bM-hKmMfGWM0mq0EF
5TTaA4I_)H;wTn&u6vss0KhJj?@=naKrl(ofxwFM`?_&2Ym59Wq9p+#DwG^n`z@*jh+<QhAgI!vA*@~$*hak5J%2pK3}cV?#^-`1
y1ApdG~epZGr+Zeq>edoh}_*dHZBcwY5^G0-&J<6zu$CVq$dLdr+nq!*=5;tBvo5YuNRnl-Dv6_m9-I?mTENaB84GASd7ZLaVQNO
g))y|jR)H5VHrfkY3+U2U4Qq2LVA{a08&dfJ)<_-1m*AcBJn8!8=*XLis|fsMNzn&^*BcKIXOUSa1=3SMl7{TjclUGby(3~)k7^d
DiKk&IuVB)jDO9$BX3e1XnVM&8@~>>oMKQ8w8A>@3YdUYhUBjQ&wG+92S^F;`hn4Cd=r}y>Y84=h?;5sk#0;<7|^7U5hc%wLcd+{
)rg6L4@Sc*7I};b&=PG-bB(DLK`~g1emP2j9=jnBYRM;CuML*Wi+S}b63s8}f<KieEfJjRYzr~`iV-Ef;&lOAnL%<AP_UMOKvy9!
t-Uh0XMU?PXt&SKUT~eG2!bvI>)p^K2SnBUCYA%y<WU#?{UUYZ!y0kZsnfGEEsU_8bTnv1Gttz#ntoJi1uqF7FVH@`iqXMV&BY%K
n~}Parin<{syv@l?jwku^kHGvLa110Ot=9Kt~IYhzAy;HWO-u?8Wi)J-5d~Ch|;5xBE>bGNH&a`qw=?TxZzLRxmJuObnDXZak7~M
fIBe*B)zF}9Fm<jUc=-N9`Nu*+zqIz2Zx?z@%e+#@+7(oCYg;U+#n@Mk8wwyEG8sVG6mUc6UDesxUr(%Jbq%qzLJpr62mdP!+<Kr
nDJa3lOG(O-jzT@3Mdsf)7;6=v418r0eYenEemprmmbfz$JRs6wU>y}9I(qV88h4GRU=-yXD%+bmz>WpxO4PNW8WbadUJ_0wTXl)
apIatz13@bLwmW-+HF>3{#<8c|7Ap(J(l8af6sriI|PFVO6H^PX{!{(qhy~nSc=EyEZ`Y-Ts&t3EBrfhxr}BOo)=RcVO#GZr?9tB
sptPinVJ@rLux>$1%;}augugUH4tArAoaO)ELbF<grnQ$ZP}@ubnb_M)$GG}cf34jz;+PLkn`m)IFIwkwWWbjIl1sqlEXFxT;Kh%
ILI+(F|5IoRA_hNPcUp&GPi4rmO+sR=w;mZ>ZT)=N^xaT83NiKwTOx&p6|T4jy8StmO*PR#G;gEx=4ed%ZvaQ!@(-FF=q==pb^ch
AF?ou8N*$%E8oLQsq`kZq!nqjFO`TNHw#KUcb%#sHhoWw|8H!2j3pZL{{Isv?O&O%FhG4ut`8M3RJDBPt;HOQ083TTQKDppWcajr
H~|W9hcQx_C_0Qg)w>zJ#kJoz{OJdQ>WMQ{(<q*z9)*!BJ?Va@vsRq39MMBLFpP`q2aUtn{x|`!9QaJ%<PL=|dfr!u2}*`~^FeBn
`DY3m(9DXN((mLjxfG<^1?8e8RL5wo2e6D~{N*d#gFQH*d;jmUS2ckuXeWNOLdlbF07|YT(Tk1z-{C<g{|S%RHLxZQ24w9EL3KZG
D%LefJZe)}NAY7h0s_<uwV9p_s({V-`kqvX;OSVL-Ef{^Xqt21hs<HKQ79fM9#Q4zYNf>FCSYbJLPWxv)e(OxLpcJdU(2WC2UeS;
S=&S4L8^_1tcnG|nNZn3@$HxhkM>P^Bnk5@3eNLN#H@JmP%o?yiT(AvZ0`m
"""),
    ),
    (
        -46393887623646207932663322972918406476876419047489317555915703818897742592543472746926301,
        27098747526013995098910323248021141904696391427036957382422165941655648470784111443897739,
        unpack("""
Fdf|8AT_3jI<%Pg^SX%6RhdLn2?o3zemBCzgyltJ8H|Hj>*3NEfFQUl#+@@L2Qe7-aV*0D^_sS>br)2^dyR`TPCwbQ0hCDH*XnKp
PD%YfozQ_Ocl2VMpG-TO{YVcos|sz!CD%|9HCqa21gV7A4K<#8+!PKjWcx};@`2x<`1^t|6e(v%B9xNSL=uV{jHWaK#6i>j#rxtg
Ti~%vgweH#l$LD!gTdXbjDuC<84_&jM7j-+eV@%CYm0$ef0tkq)+B&610*PYhuf!S&-(&yZ?in#vfQdP>DFu;bPP#`U-Hn+?wbM*
BB9LGE7x@<eh{XZbLuUt>^2G63Syn8cXJ$nRRtCya8Bzrh_<wYMST-hY{08R*0UTT5%kk5uq(FQDpZ*p=PbOHui~|pHxr4H2V3bY
j|J)9S|k5i1(EYp>H)(AuJcfxW-josy`QBs(6hutx~@b)g*-;~6A7yR*Eo?4I1B74UD;RD_0GuNXfLSJ;>1D#KW{WyCPJK(!#Zg6
g{b%)Vzbw)o~Ba^M3(zF=firGNzUDMGdVUP8=AJLS#dN2o1-);@y@Amk?!V<N;UC`fvTM>jL=ufCU^3V?#;LA^@&&4cVVrHMVy5l
G?bJ&<>Teu7NFDVjm8HJ1|(M<JaWdQw@i57tLdXCJWaarIkdRWq5&v4!I!@-5@9w)9c&L|{G`aXSTZ{wrH6Bt$YF+_#3WxufG2Q~
PZRBTg-z&h*xr#V0QJhOh|>2w?c7+FXvzO+E!B>IVynmhgv+6`Jh43iG39pnCCvr9?6f^Wbco6)mefzSl1eTfcJt3PiK1v~&u-Dk
^W)ctPZvNJ19OuXS@oyAyttM!9^C*HJ&`4|u0rPYA45;1%RHHK*{BiOXNna0Ym$zndUuyRd2R*PG=*yo)m)Lo6j2$^)R1e3>s#Jb
qNqP^Kg2%)mM=C<tMhhm0p<HigTGwcb?SMtegqglj9lR*f{;SPo)&EsfqZnCyfyT%sp$T{qd<(@H=0*pYd!TDWM@DDBbg?InT%7o
Df_{>?(Wag*?Zjhfp{DRkPBMK#E5+lre_<VYffJJy3-GqVSSP(ASy+unbqcDZtp|tc`++MX3N1vC8f&v^jYL<TnMfK_kSI2IZT<_
JKfPvqgN#d=qw7^C%T5F2CuinSZ-bI9*B?9FFIz2FAy|$WEcfBL8k@b6=xO#Xd3x;M;)s524FhEX8W*IV@FwBX9Md}G{g6s&c^Ba
LF@IU>1pySVAqp_z5Ng?$kKv`)9TOweWyaCFgid7CeQne7kC8ltO0S}N{qHBXd#&j|2ErELwnP{f6)skF4lW}Q)na>)BjKz;^VX+
qtFPYC93~8nShrNQbR9d<BnhjhQ0aadJa^%KN=$8zfnk$%2&U=#|Vo;@BRT8ff;XGa_`>k<UKG2bQiHfE^CHo8Tcs>>p&2pu4g(<
@I-25$@ftqMRS(q(63BO&m%e4dWiyvw}}XF1gyXWQ&OVx+d(X8T(ECngT$W-+>3zAC6)*sWBW9i?O6=L52|p;?}tSnzTM0jbW-b~
$?&#6YG<hsY>-YfzQLoqU99lZG2%qmTOeDW^_du=CT_jHQ{|=0@{Wvv0gNF%AtM6_BfCVAOCPZ~MhgTXGh){759NPqF%aZ7N1$SF
H>&@m<xSSUNf)NUnWcFIFQ3s=RznOjxxJUbDzx%+h$Zu?o1E{>cRAVZc2PaCgJ}3i2E3mRgh<|2!i=!M_6gKt;+>5oJa`x;If_-(
lxtgyaBQdA1OaxCMJ#AxGHYU}2|qH=?P#Wo2zSbMKF8uGZvd_q&m?U~0eVKQr2jyC@6fnY4{!2e3RqTYAkLCEA5zs}T!cbfC5mW(
vO;HdN|6*yB(H6zP_TldG(M$j7sBBle?zGelm09=SC+7FNMF0rOq0&>X%dAue1pdXl1o>omtW=B(=lP6kGPL(*4b9}69(g78!^2n
ORC!y8zQZZn@fB?MsM*l?g1o@F`BA|9_gb2MM(`|d^A*$VNOsO_;anB++k8o_*%u5S8E(VvE84EP2*Zn93%7Zb-4nDCxC<CZE!(>
&dDTMv3_;G!*e$aaK{3iZB{Ef?aCBN0cD4YY8oC$J!lO_QsTBe-Bg+c(o9TysU(&Ej*#UI6h|d8q`!IPJt-~$v43+M+-D{-r;r&#
W4b{H+3gmy=<-_WsG71TF11Pn7=Ug0`KpQmW!=w78G2SAGJvHrEWe}Vmj!0L6Op8DYznug{GVE1%)s*$2F7sB4;c{MfBUkl#Aa-I
xy6q~gt?#MY|42X%}S&1bL1`kAOv*qG`Za2a%QMg0&|jj!&xl>DfIQF+)BZqC1?l#&Bi(M&6vl+6UySE_oN)5B_~Tw(dFiJPedZI
o(z*l&}gUtN`$*|<=4BU4t8q<7Im0;Bh+<;m;?+LR^m(U<(gb@L<(iGZ6~bD^9xvv4&8GCp8onhr17Sbl73>1Q_chOY6mUo<*6>w
sElMw2Nhs~@#^^0T1w4*WjZl9a^G3zw~*WphG@zbV)t=i1~Y<oO1tD5eKgEI$!xn6_{x>f^=UxeKLncx)Tz~YXpO_)$?=FnI-t%=
2t*&L!S2CSR?_ma$F=jvl+SxxO8UPKT^I27in4fpcy`!}JWiz-oU_B#An6g%{61T8c+VR`l$dT^ckoLj<)u-V(A<nnC|yM
"""),
        unpack("""
FZliK$VNe%v-v4wIf%*|T&Ez2fU+o)4Q;fVdVz_?*{HiRk5*8t=qY!Z0s$$+F#&&vTPn3#0}AW%2&BZC;vh0hE={TLuwR&Os5APx
^EZH)0a$jRB|6RlEU%AQ>IO0e20;mD|J<WAG3>79Ms-q%yI^`_N+>f_WZRg>f%`Dvf_GI?N9)szU7MOUFTN?EBQqNVQJU!;RUsf6
PPyr4?n>S!bQ;DCRR=+?cXne0rI<q8%UJDLivN{BUByoKL@|>Rn=~p(==nc3i`3t_$d3~sw691T(o&lyD0vZHWELyHNN2DFl`%M;
r!+d_DQsk|{Z}T5s>?M%N30=dS=_t!sV(ZXXr+5ZF@$W$EJ^q=HkO0i%f5tQ&km_2bURK{)kf2KNZ_&oG&p+7Hr;Ik-ZOIbaf6~T
=9tkk1&`M|xV_^{38y9fKtFZQo3~9cZ%X-z?{yeiW2Oa-Deobd@Bt<_)90XAs`5krJDFQKUZNx-GviYLz!T28I_i6(Qxf&ef$K@W
8VW5X$J6e(-6b&!KW|+m#;ck+0fC_n($UeVbuMsFoksO?Nr+{vmxqx0@RwsAd~ptFz<QRq)lH#57H4-BIjsk2ueYSb%Phy^eL4ue
K0F5>q^Fw~+J!iNQ=_)11vaYCC#uM&kBDv(=K|pkE3C|$PQ9P|$(#TpNQ_ymm}TF<>hUM}I|MQWK9pN@4+H2{Nd!x%_{p+)^`XLu
ODltRLvvshx|j$;<LmeR1QZ57YOUZNZJ}~~g~b}i_-8R`JPPCFNH1K+`7Vp&{J_BmO+`OQQmEyii8~TF9YrI_dfi*NPlsD{>4k4n
)12X46taJMaCw^(;V|oU7(D_(L}et>tB_+G9$bfqobY2;8AbsLfH}0k24^-y%m~3^X6?W_rPhZXQS?=Eku7-=kedQhPr}}!T(x>W
388Cs<LB-c+EI>~PfA=}rN<Xns~_##zk!66>)=du3>zkZ))7-N)&8Y0NU%yo71sk4-Bt+NeiZ-$8$3S}^lI5qylyTKW(`_bCapq+
c7|MyIa!gkHQ{TLO4P1c#Wu;}$s0@~{L9%+i8uQ!D!AZou15V{Y%R)QRXjif`dfKY0)cAZ4<enD9;+=P?peikEo+ur-3F<LFSyN&
cqltS6-kACTthi!iEx#TYY~7|_Cjc}I`Sp&`ahCE0@jE9_$M-<`(QbpI7@$<G#SI2X7#rj?^#bRD#O<h9@~M)eLj}cvv8*UTG9df
7EOBBM|<$}gfKlL9s~zVAVL9ZUId%AvCw6c`U|O9RcED5wfK4!SJiB=a6#PU#{wIU@9f^ABg6xz&Mh?C(SS+9=&KsDAtfXZdpO^(
xN&nGLj`s$%Zwl~HEX2%?1CXjQGn#FGrwPfs>V+#sbzw-3|akFH?bfZ$#gVt1M!_=GdL-O5R`jz6;hoOY|6;<Qi@G&L;{CwvQ|VH
m7SX{38Gk_)twM0bh=CoGb?MBf$*ngFl7hDF(JIncYR8Bejw@&IWA0<p~!y@rU_03rRg5oLdk7QphW?3aS;cZfM3evl=J65jUToK
n@3aeL@kcmY$2=)5wH9gj9$0kEgY_0sk)4B>=m&7uC7BQSX)fVNm$>myiWl3Icdg50WP)f5O>tPIl`R>hgm-LZrUm4v;C0Tmu|G0
jT^owN1K5Q8%1@E&af7uH)V?&vUkX2VS88Cof^mrBZ4w52_U_V0n<fl8B6vwjOE0Ajqf(yTi~v6$u1qzZI^;{xOydXfV0*R0XKE=
Yaf#j-S7}z&%06GaQit2lxVEQ$MVmWq;Zy?7@~4PM;&a&x1mmklXBFQP<K|r1czbd5_&{XXA}BP$dOb>>Bmd*@%#S?Iuj*k6LJ9$
DHD6Zt>?;>4923g{i;qxx7lehhLcP_NCzs~{dB)u{UjvN&tvs1_{#FW@_)PV5=Yu{W;>3J&Wm!B3LG;U!9T*zyt>9`?(ZAfJ#uij
mNniAT?(mFIApm`mRZxM7fAvr4Z)*wpe2l8!j~8HEb%?nlK%-LoMSNYQ4pssKc_{W@t|rsNwHuN`{s%<zQ%F{GG1uVNES}kXeAnO
=9e_p&ej*U>h8ozTzu&pRz03Fh!0%qm+N8*u*Q&Og8Vg^0lXB@MRW>(es&^Qh8rd+wqZn5fX5eq!rs8eSaLZVl(@-YpGRNLWtMQ<
0f`&{ElLbe#7^VylPo7tO{=2o{Ha+@e^(c>Ez(2IZ07IGv>LPAq}rMk0E_5pMc2p-ATk0qAR!Dl?wyRU1=LmK(2vAh1nw%whZ^Db
N^5!iZs0?Y<YW4~@?v^_4+wu3#GH(PvD_GN<Z(YHFbffg3M6g?DvaOTg^wG<pTdZLKyqPCjib`=a<DJuAxA#<gmnnCP?RG|CqEjP
JwS5_qw01oBo49$c}s=Ggd<!6lC1p=X$Vks4Z>CM*w@cZMpJzGcC&oB9+D;+#q*8wyPfH32wwP`k%*(b?!sXR>oiLQ^Yi!aN@v?4
k#2Q3WjMe^dibOoSANd&s9uOIVO(*{ChB=aQ)iy!HLX)7G0w3H>oc~V&h?NB2~LjAsN8Ta){JfJX?K^4(rrrxGD4b#NBOdDNbl|o
A~?P@HaFefeMf$oatT9m3T6i|UDmj{<Pm(O%F#KCMHs7+1SQ`}Ypcn?@yYv59q}v?ZhCWLwEE(6R@e
"""),
    ),
    (
        49988810669402559284513594198714123301955528058533201996576394737313012159019195587430012,
        0,
        unpack("""
G6V-;2;+93Z`h<LGj+9L^8IGtv#e61)51!W;Z|zv=*DWc?A_d4oV-w_RAIon84=nu1G&G+u~m$9bp=rawE#IEy96hNz_Jxoiehdc
0y&+2MWBK?tv|zLh?oTwaJ-78KHyX|7Qw5>YG27PVeXZ9#$+#+hoT++r05=2tnvlTSu6NhSOeSM0qja@awu4+On9}_$OWSzHDQ%|
+_39C*ApBwMpP9A>*EsvXW-XWJK+YVmcK?{w*4k}qN^`?XdOrkPK~WQjTMQ-dS^Cu7M8~+aw?Lq!N%k$7dU;-Db*uq?PNtraRK`A
|3shp#q9=2<m#jOk?kRgOAY-#&`w(l5jX)#0)0%7j_Ca|a(TW3N4e9>Y15o%iK4Jpd>p3eDtFyPBDwD5iif#Y4Ib~$$WFvzv_Y#6
OO!bRz-?vbJuse9s@o~oApnUzIf5qIdV6y`UQt;u6Btnj_{x*iT#iFK=|KWz8zFH$G*o+&<U-_JIsw^LXjFK1$_)@n0df{jviV$T
)vyT2v}%i%GSwp_O#s7ZpffGV+J`&)sm#QWge`uG7fov=6k6^(2PKQ3RI#g4Zt)ns9Dt|4sJ07rI+&WDdNZ8ZNcplWvR2Y`#LuD;
7|RwFmds$`4+i+rD~wq+c$7svAE&5p319<oQ>^<syA+Aw?yE6?pwLUX*+j*nOsqIIvSlTH$<8h>CwOiC>RHNO@o*UC`e$Wz>6BBI
Jpp>c#_|U{?b6Dm$yVrKC5gclWU^xJ7@BkK2Mjo~*K&Pej&l5r4b|hPp>a`gd@K|*^5alhSTc}==hi+ce%vC2q-sn)BJ56R%=SsU
+)Y<?9S5GvQ_6$Bwov`h`+3OyMtwMmaKjsrZ%7h~s>uH(NTyD=ZJ(|sL_ZJb1eUp27e*f-ra%|Wl?g@wk!$jw94f?(0DIa9_VQr{
6MyEc1B3pe`op3^oTWx}aaHpFc_(uPtTRkS6F@aWyEUj3S~xf9(($-U7HxYBU2|pYqhSc6u(bZL4X2EwQKie=$;UsfMm?;t4!P1n
1!o2v#hg~9<sN;PfZjnY9`Ts&Kyk;%)ZLmDS9rqQ!n*m)p=d{qsEhP}zKvO3#4N=KHHX~HAb{zilDMrbZW_1VMu`8WaB9C-0ti%m
LJAyxa_V>LD9WP7rueK?MGn5J)B6iFo^X49Y&29J)OWC`G%YBtWu*EZq?DhB9FfnPvolbLt<`R4Pz@S`-3KK@6@epPK!FFIJ2@m3
+#6XazQ3sfmvo6rz)D!DO)n(q?v<gAKW9NZu}T97u~ruj7MQLqC|i5RUb^eFtKf4>Dg``56g4MrRzTf4(S82VO6}wMTYXFfN5|u*
_jV&mSWX->Tu`g$3Ku1^ePDxc9`%p20}0nZ`S+7~)b?u&ZkXloNAA?cMF>FKhM4dHt+1cQFlKh<t%f}~!Q+|l($rbB;gRW(UfO?C
S$W2Xe2r(~#OW#Nr%urb-VH}VDrn_fb;dNbA^!tJWI;v^uJR}PMCdYJGqS1(mv+E6;aLMd`H0>!%;Fz<S!&f=ZtpxdfK=7Tgs@4K
>CI{`b5k0LDfU*Tbd2s6A>)n_`hCbRWJd!FBRiJWCn#DQR#-R9|7x2rHpAWklnzCV5~hgfH+vmG98?Cl*Xoxz^vJ$D5s31Lug_W|
Zo<>83@<t52$kT*YD>w9r$_<JWkJ!dOCQ1qE=?dDktb9cT#qlO#;!}f`+xv>*~s1bt#~}A9vk+a`saBSN{*8b94E(bYRxNPMBgZ|
Jk=BnfTH{cY`sXrQWNDDbA`*j0^?Y$Bo;m`1n3upx&}VC+REB$tj?Sen?B^AHqDD)hg_Sro6H@3^^z2<_fyAmk^TO6QI`Ko_@-DI
mpT|pAZkb7ZrpUbo_5%CAG#W?jaEH11sZ#ULtM&tzW5&lPik{(t#RLfFKQ8r>|JR|-QI$SQ!|0KA8b8`<HkA(0KYS9j*}?0|4IpK
#H@MQm!j?_I2!F@_3SeFvj=9F1EG9ce#MP?Iy70r5az8M;O}C|?NA`i;GSYth))YEmMQ8m@DykTOG=iO**BTlJSB%rO591*gTn|_
$<R+vS+SEer8&(=-dF?U-+=B^v0g(*S2QA>t|J&Jma(X0`%`re(C9k=`)bgbsPcnpH75usI+25r`m~IQo3cAg6%5ppFM+Okx`RF!
Mk`InCYtqg@!T?fZ7rbqA|(TwzL4bohw=11jT&+#lYTLDs31+1*B%ubWF=zS36PCsD+kElJ6Gp7tSj(L0}W);P~w4G+4fOgS*Pv1
5hl93GB~*PDGWk9-lm37lYu5RV$W|ImkN(Cw`qtPRZ(@N-A|kYc>_(x!uO|~PjU&OhJX7(z<)KaOdb4cRgV;W%fx_-pYxxrJj>Pl
pfNLis4{;`M9j!wSFwWCiRaV<Js|S1iCPd0vW}hm`>dSvV%tALwiz*tLW-IqgbN}o087tYf=n^S=YN8I;6LP>&M%)lu7;h#f$cJt
iLIQ#XW4(Ka+k*Q!sj*>&m>OEk=bBm5D12(MsA%ZEGCNQ%isiFpTE(q-^Pac9_V6`HmXeI=NP}}ku8;Y5nG{TQiDkeb@7uR9GV4e
_x_Vy@fq$2RgT1cXeK0aS<bo4eM+)=K=0y=E_wY0o*yx@p84QUp44riT=)z|fMDEB0XdUBm`=7YPCq7;XY;>DIe~Eq1VXxvqx(2n
0h3UGB6-2~W9;RYH9h9NYRfH8Q*hhf5ms|$&5aMMP_9lf3+hri1&Td_KLH_Ss{
"""),
        unpack("""

"""),
    ),
    (
        9479039559646471631191650142812749680321648575769661727672255377019512746402896120707480,
        11756922841202247688188341194091084738125774977714483094123935725954961121521319145172768,
        unpack("""
LjeL!OQIZVK?M1|#FnygAA7Xm#NJ!W%N)2=1_ywZCcTTAg4TVP>JLC)j+TZw*<uQfzY0VMs5+2!O7Edi(L?gqL;(sbuW3-BVsd^t
o(<YzowzD29k-kE=CxB~0EV9`!I1Sfyoo0Ak?)<zv0+8L9Ob=sPB)?Wr+mxykKRkI(E#XY#zh61S$dnu(H2hTF)?(ieR2su3ZxnP
!9zaLCkIFV?b~08rw%{L|HgAa!2gNL_le;__$ZEVxR4E0%)euT&O`dHUx#Hz84Mj8WeQHZ>W_x1lh0H7`}rirV*`7HHel?#1cG0^
Zq1J_|6zRUrGo0zcXzTRxv3jt(6m1ZibJ22M9iUD!dG234@E~G<^A~u42Vh-Ug2q@%btNG9L+nkf6*&z{E7DJwmw)S<L7<pW%Z)N
Wr>7OM@u!_D^~&l0a(~W3k7Zaz7L*g8MGVP56ehTpMsRrVK$ZZ)W^n5iyhzJ4<NRhAozgwkW~A>7A%jjY`$R*4Xk&HSJ_Yr_^9t=
&P9k_CUbdL=0c_I4s&RXJC+Xm;|2&xxlZo;B=PRmn+&EMtsM2Mmd#zg&$GkAV9~lvIlU)^9%W~A{3Yi8Ziy^Wt^h5!A39D1p@9Pj
Z^Xb2v*ofGAXjQIVRN~WluC&mL#ync`jmQ8K1Rw|m=E-9?pVf@_j!~`FmJ|e!7Ok+d#rjJOyh_d<(K<FsA^DJ({V4{<|V9cW;7lk
#>0_lg{%Vo&*buOOaZ=9xt|0mIo7pl*nE=;1}q9ReBA^mkbiuO3p4Pmv6DW4Z0K~{eq-*i?I>Y@@2A@iZ+A7VfjsnP@(+g8)o<~N
KeEKoSv#Om@l6OG+7iI446!`|=WL<Sf8KSD@%q1qQ6_D$r}*C89efa+dr=VjQ)&TRU5R4zkLsmN3%+G)a-(;yR=*H*M%{elO0{5i
W8+OvJ{Mz6cO~dnXJK4r4`}AhpO}Alcqc6)A9i*;fnq((pt9ll1vWC111Zrh$c_boxn@gDzz(QpGDuvQl+k{BcLKeEhMeDd(a=&U
7Z8Wu$4?4$kyk)6d6;j$-A@uSko8oYP0(+c;(fu#(~M%pF;}^hzW7ehj94|DtOP$@cVKYK_fJdSg&5-(lMHSQhy2|s&zluuj??mU
7k!DY7*GP+t5m;mK_bt7TA@-`>xgtRDm5RMm#8x^yrR3}<Z{(eSTmLNV~CD_KP(gI@PRpq_*RXTuhcg865fLm)yQ6kHEkNOth98m
y_b9HHUm)%<+J5N|C%z9QJ_gEmjePFuzqf_MS+FBLJfwbTUgigKL2=M3SRpr<K4%$Q^Tulvn)SDjvSing2QY;e;BFs6mDd1x{qdy
c|1eJkH&~fQVeg8R&yvzRF}gyO~-xY=`Zh%OzR}tKj&u$Ab@ldmDM^C>tF8dltQjZH;c1K!NDUbAhmKUSjc5PP_#&w0EM}A;QTA&
aH>=g41~xt`+Q(i0b^-q|K!0knJ6V)^0AR%^5@rJ2B<cCJ<Jz)3-j1a#_+SpBV*T#<Q5;KW$1(>9q{E!jJeV8KQ=9l)#qmYsQ0XS
K)&wUDA?Vq*?FbV&Ecg~1q~YA+Z81gG(z$mbqq2pvFF)Vw~vwD_wP=f?kt5B;<l^K_1Adn3?t*^wo$o#<|FXmzoay|Y*c{ufg$N=
G@hul;g1%`I!WE>x4h_S$%9+URRo7`jft}|WWK|2O+AY}z3*He;b!XF5e3PKGWUa1Y`he^4WjOOxngQ!1n{Aoh^qy(lWH!$!{DRT
Fr#8P4j*KEcmT6S-V0g{wM|rgiOm9BH9uAYoeCicNSY9xVNuYi9c`Mz&-17G!}xkY_&ywGwE9BstX5$W$?Wee^cSPC4=KQDqgk?*
3e*wwtyU!j>xx-m`yK2P`gcGi44m{RJ+*zE3G_>tA6El3GS(5$YnJkcM)&5tQi4ZjqZr!JG9NBOg>Hcc+Q8?4pTTJwshmZJhtFDa
S6{(NUj<urP+u3c4j}$Y$Q>9y8oiV3GhoHh6@<}kutKiIWP09<_E%xLXkW8ZfW@PK5T}hU->#VqPpC)k+mgOo*YwX1>jIdR2goO%
LEVE~m?zc78xd$I@BzMpRQ)Dfp}R&FXNF4sjueMEiTVA0bX<$Bf4Vh7vH?S2k64F?#mHyx8S3_+hhu8!nK&Lbk5aMWUz_D{fGs%Q
+WBu)K#S4k@Vh#;$loYi1RF$T0g9*1-xO*wdwooAXA~P*^|7sMeXvNxIMnQCJlg(N6UK`?{s~zkcFU_SIr;!yvIPmZ3vsL$R1O%D
zM+oay^H0b9SDj-$-wUt|2C*@C@j~b^O{hSZ{4>T@qd!AGIMY36Glvu$}}TYn3~2U1F_)!paY#`g5C!r^m8JpS^|~bQ}F>F@dS}8
vs8LxlG0ChmFrNv$$mJ#IF~`vB~bKoGkbp#gV*6(`Hr(XB2@`f>7e~~fNvY9i0om8vY)OtoX0EKn8j@}Q=?0;tOlFTAuD@10$YV!
0oIcrBg4{&W4Gm7S+}?QCx$%y)(GwSxRN0~w+b42uWjL;80pn&1@&6gV=vB_?2-J!4D#_3Z<qLxXB(0S>t1RUAe0iotTJRUB)?_%
A-!ZmvZlWv-G&%j1^^cq&M#W^ZL4j5E2&-B)@oQSz83GVx&)UJ12khiZ!rAT6$hN%&tHRApSUb<%&NV0*-n?B?Bmt1%rtQ$Elem4
-T|{eoB(O8{k||ucOK-Ia|p$CyTt!o0dzSUd+Q=~Av`8hve*v?Qe-B_%p`jG;fOQPOpCvilb4&HH}zdmt%B6RFcF7;!&=UkIce%H
cl)R|nlMC0yQQii>HH%}6`p%St~q8145eT^lqJ>VlpY%`Tm(Nk*)h33u|xZO^@7&H=mf{KYc@{{@E#>;_#56K08Z6CBoz%39K5Uj
HA*VahIW^G$7=5F&-p4H-BDvRXp&+&1rPig%c-5^@1W5Q*uR?geeTT544ZN~<6Me#YBIyABHxazs~H?w^Q>!3YR3_e51n2x0wGxT
Y`=>Bmd~>x)^DV@H@$p?d{gLv&qKS)^@<iF^eyz{`s}y<LZRHK12I)Q4EOT0N0%rQ9mx_<{>{RUD27~b`a(?#PR<kP^Ob(_;n1rQ
Be30`#~t%<KBk|3VCK4xPQ>1%!qXnIT#|I|94N8U^&>pA?#Xr;$xldW`lTQvJF8?z<M0ek>Qu8Noj?yWG?RG_dRLNbe@MDr1{;5F
*@zJpZ%;%!BQp$;L4ld8I>@4JC+MYq-bnz9&_^m<45RYGI7EMlOEop()twOgz*#Q*)HLF=+#%Os(Fu-JeX9_e8&;OReq1zDLLe{s
P?RUvJ%v#`hFu34G1gc4>E#5|SBp&&1vGU5n@Vn3truhE;!Ma8(jJ_z+T5s|7;Xk(0}}tV51n&g(UxnkW9t`f=*$x-1_G)1ygXiK
#Kfx~i|8B3z-#*ewv^#dPyz-l&_mA
"""),
        unpack("""
LTvn}l@ESwxDUv!Kf^fWe1(BOCz9RIFLdX9bA<!NROrGJw=pNu?-71-a2e30)=K+)+CBwa9(FQbG-VUw|F?!iN&`AI!W){%zUtHQ
G@jP?dvXIj&6^q_ie8i-G8E0A5(|(5k~^Ca1B>7ST{f>ztE<*OoHeDO3Nw$`s3Axp`&HgW0)~WOX#&1WEmX;Gt@sM_a!;<z-RnsV
i{lp=9SfXrP=i-&vm;q$%a4q%lK|8$jPODp%%YM8nXFNAtaHF0s)A9!;YJC*+9&;r$4#Gov<xsBPDk0~B^Sq$tWBD~&FYwC(w#)>
Vevp-3$z6jCC7>eM#syY42Wdg&aCx8)8fbds_lGYk&&A_M+vmH@<jFeR8`YUqq}Dj(9W><pY?&P_qVrS2IG}kbVmC=z+)$<mRk7?
2eP~J*EdM4BkiyWMf*j!bxDjhag*48iDI#DNG5@&=j}G_-uw_3Ve_63e$_+*z7#QKZ`#WzvZvgnbh@SgB^LtIid$N*u)E~|Y%_+G
Q-QP&tShZ^yJwV*Ljo9K@q$NwPDw(a4y@!`Q4qx8++!%BsCSJtD!wr8VvUnPD0@2Fy^<8I0M<*G0<1(vI^)UT?GKcZJxUcq7|oN!
exi<51Hly6@<$^*`#3&I9nw9RiFN<FrO(4p3N<U^(SA6(pjqfYh2ZGn#@~z$YIAjy-o+p~-c$;TsM8zoKD<R&<W>rGdCALWZ~%u}
6W#wb41|&Y)*4IF0Od~9qr7;Pcb|TdU{|gVj_9g?KhrHP<=}X;eVq7f80cYj7?&STsQ&0pFJzu6O-7vI8er?&h=tk?tD+sAr;E?0
lPu(J+DT0VECs8}$GA>?D@01<UR=;8*qB}ER^kL$v%~X_f$8FTk-?<p+ZNr-ES=d1b1E5jHG`|6K_JW1cg_Fa$vApjs}zlXC)|y!
?ZOp*P5}iIX|7msP;kW?OdWL~PVQq|`rDYlTAU<j4!F_Nt}3_mkekCxv{1T3<LLD1C@crY8pFPgW)FA4Oc6nd^wU3-4(X8b2X?^u
=f0dz1d0$$s<x>S`{YdLghuzvh3Xg_M{jI<xQ7qnb5dW2g3hPa&48@6-K$wg{KqUBcGY#eH3Z+NANRj5t$EW5hM&QU-7niK!X7Ei
DI3;M0>ARUBN!(44MU&12$(ciRMKrGtr2sRn9Sp~VNycU<*qsz_+9*q3qER`QW}kaPWm=|pzaY*;2ejzkDGdWvndX9cDXI4Scq$E
-HQ_cQ3c9(BsFfnuMh5-4^g#E6^Ni9DujInCLI)xCX|VfAd-eZ|MW8z;_6XopojnF4U(D|LfnC8sOUL7Fe7;!hhvXoMjG(tA4)v)
y2mlu9H3GIS{AtB1a<+s+~`Wdw|tiPTQ1+mBj5AXv#ykarPDN1(W8s+z3)U9Ud-Rpt9$JK`>S_1LX#QNb4MYt72nfE>%9N2dr1F+
kVpE__ub1oic<oGXI_~U9H;B9ql5}!7q<L!wOyw|PpMqp!EY&>igN`+SNWZCo29wn*080b=^<oKcxTI06&;(n1Lc<}Oc~$CWgyBF
`(QUG?(2Q>J0@8?iBtkURx7Gqae6elqMwH{w0hd6%ku=TN)HkVMjaIdHFrt^xs~$i5}2}X%e57eyq@-Z$lwX63nw7$E3nt(1(jV2
R8SoXS#2BifkS;y587fsqh?hCr-tb`jn5_+O2gg}p_HiZVg1L@Q1+t-(@%lP7K=`eX@B(>M#Ixh`T2ASCL$E++KDIE7}2rz<aHhz
&Cp!Ulf1#S_@UanMoA9dQmZRv>iW8CRd<^FZ#TY93YVNAeO~U=&VZy<12aJzsOP+kJ|p=I@$zfeQAuzpxjyTP)F7@}aq|aOC@b8K
+u9Kq+Z(TlcI(wI#*_m(-ubcEwe-yCxpr`!X%klg#URKM&ct2jon$BO4{OCL3{hEhDj@-b?BJoz2s|!WNja&+<zoRNd@#^^mQoD~
Z={I^`88XY*3y;o&|mC+&sb3`Q<E|5(M?LTxQ#;T<kZ0qaEMo(r@xKZv3ZXtEaS3r8sZOvb}u$|5c<Ik$~@;XbeNMz@()?>60>o8
mMA(sI$ZkpGvpMsRKMxJbZR_61ss!Wj!H+1k6wo2gtGNkHv7l>hpHP8_a#^`Q^~s<ZQsj+3qsK|f7LI+!n{YlPA|D}^-;B-Aa)>r
jm}V*#;8KG$^6t~sWe9NLVbeaIMb<Ak_B0VoXH0JyrE-gH_A1r+}h2M@%jZrH*YuAI?nG|BM>68b#p-rDjr<p$f-Asnzh3{xFC%z
@L6NKhOA$e@uAO$!M<!I&A#9r$b77MLUS=~rbq84C}AvENSvPe;VAi{E)y1A&!~PFgT`;gBh>|lQvdf(Dq00KF}lu=9Vk!o5U#3H
c)V<Vqab^;s9G^4<+hO=RjPDq$-y`hd5PV_?m3J>3NvZDj`c3!h%c5*&TZ2&PYuX!L|mY3(RuOfgVOuL<b+G%%8`}3QH;nfTJ^Kt
;w+^Z9=k+NSAT%WwNC2pzp}}e<y-Yb)4P;klBeJjogwFp)6664o-P@0bRRT1EnPY@j}L2-H7dFxg|~VP|0};$6)iNq3ALdI_7XiT
RR{+~z9iaPMg$-F_`rlhtarS;II)Vi)obBJT&-ux@+z9b09@PcMX#Zl^J|^<LMB7bH!I4nhA2LSW^K+;N|5#aV}$g+g??r=F;vpq
Eca9}x(2_TN;KDh;M2GTO=5#w0{rAF=Uey31{%_w;V8S5S%5O)KeL6H33x|(L60PUtE!hL0q;(k%Nzi9?5rm@c(}bR2xh5`Qyznz
0|))dq}?QZIW17ZD|1Ws4L*G+{ITk#_Ma=>7@;#)To?XA1>5yqaqRWvV>iwW67qLMT;tlHp;jbU4KNydvo&@W>{>#Alh7}I!L>q9
RLh6)Wt%&z;ncZ`EMF-Hf`7G!&g1naT}-I8(+b+UxIq{2EL%Q1l!1VS+Fb$~-c(u^-NNW8Qsq3%U*l&s@#JS(A-obxjuM;h1vt9C
v}KyKro~*et+p02j!(U*!RGS2&u!qTcK3S{mqc9x{?0Ulu?-d_zKlR({VnZdYax_ez79zk7Jmd?0_8Z=iGhV}0TbT>(7d_vKc%Dh
_8RPp7CUuO3gU+IZ+R<P(9?J!x;qD~jNrfzR(Ki1)w8L_)V;i?Fp4u7eFZHnVqB$BEogv%Z=*lC$Q6S^>lnJgV*xfzlwA{wT(ybS
b!{1ItE^bjh3F2{q+pL#2B}swlxcMcRr7Kc&c<P6G>C}H10}M(EUL0J$(7K#2j)n)Cs(V#_QJhNo{<LwaDt^EokK0ep-o9P8b9@H
5h`$gsIFdJ7{Kkf?2qW_l2U$qLLB?t6aRMOAbX@+`mNy+&nc$=8{;Kg*&(G^UEA#cs8~RC07|y?@al6QIEN#oMbf!ITv80%L83M0
Z{)IGa!BeNR?BRj7$r-2Mo$f2Z2
"""),
    ),
    (
        -2357644835213967448732730092242854227163947685168760507307256990820636898157462452232245,
        12192373816030652886472687075208181099072851446332189789927598134515435026574689930882466,
        unpack("""
MGJx5=>rq_vbP*%{}q9)O%P=W?+#<6I%RHqEY~aqKF>$enFj7|%y*Y-zRaT1_Ck{C1haw-_QN`Ur|j8?QlCwX=?O*$;A@lfx7uRL
jGX@Divm-QK_EJquOqDehl_YC6s6+9Ve13V@B;ZrbRK+9Ab>|wsRNGKel<O5u-}|M9FzA&2K;zV?MFkpMgF`+2po*#*SF-#!XTIZ
Q}nwfn)?&iwRRQ?w7GlUsr>&Rx^K$+mcGsi6)`^iz2EHQDe6q1wOz*Mi8x32P##d0BuN1WCKcCY--lJ$dT30EK;h;2cO@{+fuoTx
NF_GK9|ULQbE*xMstS8!M#u?pZu2it<Wqma`IHIXD=+iQgeWiVfm}iFsEy)E0SaRu5Jv4|Q>A=HSbr~((qS|etuPg!X#}xMZ%-LJ
<{wrw>#J^P-p&mOuDg4L@FRmvQd-!Af8<%<4!$Y6_d|7<v=Ht(S|&>b0&qSqoy5V&x<;yRYiK$-R-|X%Kv>;(aeh8R4b>cnm9)Lj
h?8X7iBU%TTWrQm&+o;S<i1xNna7$K@k3SIvt`GC{7=$#R*_5w`?DKbz9i{$8*%C|wv!DE`2i>1)m07~Pz#t+QQZmI5(}h2a*Z4z
8@nV1+KnbDe^z?hs>4-e2IO>wskjHLQF~;F987@)qRR(O15*d_Ne$TL`YFB)WO1z*({t4^_EKJQy^)C)bS^!Aw}WMFws~GpF&7->
!t`A=^9!%hIoK)J^b}6}zWtoy+?<mhu*KlYC+XT4#ZDE%tLc(ZklA3ph5ha%jJ_sue^T+!N;0zuo8v~)ogF`J*6zPRb`5@(0!ZTp
zi1isxcYEksF~At9Y_xnOW9`M=fp&nSkHgBXEc9!PgQ~yOTWtV(|W!QkH82aE&UhV0sAA>$_H%;(MvLy%sTc~%CpXD>|7b)ViIQq
1|aPf>|?lWZzh=rCXvgemb~}g3r%i@B^edy)xvo2P#R86Tfv*<MXyQ<B$TVDq8VG)L=`QNMrKQd$x{Z?z(+&z<lCtjPF-_Yo67nq
O0`hv#<L8!ALvu=x_L@<g9S^?!_i?>t`Y`%MVXU<mr-`5$@a0SD>ik*!>me4qMncY*ULD&P-KTLhIWTBZGx8)d0!ufoBe38TG=ep
A9MeLF{;-4)tk?6>+yCXcbfh&6xO;@<i#Xz@02-r!pApKO69^eMY%4LjHOA|F#q$L(~eJqDKeWvxY8*&n(uoN`}~p+FX@&gOhC^9
nfs3yta_JZG_87(L~`jl8~UFI5uGA_s8|y!a5TF!DR0Th!4y-WR26+RW8-Wg#+M4s$AQY|G_f;RMI_mp$*g?;ZEE?2oav_r9Ap}N
d}4F(_(}pwtJz#up9zbE;WSOEkh`fcGUh@(?=kvS>kXM%<yQ15K<iXnYyN48#lK0s5?cz#7<7;jM5T`RNRr*?C~P<<6owO}Bw_pH
@=1;&i@iNL@(YuDo4C8^`D&_GqcEg->I;EOP-8FkWMu_3vFE5eL}k1o!-(ZoJ@EOyf{Zb$0j!oLB1OV>GAyV@c`lcBW!anK{gpZw
sr3;FCjCOOK3bk%h?p*NdfIAw*MzrzqX^1aiO6~;L6hPmmYY&4Lim}b?K>TI*dJQXhE_xabY)<pej|#7M%Y;$w8Kq}El_KIqoqXt
n~ZGnuix?CR8!s+JwNsMz75~!PH}LDz4l6FDj9ZMSqwnB6-C|CrO`E|@ovjAF4T;{yW4uU#i1N$S4O<8a{4QRs2cyk7kqWJr=1>@
!u`RMP}(o#d$uFc_#?hS8NP_z9#=L0AjMw0U<T-6l3@a{?0Co0E??K3lR3f4Mv>of4@Wk9c48nTm};s<0H#WmSPKJ=o$m%2nUFbt
d~9}Bp=~)Zq8Zsn5p=ava{P;;Zoct~o~1xo_CkDJTb03mDeG08Lsy242d4C>|1x3qo>}{s5K22`OWnYSHFX%6gf;6COm@a799b?l
#$L7N!|hYY!V#I^sv<ufaI`{Bur<Q(8vphZaD;h}3Lo$cAgWD-XLgRQvDt9#FYHI!G84rI^E%JLZjcsz76AG|>rm1j9GkcpV~m?r
h^$w#m7@z<5>nLrt_YPhZQ+xwHZAwcgz*fCUIfY(HW7Il<hm_&9~sxv!(_zKBLw-lHp7CSvMkgq8gx0dg$~7D5laTU2i_0P`|uF@
WO2g}N>{QxmF&7xax!C<sRCOA<cZ;k{=_gSKiwpFF0sv=^aBCP$!{X#N7q;umpTxs3l5bo1GN$O-+eAxVz0!$BrHxkWa2F-$=mVw
+D7-Y-Q_~Ele#Dt1V6a3YkazdZvb+7<HT841mau+_sai^M!7Fsn1=bkS~p3ph{?FqKmfKAWAB@6QO?I@jP&%nMBYmcY}{PHtwQXg
cAENad{B>aD=V7Bl=#&=X$82$BOQmWEk~j9TsJ2I5<k5JhCj2*_6KcT<xVoRPL@DCokmpIYFeuf8TFG&fOLdI#yWtSO1KrQw*L#&
l+ICRh+95;2X_l`A?SIue*7U^C0A!$&{xo{GUn7d=@VWA=(7jYxev3n_wiJ!CgfZtIXtKAT^B;`^6ae)vf6~jxVBo9|BHD+(iCCl
X`;=Wt(ZN>DU$pV8-Da}FU&hOe?#9}ick<8tcZes{A`(y=jF#XhMjX__>ApPFFUCncJIl!;+TKSFj9uR>INDB-^E=}w4YUNPb)<r
iHCFh<i`#agVVt%Th9gIa2rj=z<dy}lL&pyxLCYqQUK)+yq&OGp-}XdzutO0n_yVXEEY&TJ3NGy#HROmEumlt=MB60J33<OIAg<?
4}4G(UKEP-wd!gq<1glX+=Qd@c9HwPNjtA*f{qGrtA9*``$A<(NN)~Ntsb2DRkl`S{|Da`S|w2B7(c7>Mg}(hKZ*ApCSKQUWH~|B
s$8lWCP+f#oA1Gv1i5aX$;+HxEKCG)%t!u{$9`zZE^PCe*`jMo6U0@ITO-?OKNuI{YpA#4eo0^ObOJw{x@w^XU-SL(tMk}&3ldwC
%tn*u@phm#$noVD0!*Z22Fa@7Y3%{XTGqG1*`%}2qO4yEXD6>0ZvlTP12#AblEG*<6WNscoN8>YH<+EYiG~OdSFR3~so;l!P`rU3
liG^>#)wedB9F7QP)Q5RM4mA4;RpWI9ZR>r*D}#+-s<AV^a|JRKX<_sXpDQkRM%e!;y1L+PFyW<MfXhL7S@w_#=u~Fk=5s}+-P1y
D$KGA{CVqQT=0>EqiO5uiACgViAv+$h(+zNp5#OW7a%-Vs|7Q|U@)sSRlm;=K}hrMkGj~7F?r7JWfa%2rM+KpaY?_s>P$;|gkoaW
5*9}cE!TY3I@M8CCo`cr@)bUwD&0xmXULFpgR<J>iz_$!olRbY7{>#{cySZUh<BUc9`^{}ANiowD;E1+7~u9Hf7`<)h30RF_VS+%
C+%N^BGKzeIWu_kgu;mfJj~OWeN>2xY;pg`cbi$@SADJWye`xvNx{BNIxNKYCtK0ulK++gX%|}75V!i4Kt$-0z~4eLl$!<rZ__(v
8)c;@y0nbXsXy@=Eedc#S)K
"""),
        unpack("""
MF}s6bK0M3wU<-A<oo_-Zeq#z`RIz~7@d($wpGb1b-6bF50}NP<Rz9wav<656KiJ-mkq5nJss>e<6!?I1}m6ouZl(q?2KKd8l^}Z
O}ny1a2oUbPS~YL%f(;flvr>!*4}lSaZJ+`4#iyyb=OzW-!Kl!QiMU81oAX87hwc=n-}v0CXFTJB1bbOREij~3i+{tPv*6vUZO3J
j1kVxx$*T>;dz?-Rv2I`Lel`y3TJ=jx%XXCai$UDnhg`=C~g=In4C5)hbY2=B;4VCzewjE_5uZN4$PJZ64>XkC^d8YA4>Tm#n(Ct
R&?H{{pv#{E^_p{tE26AHMJU^)m@Y)w(#Sybl?+h6S&vI!*0y;Hz2Lz!8b|)Dnkc^R>m9td?^Nvgv^P&zb&LoX4r*CsF3I~y*!mE
)L`DpLiXhowUn!bH()Ayr!(v2(V9_Qfgwc|RwzjSDN2%P$*;Syt4jjaEMHtMy_pmL7DCPiExj6-UzmP{TYx6YQcKWiVf`|3e}*&x
1lw)Xt@UP0;l57s8Wd}MJ5my8A}YCsf5WZ}8H6YSlR-wwa7+fwXMfF!3lRg+r+4q22f)g68pGB%sX!XM;EDNNdf>UJIi>kEQ&1_O
l9IVZeZeqhR1OWstm8LcU|n!Z=BmKX>#-vjm|Ol$c6Ln#0Nu7ps0nN`cY68)e_xNVR1CV<i^y|=K!1H?7Ur8An<l4*)88n`B>gaN
RIk%2PdJmX2n&p%y^Dj8`-W#W4&K#>oNt(PlgCR=P7n*5I3I?;HuZdaD3I7CnizI^1@|_Si5g{>rd6*^W`JkW8Pxm>ODRTqjDYkF
eNkoM^sN?+Q~8T#QApfu{jP)^1~e~?vLYJF3@@cmO8SgKV%7ps#`p?X>M@@q%Jz<3462I|c?aC;^x4f%lcbpKJ$fz2bpyY)XrMEw
cT#3X(B59Gt<@#Ojq%I;3NXFru4gqK<>0|9;15So2F~e;8flAYYzoRZZ<C4bI%ZLySGfTDa{^i2(f?U)w}?2vt+}^p50nC&j9SIZ
*}_wy>KoNBOL97;MDyR6Rou>+(QR{p&Xxji?4wORQDes0biOegX2SSsfZe+F4=U{>GMM(c+~)W&UqJOU;-i}gxz;$(n%Fx=6?3oO
ri7dr=Sr47mqfl19&>kCs2oAo<J1Urd8)-7t{YC}`#4e+vsk>P)oB+*U#_B+hWL%F+AyA<34@b&5nltRk<geS_T^QiaI^=}))g*{
ML;LbQx*u7R3t@dK2hYNXl;)HddPn_@8THLG?;2|E!#~$=TmKt+Vd=+%|+8Yi0Mb3l}$<{g={QnS+#^(<rt*688=i$zZszq@j0bo
=MCH!o@)$wiJ{%UW1wd_$aoibwQt1MayDeM3=k2D8At5A6*V<qs#JNmF~sPs=(3`jC3fU(q8T*_yImKi&ToxdmoLqxhtqEsPdA)_
NVCAqGhN{3z^JAfU})&yV5T4tSPi!@S-Lnf<4S<Yn2E-1NQPu=Q#R&JyGm6K-24lxXelje22NvAwFcS<f8VE0@+vg^!K7&n)ac7W
IhveH)B6!3aygn^FUrF>I~lH2k^~d737!TCIAhS1A5r<SE2m(KE**NGU6nUuN#=tMRwltSJi!s$PQRA6RJKJ-G;J?dcn#?^&aDa3
b;d}w3lYn=tOO}wVU6iQMdu#0Oaj~jEC+@3RFq;-=^Tujq$;DA4c)(F64RGq%hA=zi`)HH*uH>QB*{vs3c;PT$BpJ~%1w2kzFktD
S-%vIo!d&N3XfI$k(#SJ2y&xE(Qh2glOsn$p$^fL@2?d{E#LaT2FnpaqM34tPqWZx<XQ0p>_J?9Vu)f7Vst539N8y-WWK$b`M1>d
F-;duB{b`ZDi2;Ks$E50FFU`nEoR?<afy+}S?<?R_NyIh{%2~>1f^P^y`T^85EC^y^w`g1&OlH!3X*E(7^k{ZLJ@y3|H?QmSsxK(
pH(bdTINuyw~*eD4(;p)E>hRp45>kpC&T7Kb|w_fyG)+;?71jt<k=aqGI>XFobXtFNkQ7l6EhX9Tla5z=_>=j&j*JRMkj@^+uSik
Y)C>-3;J2JzNMZRj3kvaZ3L5aGy(2>Q%wNb<9#4t2`vG-NQQP6y8^}B?dP=uRIIg6J*8%pvH>RGVIB<ioGuC@TMov{N?4kh4Dq7f
Vq$GPFV>ef;S9KjsgAjyTL(p}snZe1O&z{|@RPm!_YUQ*m_6lyjB-+(tCn_-YM3P1dO@jo1{U<3+(%=(*-a;J3PH6_856vyVN#M7
FI7c<%*hf9hN3tL*Z=mG8=;BF<`YTI;>h%!Tmf@(>-doCb7t-6mMJOJ1q-n_*@_K-Ykvc-fT#+!tNs1azrXlwH`ZCuR{2^an#f`>
(FU_vHh<@^rTO+XA}PjrM)bMYM=<fnKYksPADQK#Zk=Ch0O(uf1YB0Bj_3o8%V?Ch33iPNKv|`ZrGFG%71es+SS~(qYuT~>uMCbx
r>8Vv<z55Y(F3Fb4FrMh=ZIE(9rEe`#Z96u+yN*b9Pwg$JRa2#Lw*#Qm4W4)@uBdWh4x(*XcQVQqMMA>9(>4k+JmaquoUfw#Y8dp
<2fkh1l1v-N7?wdYCMg}TmQMrQt!H5;j6GLOsj2#&}W*@-9xoEQZsnoX1j~yZq+mP$yQTfk2eZ)&z@U5zRFJ9UII|L0N7)*TYrnl
g{2Zq!odTJj2&DCe2}7oFRD<<<4@=l`e(uMnUD;#u0*yCUVIQIrP%2`aN0Lc#-F_BFMr3X&{9kWaK$B_AWWQhM}9Oi9~fOrN`iAF
k$vP|BGQ;5(&KV!Cq{hcWjhMjgaqpdQ5b8FC3Ah1O)2cq=yv$%&6pgl<q0!1k|N4a=4k?Rq-Q)weSbjz!X?_ka4qC4oXv%i@IeA}
CP-RkC3cGCh(@e>lOFly!8%^1QbDl$=d=a<uew(QIS{=_$1W^w(h?E_{a@Ls=X&=CsQlr|41Y0=X-gv0I?z+t`aHZ)JfQ8sWLXl0
Qu+w$jMk)53%8Pc<fUL!vc%#jYt8Mp>%!3Dh`N&qi(eG{A#L^@BlwDtKZy0ki#47MET{ldr(FR5^D&j5nXUU}w*r#n=ElIga|RI3
AyQZqz8e+1R^Ko!3}3^WOfJ#|!P>$A#m2yJRuAKd!J0{R^lKvxbP~y6r-cbh#a|k{StCrn6T)0Z=~$rRKp`M?|G~bVdMDWqRl;n)
yyd@Q$E7_=;D_)p&NzH~dDu38;g;uFJr`2UfDp<nN}wqyPJdgX#(KM}r&+eE7}Txau4%RQ#d%GwZ=hxj^<T=L3O!K+?3!>^#Y<ph
HNToyqz+l+?<z3oI<`5@?ES5_TX9EQw(Adk+m6(3B%#2csu}QqBBxh2=Ont|L8omAcXULECvw%r|00fa2mw-FV=h}r7mrI|Co;{P
HDCNInJd)^;=2Vo=v;_(x#-5rYbN3HHSm{eWL)eLL}&1%$`f^JpGQTwMLVw=a0vURx+lTg%mX4^TihoEG&}f`Hq+o)j3sDr>hZ#A
dFwfmJz3A)WGFTF$0%k4Xa
"""),
    ),
    (
        5389513263874153355995377049930191184052036179022780965658964649148430547788893848577543,
        0,
        unpack("""
Q4__g!Fu>RmZk{OW3>VPMJf%@<60WTce-0iOD4$n2B|}Tt)SgCEk8ReEf$q8lLC2{LWx={rzb@tS+h51+WDaP%yhH-kHZ^arq!NT
fiqGXMq~M*!YxyEd2DLlrYQa%n=95filOaHyNhjCuZsi16M2q!U!(=!-oV^;rhQF?^CWPqpWhGo;R{$G8#ECYe{o@Pp>k=1N>O)h
_}WjVQB!2BEP^&LiS>bQkbFntVJC%+H%1;n!-?aqOA#jY*eW2#9Hrci(1}c(f@;nEXi?>ld7Z8~YE+2$XI~K+K?)PSC8ZtB1mQQ~
d3)d;#i)@v{8a)650Wgu4<e?`^l&M`$$Lq7hz;p-hH4A+K3YbPp#AAG2a)o)6ZFKj@Apf@?J(Y^Pq++3IfnkaQIDa#-5wFZaZ)pb
jXwq(x9iA5MCbkswl3IK0}@}65-%!X*t_l~$!(l$v4rx<)?XXoGQ*t5-{hbJ2a=Zxkgeof@}T`hj)nD5Si0q|XZ`J4ikME$A5dcK
M_Bj-#tR4uVONJ(d5j*f$0vJn8thjE3vH<a;Y-dlg}gNkYIX4K({TA~4BK1Z!PNHD(sL+>77KiV2CNyA6=ARDa-f?`^yDyWUAcE8
H8wFTSOm4!UNdHQCyFYP6Ww2x;|Oy7>}i43&{bFudjwo{J=DH)Fk_a27G;~tQ#b7x@+>sgAkdwRE0?v5!Pe+tqOy<gu*PqDb#3Kx
xHrB)YHpSU)`h-K#Qm1`j{>P)RQOuQNI@T@+YD5YQp-A|o)VK;4{cbsYD1<B2)t2)*3Xz+!!%~P7|KOMOi+!UX6a*}jLAncvM!M<
ix|(n32I^L<xdd181IY<j%}Y+&WerQij>AFvbddCw^mERh!rRdD%)%@K96Eew^|&BL|J@T=x1WnpI6w)mT$pJY4#Uo5`Gk@@@Is)
zM*jj?`@^|kQqPAVr>JhuQvJi_xPlTSZ!fUko?)1Jf2<70`|a~CITjdN!O$lEF_d!8QRfiylOBiTc(f(d*4be%@8^I3=}kz(+y0K
B|cx(-m`)pi8tC1UuwC-$M1VSYe66-pN=SEz@ChCM+ePB7#NZNd!arBJW&J#{O)Bn2s#q3V*V2ICB@_2s4k8TCZob0Ts)d+#KY`G
zUU}+%+0=L<D(#++KGxcJ{qyZyJJ7QWMb*AN7Qb=A~=;hHCH>YGD~$EP_%-lwcZuzOT!_a^$uC21x}9F1Ny2~#W?nc?rl9hn^NHF
&}bZ?dR?#9{n8wuG5$h|iKo?{cV+!F;1wy&Oy=pVc4j$bj;(La#`tbL9H=C6?#m@7&Ce%cT>kV6C0OtwQN`kBLLtrdugiL|-C`Ri
S~x1@{g1sI1I(h3(Qip5Ow$8i2v!4}{YO!M0kWWLiZJZ}CCg}8Y%E;7a>$b9edZ8KeS^i`Er)Q=$5+^%4%@Qc5ZX}zZ?&UYSh1(}
Uu?&I{D`eI94b??RPygZEIE0<ZNO(b72Z1~j0Ky93ix0F1#A?TO^Z!8z92?Uuwl1FD^_<Ev??#VdZ>*~8s$uchK-0GJH(lV^K11C
dt1AR-I!3vtZ!EXy?9S(wLbltXGe;@$iD7_{*}^AmOUL5?X$W5M$02bX?y(pzDV<70YWej%&>{r4`J|CRM&~dggp5-zPAx^#FInX
idpo+J+&uR7@>+#5hsUy(8(}PyM_v~(}fzMYUswpB=LG4D``H8tZSYeO&o8Oq~QPvH8o>aX$(olaKj;&M0Tps&0$r*4q(Mi80mpp
LcWhSUDwYUL4m)~kUnY$g@>wkWY{V7)V)k#Be>)g3B(RfTQopjfMCyfpd)Q!7;X<JrwU84FPh%io1jUi*PAC2EDb?Xi<DU0lWDiF
tUZ1xv{|8IlFkR?r<h{D^*@ZLhf4I%`W1M#e*j)fJS8aqOtmT*!0-CE^5l9h+2GDHWf(-V@8`R}X#J*@d$ckFa-RRWnn;I62Z%F~
eIXO0j4Q-0hN`(M;i8NLk<Nt5H2Y&_Fgar-(_j9iUd3?Fc_oN3WiZ6H%xz-2qDG!3mJ<Q3@u&XQuVUB5@LOBUS#C#wBK11^qH;vL
>l1k2CA!rz*(Rh7)=?YVWt5_9EAf%#kJG=}`K5=N_K0I9CGEJhso%*+mW*UH%gl}}Zg_PIK#2_vb3IoDOx_}e8Rz+x=FTE&n~6ey
|4@{=2y~-`g>5~q>aT={@(oG~9_YJOs+RE|yjI_?4BmC7Gv>V#NPdI6PLl4r6(q5Al8SQdW5JPPSWRdNN<bcEEjK-N0!ud&TB=v@
7Px2e7u-@wmV=s~zUs>G44Aj~)$4Zb3m1|_7Ukr*q`<_!1U5PCp_MM_h;~ObGU<QMo7)&M+fxi@9vUloMJo1lz9ExkWC&aQB5y>*
<Z^-(He_^<(Pjcf9pd2<v<~K2`QRJyt;bG~BCUaN(SK7?<K&q!!Utt)KZwb9TxtnVG=}fBa92iH!l&rOMBlXiifgEb#E@y)_uIkn
sVY|TS=olStIU<gHZSNAwbd^KC{QwkOLNK6q@a(HX9p4Rvi<QY?O1h{Wi!u0;w&iu&CI`z6vCTarUR`wp}1xZiphgBcm$0&L-N9r
sjhyM_Rnpk+l7b0ZUO!`i?u8!V)C8B_?!jZ%>!(uYd}00Tk7@9<XhT}>PseHS(|UX%l;L@XY?SFYDo7~#QrmVZQ|_zM-6fw51vU+
5SF82$Q3uC)PrkFb1d?&9}EkXMEQtqE;_Zs7Q4Gn`JM{<8(a=1@6s;xGw3QCYF0vuvW5@%QkRaTF=bRlT#-^#P?aOY$gfnm&j_(O
XkQX%W_%RPf<-9Kp)Jy5*jx;c06=39F2|D(mJUTFJ4ZK4&!oOOi^b)|N7Sy;I1}6vSj8}v{cb8zT<iT#^(5nofmbo_1=u8gRjnz#
0@{ry12QM<!iQreSzqo@(^c42LIFbYrfCZB7o2e@%IHL1_M6m&?6oOuX^QV5cBoG7zYMt|I!JOaco0<lV2jUpLnXveG#j~$;XT{v
fyaO=1ng#5TLeCaiRN1S9kP{~N}<Cc*paGPOJaP+y&@;#OGmM}!(Cd>2%^&YC!M=$0fxb)2Us%|z)qY);!F({7w{Zs_>|eJ7hfF_
14f6fywDR`?!;t;OQpSaO3+Gh%0e9Kn52G5<Sfv>6OgvemE-B@#A!36_uTrh%jc3N{c0wDtxw2oQX?PbUW92;d*tfjpH@lurZQ?2
=Hf&)66L{qBm0UL<On||Kr2;wQWldx#{kRBmX;x(poq(ftwE|I*EeW@dkfLZ3o0&V(xP}+Crf55W`q77BD=#}eEp#XD$F+=|LEFC
!|Kiq2v5N9>K)#TW)Dk2z7U^3pZ8T_lxlZOK{rK&Ay7PFUC2GQWzI_7KyY@Qxce27(?2_Ue2V6v9`DIkv~LuD7Ef^0Qo)l<7)sTq
SBR0@!?~P}qZB~_*}JBBBaiz|xEFG|*bHP><ECbJxf!twA~1J^o5g41Kk*$5krR8_YYpkYW#~3+zrSKp?id-+>-sJj`-ETizC9Bi
497a*MIzZ5=o&~G;<n}`&paF$Zz&I!%+fqvMfLtE#=H!Lmh@fUv3H%~n-W5<m>VVrv=5BM-0tJ=@*ihG!$qP)oPf<ZfVTutlf?9$
YZ1&FTbDu!Q*Zx<62u#*GFTiO;04s-0YYE9y^~iYrIMq`s4(vM=7tn0y_t4_SvX3J3qgibvXtvpHz4@g>wt;d*@{-<c#w*s6nOi&
Eu-5prtlzQ)$C4f1h;&{S{4_C&2{_=89kgSYlQUW>%#oqUz7=u#F?K8iod#j^)`u)0qIN)xlTBkO-~<<Ifw9LP`TxUQACn4`)|Fx
S&gBc#+#|8QeD8;OyUqRsB@ZM<)Te&qi;<O^mdeAXc6^x&v$s6UYf!e!SH)@m_;lb1q((?Yo+TiC`d!T9B@^itHqV2`?y7~jQ;lI
0mRRlA%Avp{-e4&w=`qV37WQ`Tj6@{pSFM&7a1-oxm|f(q_j05QBq=(hlSvU!G6~by^tt1^(!QAd>aDoBDgmct;=<W$-8^o)7y*B
J{-_`
"""),
        unpack("""

"""),
    ),
    (
        3631399601773745005586485648676418711056757011776978461563367894221009576725024625131650,
        3277978154401830538739104143081636409096756880866787508284872532544935495088150883451898,
        unpack("""
QVNzka-ckRwFA|~Gw!h#R&&o>YYSYQbK~F32a6r^SCc-FBIBDfF?WfI5i=)cYl&Pi;y@C6Zc3_D7KM35#BFc`hn7lr(E4&Zq%5KY
p#N}F5_pb($&+Y}NG+S&qzX~J*He|!>DO>5$|lmLXKEVgpbEPbk^FC0;ge4$JzU*%D5+?TzEPEg&D%zH;vnfmiH+j=zDlDOse(iq
+v$mA9ZXhKFbevXg%zHQUzzyfuQG^7Vj$eWZjlGO==hf32$@|t;j#eg=ST^7&mC%0fCIVW2CC~h%8}EDpx7%0PGEl-;xUQy^x9XP
Mj38`DCvzVzAs0aRsk()4$K{3?vPnVBDMjmX42HS)zQ?hMZT_%iz=~V1s#HHif_|7@X{uh);&(QbAuZCDyF#R2}?C>vXvg?UbAK^
Yre}10~cUYX=yfT>xZ9W_q%IX0vhlLvC*ClV5jH4+V81$d4X>yUU2>M(&1c-_7R=@>{|dlmM>m#!Bj50Zmfi(&M{7#@V%POsT#5P
*&Hr&FUuvZjo+z!lAG^l{V#;)oCda^l&cq50th_Oe1!;Lt-b01b>All!zO|;hwJXbI9>64{4*rd(DmM+u=b)I6xR~PBhcMhcBTwL
2)97DcU$QkRWSl!FaGaO_{++1BLkK}#1&QC>&n*{7Ry|+SqX_gPT4Ahn=}rH`((p9x}+L@tJI?r{bDynwRiss|9AJ8pJ~W{{B>|o
jY4FC-YLa!bY${JfIARu9U$j7POWgHrchdjAP`S=88<sIvEpHDH;Wjz^ypd(_v+m?eaJEJ^J=ygk4q;$A<aE43q$Y2Ki8!;`3t*w
fPIismi6m?-%BhKnG<#;#ikk@nhg`ryOU49^k}80Y;)vx;KlF+-uPQ@Y7*})B*YZvHl&bnU|S3F&(O2lw8yT^br1>yhF#{_rg#t~
!9kxl(W1Ij-yZGl<QL*+czwCHDU=5!Oj45j<8{AxIm{>$S3lxWuN1<bdr!MS<A-$hjbD|e1ehZSHKkU_Q+#e=nOtCp@EpbF@`g!1
It(91C6)YP>9O3LhBn$ou9rT`*TODO6%ATaJ0WW(S3{}>F8e;gJChJ%f<iWfFIm7vAZDxxH$BDo@((R^g)pMgkJ}CcVnw2HAt^S3
TGw4i9kZU(ZV`~1R6On17b~4=oPSP|#jn{&mMY;IN{&<y`wkBVBVy0aZmPm?g3${ZQ;6V$ZA@|t7V+w9ksw2PpZ=B*1(T62{j2iC
?S!*LsQkPz{3w2i%Vh))UQswuQuJu$2$P?>Gs2~MMfp)wb>cVkff|buCkH5nwAP)W69TviazG~p<JMxCw0IlIIk5WQ#hHe(R~r;p
The+X!A#Ktd;3u_@bGwY&;8wvB6`rgt13m~zF{n1EV6j>pR0&|<CemE^b?kie5f~Bbit8<17YUQQl-I~G}2re1zBFZfjSQ4{mm~9
JB~)Wb8<=9p843F|4Syh=2`1AV&Dr_(xZEllE#x1bw{l~74};@K^LWNGPQDGl-xX|zwJD+i*aXiHLjQSY`{*;IMk9;lTQ<QNDew)
uv|M4S0DJ+kGmvr-LO)x6^#h8LH>U#0C+;HtVV{ZBOSC3lmiT6XKIZu1ENP$;RDdMkolc4%IEf860#XmVd8BWCl(XAys_5B<S->~
VhWL`u3R&k*x&NL?geBbi+ZT7%|drku={wJ{LG#jL%&}QVF$r#s!4Qvd}0+7KKPTtiQGVwiUOPmK5DE@8Tz)L;~rOkzi+=_vLOsT
?)+kKXkLsB^%x~=f5%(Cb}Jsj>S0=1bY`8NF@PJOY1K;Q>ktYTNZ+-1V;5hK?hj83ePCr2x~~NEO`Y%6=aZ_TB;ZG__|xRP+B7ze
Rnx(oL!(RBl2ni6qlf`zd7UroUSm*`2f=fu0~i^4*)<YZ)@jXZM2c;rZG=W*$pYW3br9iGwAPe%;Kc=IMjD_;8%XC<zc(92S=o+%
4KBVSo7*6Re)W%lb_$Ft*9K3~hJ}$Vz7&YE4+6qGIvCm>7lB>fBxDf7@z<wbx9fM(;=j4>Lmp?Et#QW*8oJoN`~oT9=WtapbNuX5
yWHT)*4QhVNj<gj$tTh=fsC@q(g`kUKjrhWlIBVI8KRT6%~{Dbk0yFGKPT2NUK8^!qziIzFMI-e#4}|&x{1!N&&fC7ZtE22uH@8(
Zvpw^)1+?}us>NyrR#U7hX-~@CnacX`$xZ9wkz^okSzG9o!xS#&-*0uY0O>lUni15$s;%7n?A95j-PR+AGRkTc4g0GTJbS6#oGyY
Y_zQpW(31XEM{Z-2tRCG*p+B@z4YtNrECxRB|OIQ0f)z`#dzD4MD!k^ktzwLfnx#J2=5lmng@Bjxv)i-Aqi!?Aiw`(!?G9`AY@TB
A6O|Dvob}S5c8=ac%a&8xG6>)`=jVs`YVfP1{5h?c%P92L5mJT2Lss=Uc$!YTF^`(TsX<R8($>N-?un26MdnZ!;X9wG)($ets|P$
nW9yMz_4}EK9iI%FVv{~ax)v}+H279DI2H;1@w|42r^%WWC%cYaGni5pDzX=YzH`J8*Vqt@p?|+P_#{pwV;-6ZQqidTuV7eV&i)S
ktQ_iOfvyrE<YK$Khs0nY$2m47}hmV6H~{9^E#zta;W~SP-Sh8a~_<^L9#(SEY_UJ1VknjO)b<Q|FQPi0~=36u*nNAPz4ZZJcND^
PNRj`2zeX#Te|sUuJqfKcM0;p%y!^ZYd5x&%*phQ;-mbENPJ3m=~h1uigH@<?81bcQerFcD3;YhHlP9!z^?%gF9qxN?eq|R+7IZ%
{jz7AVtpgsWSG+mW6lgKB#f=xXu;<GEGHQ;`JV$-&NzDvP{v_O8c{IsR=^l5H?R=dmB7Se!q$kgN22g#Ks_wSND>!K6RuZeY-^#a
7)9wIbi#<u3|Ge)9~@|>l0;u`j7R}hX})mk>rS6Sp^avrZg4;g3+NUZ&}mW$ba^f=Trh0|FTn^#LGZrAeblhRDz5%D|J8G^f-*?H
2-)*4`T58;f`H0$G3g@Lg;Pr7X?3DAgA=H`PN{kUCftlxGM^K%RZJcdS%N+`f>p9I4OKkWL;`1%%7$>#ID0}rqsv5UM($eu6~@k<
#KO8WcO+TN5(o%!L&o9!&;SpD!(ZT|fm!!6zG{~Sp6dsO5mvQ=?VkwHOk`HgV{fjHu91I&T$|Icf)W;t>1MujiU9%HQFSo-o&KEG
Og|pgNXwyi0P$OjQERnuWv*)i6T_~ubDJbIyVu%v+A(qp_X=7tN=+;>DX5!ILx`@sQf4*BYQ{4W%6vQIlrQoAyV3U6yV|&5cx78x
QToXtCRwnvZ%e((ye#~oeOIGet2QzzT^X@5m~HzjuPG(LpAhkp`u|ipW9n-i#dyCOW243O-Mx1deaz$U1So$t83GG8u?(nU1VV;>
IGirPov-Nrq7)Cf#$Kaju2*4o`4cKcVKG^&#0$ThfGUTfF-A34WIVH1IC5CVe1+1l=PLnX_JG#O{Ez9XwoC+$CvXPp8{=#N&irHX
0t{!I8cOH5=<5rzCb^<b*<2URMIz+f`qTcImXn%J-FI%jZ^v43wUCr9H^}xWqAL@Q!9<?JUMCEmx*Cz=&+Ae_q!?HqV@AHAsexk+
lH_MQG!PX9S`gLONU{H4s5?npH)m070>xn+b88H=CAwyK6x_Y*W65#YP4~e70Rk4Y85cYcEcm!jdUFJI+WuqKBscu=*UnMjtkvLI
=zwz>MMt)ZKz5<|b{HAM*3Da@zm+NZy4YZO$*4JN3ke9d9=o~2)@1Tf`=CcEP*Mw5Y!BXD^XTqnxX2cH`2r|_p7lBjaOv)R9_bqD
f8)Yo_m=dH<a;~z{QPuIUjQGVk(A0wOu0&1&FKJw%g9^b{8g|M&UBkdmfI?26AEGq0@-cK@DLSk>So`4N@6?wc-1gSb#SKXcA)n_
XKWOz?J!s5pK>BbP%U>>O6@gkMqW$)o7M*E8%fN*3y%bRRS(G+BVp_i<M(r=(xbBYJ3eig%~;H*&Q0yMs#`bi2`1Q+p+Llk5c)-W
3aP6Ck#N_lGtH7A*se4t-B?{Fe0+R{%$yf|Tc`
"""),
        unpack("""
QV+)%C7}VdzCB0|WCD_{vaj#<rkCzQYn5ZkNVAeO>6H8CbP*4F9)KFe!u&9h__atUoco;jW4ks;>QXJC;n&L{f$JQ8$p)cV#)kM3
3D)9M5FgS#8_(D!%{}&J!k?`e`KAO~9e?@LrA(C;ld<!dSYe8%1%q$H25f(|ujN&K_sPWk3p3T#C-8Ji-gG$33BZ#!5HWaG#!YjT
b0Rcv!+KU!S_v9GrO7P8-OLNV-3w-vqs-&^Qq#6v0dmli04bwR0IeF3A`kLDH()1y8kFm^R&*<Wc-RyF9YD^)l!MtFb`LH)uPSAl
A-9#;FH(!uMNe|oRso9`pS71dLV%jF0Sh&dik$#kap4sF{7Q-LtNeHW>zXCDmtXg4&>tug*3>QYL`kq!|3ejHZl6jpr!0^z{`_Y$
;q<MkO*e?q?>WRPOnh~2J=^nF0p)XWk~sc#m=<Ob)!UlUnsf>EUotV;T6oU-4DV>4fFbzxh6XM^o$<|>xf_@rX;%r@DGxy)`U!3U
_geg<nCI~fr>MzxlmzjL16Y&LJMy@RLC$|z1tTkW%IQ1gKHwHy+%UByI(Y;x%=#6bsZ$BdSo>X%f%7Y6Gsdint6V^VOGt~%_gQ{6
c`WkycceI2iTNc;pRWKSzqeD|XASk!PjF5dPjrID@+qOpSqs3>v^vD`dzQR(F^gJV5A{1CA5ldssWt_398WaMW6NQ|2EM3NZ2#cO
-%S%TECDw1QOnVWH~(b~n5V807>X>JO&PUn3rC>zjL?n~``OtNyF0eHh~!!a;W)G+%k59jgZ87dN62heQDnJY4&}^meRlu6`9luy
@cf5sMcSmL5I_;!+seEzh&>;AuhDhEuCZ6pHJEtVwT39Hq4T$tuSy9*Bj11WvBPyI!&Af4%v&97xfZX?;AdG&6KA}>m{vl*TfQF5
)?qiHm)0_e!igTW)Fk;XVh2z@CY(^&VlsZuNLX3bCuzi@^219j$MfecK%o(D{2TgJ4vf2#fj{KVE=J{gB9pK!VO)WMa+xARc};J;
(Sg0L08Gc&1e(5j>@<kkd^1ZNmbBQqd03djoYXq-Ao;Y$o}|O10k8srCT~4lzC}Q-86Dp@)CuFiL4KVoK=!|0utF$9gXZsP(>I)Y
j*(ph*x!^-OW`4ImAnKNYg+w}wJSZLdpOa6k?r0NJ2&H(F_Ys6gl)Tg@uYd{9;5?Y>=ygAX_5_I^G0C|<B19lAepGoAh&OCISXpO
6vY{ucRC8JXGT5CAU&qVUbvJZ;L4mg<2;4`{dB%Qz{$sKp6xwJW?f-c1hBd89|WGPG=BhV>M923G#eY}PxhI04;!_2DVEH~0g)Rl
nu<y3SOf89g{E*`I;Lv)GI9;IfQx(~RN1oD5x3%B9RCp5I$cNMZ-dI8O~gWjQVz?|u0mHEl5(Af8WA=c5p6(9$eJ!gsmnWF*$Ip9
4(FVljWi~Wq`WBtr$>{a{7S%9!9%Av35H88IS5OBq}h=(p>0%fltVlQ7_?bnx$h2&3Cgg4hIUj5%uVKm&oAUn_Q*Av0b3PDwmMd*
-=%Y*xXFiCLlKQt>P3Yq-*s{y=_s7(h)8DcCGq%0Wrg=8WWY*JgF)XDHVjT@>_Z10vl-Gt<V4rrFr5q3VYRb>q4cXklyq`!2LeO7
)VA3pW>ti?ty{UB@hv+|`k2d4{WO5A<3nScF{6CzPwqq<-ag^G7fAEdxYMX8Wz8_TuW-9n#oWduj^p@*05(_uGP@E4#{-o&;-`!p
rfy<5aTZ+asL4y|UYM(BbML*-3#NmEKzeF{7DA^_>^TeMbHIb%0{*%?hA<j5LfX+TEk#v?O-^LicZdG-BrvfF|5%nhe8SQJy<&Tc
GIuFsE>VVUE9^mR0(yb0hC}GOHDep5{eL>_d6s|yFn=x}x67Z>Y}pa*+4xYPH;uulBRL%qX9qQet{T@<X56YmikO;^?pTbNRUs|W
chvNhAtVy92|4||IPU{3<S2?E((6EZBBOuXt6tBJU08zTF+ZUX{A6SEUce~0sixtcpAkH=(BVb^7ZAR+?LhB{Qe&6)=ZXJyg~VWG
7>#aY`Mc<%WWvf)yvWb*r|tb;qIja&bedL4lh0Q?=5H&2t}gYO7O2!2JG>+Yo7@rW4IO260PMUr5~F21;G}EWcMo0EHHcfk>mqT0
<+abmDs0<!JW`><<K6hq*k!!nXIVBqxd9WPkkYfB@szCfIB0H7-IML<03Efxc9wns`Xr=#Yp*d6<H5pmBK!xd=y2~?A4&4N;OJE|
sVlI}W;CB|WU}<(AEioZ6!yX%68{P5-+|rCiDD&tQQ+NQpsKi$YW_(7Zf=I4g6+T`qEFCdaOxQQhD6;d5SXrdd|-lOyAEY8iMfMp
C&P07$A~Z~K{r)05HbU^J;t+;xdrcB26;?p28{S_(`DOZ$5jS&;B2}LNUtQKsLwrnaDT_a@GkhG+}>**rX}XFi~dEr#Y$1#bo^f5
geTp!+kc0H&F7M0)%BsRd@Va=to8kkq<|B8c&JoaNszpQvN~F;!-F?VH))!^g<jHV1`#1_`rYeGBp|ZZsW0$Tp_4J}bT6aOBAy*G
#>>yExBwyVItk{M?KFfi@0}{_vZY*_o`52xwL4!0M42`cB=jeNOZiW0RCp4mfN7|$-oF%>ygcM^DOUs6lLZPbijuoQ+_ZypX#og_
9JW}1Rt%NJC(9fj?sJsFhj%x{l6blRf*VzgA|jAN>u$1Qw?DSMj3EaCa~xq@@X(U)1dL6K@!yS3kVS|eYW&H7Cov25^B+PE<Km^I
f`sRrZ@s;SWQ;)P!v!Dn??l0)!B}ZlT9o`m#yku)n1FiJ+I$w$9C1v}dqW3=@)}phqD1G-J`RAlZrG80FA~<MmDIQF9KC6Ya|u&~
tEa~-MjvVtJuiDh5a)cShr-T#Z3wK)&3<7Bto=_kR7@de|HuW78>|bw%?W6gY6{uzBF$cDMBBChdyE@p`Ac@7?gp62OW4te4haMR
h#?`&YAiAW4El;%Y+2``VQX6>QIdY8!be_fflA$)G(J{*(O!tx-w<)VJm6!;HP1%MDcU2u(U835RqV)LRKw4tZlL~sO&e}&0YX$H
D+zhgD1$Vw53O!){N*{<W&<s>7#jg-L9dT0&>b2kY9Mg{LAKJ1yAxXgTM;SR%rv`?4*TW^Ng2b{TBx)C(#_Mv%ZdWqRvSy%`X3sy
I{SRW!)W#mkQUTp-)##gme}P_!51-W5{_6pW7_Yf@D1ZQo++SW*gyLxRZRI}mB+Peb@C|Tyst@0>00nL^<6}d{8f>4D?O@@^{~%s
x_Y#bDSBHeU^is=4a4vhc((_FDi>-7*_UL4_{--4Ui@2DWW<2ZPdO(8yp%qo%UN4%ThoR9*8(C$hQ~JV8NsS);Ek+>jHY*+4O9t;
P5vda!Ouz1QX6qHk_JpXOx=R@R{?54?Hq2163=!_U2D+mmfI%$BqjrY)2-9|xVo?y^EV=R1Ck*Kx{-;qo&&`!&gzi(5QqE-PZ3~j
3-gwjy9lDAu5ND=Q*-!w0QU(Yb)jeZJtMkJ8Puatc!&4_+X_}_`!V%0wRdzD$Jq3M7qHAQg{=mJ;C*VKFyELXJlJ%OOjB?(eB2%&
BJm{?28d?){kkWb$zsa5dIp%(OsarL`JmmpY!3E1`l!A*Ya{u=S>J%i2hu%sSWYoz#|<D1oiPf|qLKrjI|x0;7f(GTZLDf!YeEhj
=@G`xKeCMPT~>#Ez2Wpb1c3eZKK?let+ab<{$`;{tyiUcAqC`>)Wm!br3BH|fbNb~TQ46J+H7-75sCIL!dWZ(OYd&f7*s!Tn1eE?
U_mkx(?-*9Q713}5O*8eQ@5a6bZ~Ko+p=A%z=wCckI7`f`d@X8#_k6;8mgQH&GAe;3if#pzS4D=M`7T|<?52wqm9VHoaV;3bWUYl
0;=+5Cp2u2J~r9$<#5O6j~}=KJGeLlW6Mz+YtK=J@0<MpqAs_~tv(%@5z=E17LU`K!e-}5zBN3BlWYBSa4KM66tXk%xirh%L48JM
Prhx#lYr%FzJ%CPf8P5ez0crp=TC`Mx2Ztz<Tlp&YYx!
"""),
    ),
    (
        -4501894512726517910843510025826524841044956256746451878415793789489359279615739181412947,
        0,
        unpack("""
Qv>0=+x->eZJ7wI4b#^lL*l=f$FnRgBkUM5PwxFT@u2bc0Wjr$ZQunONe!tbjAbBz?p?4GCTISsAn!U^)UrP|wHr@N7&Y%NLlDss
hCruAQ~^tXKl&EXFHO^caQ1<PF|CnUYFC=t>DiU%x;UA-+8FQ#LwD=Ic4x!3)LkOPje5*d8{Szv%)#RUy>)b!-)ly~#_vYcs3Ee&
AS@u{1xx2_1XUKzyT+S+GH^cKLU2>!@uea{-G;O@Vi?mG_HqQN5-{h7lc;jfi7z_=`+W&4_I#Ds#tYHn2btGTA(Ue#enbDL;pW+?
``m?qL5Js&EQ|knIXhuiP?g@`M|=AFDts^Qf@9@WM5!ijc+X}poe4d}0QPmGpdU-a_2L^Z=~q7^NqYol2Z5StbOratUw43_x58Iu
vf3qVbm)~xTK`o0Mb_Mw<W@F0JCj#Hg?p~};2!MIaV{d{i|sK+IEEKu863NQV>|Ve!-MTJQQZ|1N=6@-#ysP9A;>p*W+YTy5J#pP
ZeCloK`hd^%)&+9kK~#q=~9HXJMR;sDSQo#FC|$4W_ORw&J7TX3a8bA<@V7)^Bnh4tUMF%;)l8SK!FaN&(2`&2yRx0Z)_3+(R#sd
wpZhcvKcE52Q$8Y?`PGL_^RU+bZ%gaRxqO`$L1Ghw&WS|C?4Q=S^?C``hBp{ybZtRFER(2SlabyGm0RhJf+sP3(8!6e~)~|--Clc
h5#n=h*m7;fZ7GV)l6{L35)*>JvX*M+f+U^^7nnWUI>;dcOG=7U!2rZH6rcv+L2sZsIJ?rkt?J_vh?nR>j4tshX|g2<2Qz%$XfBu
jvhmlA>JZP=jK&KE02}s95eArZ<p_J<F=f=DK*wcDfKDou;__QF)zhsdgR^NDASqZ^9Kw061tW$jm}&LRER^K6_L3}D+^%M*dh`!
m=IOy=>pUS1g?&;=Ophl54C$}=bj6vcNHJ#mdava1i)@@Ni{`bjEz`M8eD_PViSqZNxbOLwWtMxyPEZ3>(_fyLLX1yFWuE$8Za;g
6Djqe6I>@+?UEJC%dz-w=25eDD>FjOePZF0r;M1BF)>sSmlt+oAnqA!w>bJXyK(0^z=7I`paan1J)IDo25FnF_z-2ZA2QOrUiM;9
!Kc)I1*5+ek6sZS{<;0=sm!!-3`NY~aQKK28E;TX^Q`Prmnu|Div(ijSi^`dPIGz-NVo4<klM=ERyV%{bFv#w#=8TTJbZyAQ>HRU
o08#3XSNytd<suvwNB`j>=0BL**L;5Uml?UoA2uyl+~2abgx-%v|l*tn5KS>*)7_Vb?t>tLc*F-;O?dNcpnQQ$?S5353i?oaYsGn
-YW1lR~GH=qN;~S3eFhfv6T(WyL+WJA!}RUJATYNPd*OdIiv(AU?Jj;+7JQjRWs^Ef~`amtaRg~50NzZ^pmf49q+>!<_dvrO<4nA
gvB_3xTAX;Hw;$>2t-jfp=1P{@iW=Z1f>$pl97$G#W-GoCDnMae+c~CjMhRNT_ALrkIqnLiD5=@0SL<Tt1Gv?ZB)a{YSQL8!~At&
-dTo|ws!V&v_3bawHP%<%pEx%F6jx~!<Nyp3_mNo?#&sDixV10iT)kk)eJBVf4+qd0}K0~UO`X#ee<4845%=<jPq2aRF2YO0nNTV
_2j`XctjT`@Gh3Z7c6<N4ubxKt801I-;1g{Y-Kz91;p-}sB6O$bN{zff9XO@@K6d%*D{fxp*6zS<bR8PJn&lhu{oJz;LMpFB9(E<
mC~p?jdGEK-RTZdIs#)1%kY@on{B3r<m#qD&<{Ph(|Q=}Ch8$7_7^?!#0mz{q(v*$Mf=$^)k!BT=PzMbb1$}!hO^5*T@=I>6K8mk
cNQk0yOfEVZSNpecoKZocvH;r(~HVjb{OhjC&0u-;_+l0BAkXdac{PHaRc3_&ZbfO{uThwn|gFuE<bKHhHWO*p#*k$zCI-0^Ex+&
Jg?+nm%fE5un{qJEP?WqP@*bYGrk=jKqLjT>XndJT6Zm^$(0fy!#iU$jwULHm(a`jH|y4ABfWDHg3B(@=Ysc0poL8eHwfw!{xP0F
cO=S5njTxs)ZC_4F7{-0a0f_KsfBq+;)6N>Z@CA)_)q5NbigiWhg6|1w5WGwox=zLrTk2p(OGIUhI14kATJ<A;!J*nfWTmpy=Dwy
d!>=}ud2Mz??jBP*$PH-gDl`g!iUH%Ww=7Sg(<!YEl|6{J+Zk=Q%o36Joe9iBROrv23e%MCtnDjSMU(?t$!m)4X5zKafe5WKSXU@
R?ebJhf63lm6gEw`qDKj-cNXvX9nA~O_V5loDO&~Fh{W0@@L}>EuWX~a-H0eCrY@U-6zKjqO26k5=B;&R8ddg*v#;;i!o;x3mVfA
l``6{^`mlIjva0X@Z6(mkd8R_+-bD*6Pf2+{+dN&0=a@9nNtXc=w#k#Xa`HIngfe>EaD)CB<=|u2WmYOw_Ab$p=VJ8chzyA#)vkS
22@nl!38c%)(;rSZ4_>K9SudPZk+602Rn}L5O5<>Jn_ap5&t2ctx4{`xsiRNkbtR6&2VtxWj;}WLHXn5px=1^&1nK%>%7!iNWA3Y
!%_V9oqz;NbsDFJPPP1Z0?x8t&ySb+z=BF;#3GBO8aFo2bf?J*!%j^%bX`BVlyO|_a|AN9cz?Hpt;Wrr<eyk0_SQo6^ig0*!L`gZ
P$aZQc+1rZ#gi448>66Uce7n3=dQC_*@FZi4VLTP`sZ2?F49o!vKCqNfi|XZY>CqYvq|02f;4^Es^YB?&f`TRqgxqFA#loHcIXAC
ay_-VWYD2_z`Mx$zp^^C$gOm`=~OBx|2C7d3HP|s8c~UNBO3l(e`*+szRs|~MOdniK_N!P?Vr<_i>KyEOFASIP<mlrmt7mTYt&>(
GTA7s$48-vIgN&cQ22>oulfXa+TB(AKpo>M7;b)b<L1qauX$d^o_R$LdZ5~cYf5=h9Q!jK=YdG2;^PNWCz&7yYXY=lAm&-KLZ6q5
l1~Y-&qO=Ana>if+35Dxy1>gMBp-fxHCna|wphI%t+&QQ&6-1a`_}@ym)$|nq%gw}en`#o5|AL~AIC}W__!XU>pPOPINd<x5@Ph2
&ZN>dta7`#9bW0F0Kw^3YcalwMsSlSMUdoG!Kj^(zbk9NsiHpsFV?vZ@E3s1fs>YM>~m*LBC1&X*Vteu%tY+bu3?S3F-Q2)z~+{B
&_4Hqv9;$|3=J3uVM<TfDfvX6OEeiQtkUqtEhC(apf~mebOxON@?tD-Yy+#`1@RIPGsrI<&bM?9jBg@2?V%p=iGQt{9O8sJwpb4A
7j{G7e8=;&dPedtqJyM}?r5kGyfP-KI{gGq<HX{AwcfXf(q?9J5ThT>XSsLg|J=c*wi>g#xv+8U(Nh0205Kpal*BbE7;Fk=fH5{a
*hOC{!&@_-4#^rG;0<{nVzS7j#V2EP2~jCuZvRlyiO*x9hBMZ-f9h2Sk!?={x7c~pQLPcJ#%*Yq=;Z9%GVr^3+SUL30DJa28MLN%
$BkX00QfYYfdpQAwS*-`p#@=E$eV2fJnF<)`nyAfrGyYaV@9gF`xAv1xhGDhs*pAd$^K6UV3ex-JaCJxy~hqrRYF}H7b9%Y=!41D
iP}eeJUNAd3EyLS`MkrD_bfDAkIzP^a`lE=LIEqZ&Fd*m*-wt7&W-g%<X2?f98F2*Z32=A%!gd~16iKem?y9tO=|qbT|%iT2Sel0
^8&|Dr}hC{*@7-+?WP7Wii5RX*}}L6Gf~5(R=@miWFm<cHdZceg){?LM(Y~On4Av0HYHLLkC<B-m^3ExKIwW*#K+k!<+Xl?CLI$r
$d7FnJP8sp^>G1`7+;+mmM;#<>Ri~(eFO4`o<zWFG9VY?w%<2S0a538Q^>SrXGi!S^s8*)GzdV`53?7t5vMdtBy6D=E02jXxEoiF
%rJT0kj^|7K$(t*xEPc9Q0<JVL1LLjC_ue->Qv?TZ5uV5i}veVPCP?~ma*@PD_`Gz#6k1F8`0h;y=a2kH|OVtOZVfl!Pkt|1mG*_
ZgzpyfTt2uEM+KJP+L#Av}B`Ehkz1XUAaL12>DOBz__CG3msKQZ9Q<+meV8fhX}`^)58VavBFrzeR=
"""),
        unpack("""

"""),
    ),
    (
        -3758453246451025656253209409518293918825273701173024774012391342781094917274954676781363,
        0,
        unpack("""
RTl?MitDK)vQdAnk}}d$ih$YfbR)a$XEJp$ILK%XG$sa`Ua(csLq)$||9TzSDZ(K>KD6&|Qc!V~2u&^cmJNTqJHIqy-tCGXv{}6X
@0QBZ8a!47HaH$NrQ>kcj3{ZAp(#l^esw>u7gOszty&&XZ_^0`m7KZPhP$&j^<T#(rVwcKcjM_M0+4?Ay0`i?Up=z%8ym8^a4chI
O3<!|8+Cr@w2@f!B3FihK>3kvX}z<bAQO|Y9f1Jd!5o_><4w}57WHSz-Ez-fm-ZQ>rw$fEu=Y!r$FVa4p0*2)yN{*u64-PH{G*ce
5c+M0HL-m2%;nBsFwY9ElnUQ5Wmy5x5Qzs~8pvvr{QBwiSJ+Ky;?ls0gId3~xrg+`tOc_LG`R%3JOgt~rea_18IuoZj~@hb^+Z+$
L=uRGtbi11&pSVG8r8xq&%dePU!b!W8eT|-%L@Zq0aTTum`K3Vk&&-Vp)%vAe4?&TX*aS?d=tgsjH05OCwX`sy(Tb@Av@4PJi>WG
^IUU9^t@aeKMa0nzg_mP#3nugTxfuQZWge+tCC9s3M8i?qwlp0HC<Z>Tt5lFNKOJk$bHZ&oRsCxBo_GQWl+lEv-VAq`{L}SL8dgv
f}#06pwF`eWLQR8f$MUBst*B?8bN(BJ3@7;INH3eUX<Y!BP<C60DO4}Vl%$<ujyl?XbfBl@EL1*mC@fsUux*#{UX}c^+52us*0Ta
Pgq-ciyF7H!7J=21E$ir7Cqorlra?-oELN)=3>4m@X4H#2|7gw;J}!}Xx?ADQ<xz99v`XxCRt@^K{iGo-_lxL16Wa|B6f(RQN-U>
hN52Vw=!c!M+knsmYw3sa$ClU3~5&1>r4he0>~Uexs02x3G&Mi`POXugdMOqP%X6k(BJe)k%=Q~Q)~6LUJ?`0PGZVa`M?2~wa2;C
AYLnp|6*oF{X)WiJ0CjMxl)J;6zvbH;f1%#n_By_jh+wUOZzxgD$T4sm5_rdY)+W%*l%01*emW$R%_0#^t5V$JC!5ZdE#OD@leq+
j6=tcP0cV(_jf6Y@C0F@UzVv!c(a*&vPm`|FI%tg?cN}sevKv3`lTe-H(fa3Of@y{cpxxdMH*cREA^8J1MU58j$BmlwBhL<2($-4
bF2nGwV_=U(&>7<c0g`lb{MoQd&gk=z%`<S7>OuhU~?$+pjy3h_gOob_%wnY3P-_rRi@wFyNbK?GgzlwoU$vqD!S|$4gvd_0@rbZ
g&Am$`m$ld067gk7rTuPXYhje{F0yCUvnRw`<1&0vgL?zVJt_}0f<S>g5YyLVqu~8`~C-BMuN<vsKW88{N&>dug^y?_8P?wnj-eT
1(#w5n1-}ibIFvlI{PWb|3Jru{2*shj-xh|@`&GS)Nm?MeHz8k<$6;FkjSBO|FD}5NrXAgZUs}70n4DqI)s>F&#_zkN1HtQy<RtT
Q0qi2^6ozj(88qQlP4#!v%{u~VunR5P_Jy@9s*RN(W@FPm^OE~XVBx+Vd$4-C&#LVm~V`40C+|3E$;5n+Q(@Csp=5%@n9_o7g%e-
8mvpMay?`LyUDlO$Q5wm9_663hF7o@GF@+N2x7X}UjXM>j{ccHgEAz`a~@71saGnY_Q?|BgRdZPBTcmIMo;H^iawT?4AoI<{9m)Y
>btL*es{H+4WyKDxWCo$#B~cOXx<BL)5auZGV>l83{-@Cxq!J{-w~3+2Ml2YZi9SQGKdv-J4U2YiqZ%EVA}X>zIdFYtoF7NyzN<I
h0YGH_*ca~(@&$}|LRj=p3s=*tnW;Ke+RoFHNI_1e%aFu@~1G?9Ecx()&<$eWhDesv-aUrvNF*U4^1{^+YNo+2INMGjnQ6k0uM*H
0FXbs)XUDFtQ2V=R;dXG9K1YU`3?0nfOn><(!s;t)hd~WE}d%3fTF9ZRN<o|Mn=*v4afeuTa$=+@71lr>DMTs5ld#3$zol)Of<Y?
g-|r&6((OeW6B&KeZUohG|Hq5FsEr65bxX_><ep@aLqjzFXTC?s7=jMC3`yy5W9&;-6hQf<|o@)({xrMl2jM{lL)vCiqOrHSZbC-
T$+@6#dGp{Qk@3jbZ6SmuDGI>S(E}<i5b=<?Wie^-DYrIEv{i#hsW+|!hDWnA<vZ5fycTci2S3Ie20>fDaO9JsPVZ8w*jZI$qVs3
3{XZW=Oi}oluj)Y2r~u!L)IODI~TeV_c7rr={(XD879*P$7p1k0PWGFVEtva2o41YtlpnqvTSA@VL&@%0A~hrwirHc{jD8|7xN-J
%`&-yrQwK9POk&Te?|vuE`7B37;d%BWEzRNyNF}&<g?CB)&tQb8Yrw-w&q6{CF^ObAG(E%OQCRMHMD6DEBPUwF|PO?gciv8O{CqF
-f@FS8&egAd(1~?E$xG2A`o9w&5_ua*_hDX?Sc~48@skco5+a<o|=h@uRhQIwCusBcPK$6yya<EzFXJw-~FLE1j2hUcG5XJLc(uB
l{6I6JJ41dY9A6>nyl9_4%%vB2gdiM@sMBw#747$50=Yqv$6zxobtWBCidvXp~vbBwD!$?pYt~nFgVP$qkXfm6Dfe2?%t!c?b-S*
xzKLcnVFAr3oZ#E9XjZ+M9&rIA&oU1R~n+aN7i=bYKWO@3c%jJ4Z{dRgBFE1LH#U=Z-iYu)fLulESq@<@B#K4p(kv@1?aMM0tp<C
HqveRNvF9+ISZRe7jx&mYAA#Zy9Ri0)=jT}-elACT2tbpk<nv+zz~RNXNNpMn`Xu8QDgAJ<>&O#IPMN?0wnT}xXU=89Z6LjbJ=!7
zLuq-@cESRY$>1Qb|-Tp*}hCOeUt(+@p$DDGTHE$j1d&47+#a{6|G(|Q1OUjU3zE?2%SUE=hp`k9vajk-8^@Qq(5a-h_jeT?T;6k
0`1Xso~-s6`Na5>Y;_HjPvD;iDRpv8DWx>^;gSV?B{Ve5KACXavjY^`tJYF<KE|6b-G~{V*P|AyT>`24?IE^@!Ci=b?3VaDx$ohk
i<v`zl)Uh>sHkO6DZjJmcjQoeG8l>>yu)KWAZF=dJ_O{K3DJ^hW^D~3&_5WJbL9OrZu!Whd}{G|ZlWww>heMw=x>-H?B+TfUe6r>
Zvt?!8bUzApVEpnY3~}GOq(-zFFw6^4=j(`B6CV3O1-eHk*k5y{-?Isy>Ys8P_u4m?MjJvz=iG<@neAUMo}ddKDqsE`}pqNXCB^e
dO+v?OTY=8CC)c;T!WzmT(No=b>-vTauj9zS)-vhyE1^C*T?OH(a}+Xl^XHp>-XcJj(M49WM}GBvu?CLNEE4#-#?O|@$oRfi;|^L
`OfD&ZrzluQZ<S`2G2At`a5$N*lrReaX-!kYyW~N-hXPzQt3k$viwpcmp7)Qj3Ep26VWZuV5OJa^b=Rs@oMNGPq=ue*EROLp<=f)
cfE{hfkGAHQ;PN9o4GaMWR1%cWaALdNp&Aq{Y(e~@WST&&_h^wq<pE@c?(?Ug@iKzZZ_R27$3WYNoLRVjZJJJ6Pxi6(AwOc?Sz2T
n9Xfj#M#_SqYr4HDcwCT)&G~pc>fDgU^^i{4&~*AY8L;7Hx$^Jm5s_zAo)w0B}A5H?S4ONdMslCY_>{~<16HKFKNSU6n-JA&Fcio
E@vfg3mG#zuyY@V0wGUOa!T0PoR+Jl4VjrM#aj_IKBXg1EKkTFb5o_+9b(L8u+L?kINBz~6-<!a9Gl~2qmzv=(*-AUcN8sm0wLB)
f{Pa23GP1_MyD_B9w&t0A#PYXed$H&wCyqy2rNm(nQY~64BX$OKNbm0yJ#iZiPhwoX3%TWJ_1Ga|Kus=5yyZ4DKt2fA53Ds*#{uS
?Nn?|cZ0ciQeZCRTZ=uSY&tVeo3)KS*iy$}OJ_1PdRBVel~zE<;J~Dsd<2#w6w$;R4_i=;h{RGarezfXI1U|eZT3!%Y8mjjCl-cc
ByjX_RZ>^=c^}9nXC?0AYvL_g3{N8Zx5^B6D4r05C3w4N6@df~qIk=JiBYzekp?Xns&2#j^S6@2kfYYT2pp8B@i?2Y|FhA)-CPSI
V8IW4-+2zczr3&$BhIV5QL!CwhQkue5hsr2H=DH?v~4Hy@)n$wr#>K#z9d=wrk2-eJk$H*^FG=HY*5C1n?pIIyqQcgAzAU#4-ca1
N2BCxC{j8?zAfEk`+UA@04oDMT{ma-&MUjFM+kSTb?d#qy2YXU{#V<zReZy3`#ts
"""),
        unpack("""

"""),
    ),
]

if __name__ == "__main__":
    main()
