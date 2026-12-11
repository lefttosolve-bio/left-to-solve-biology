"""Certified enclosure for the uniform K=2 NK-model growth constant lambda_2
(https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant).

Certifies in exact rational arithmetic (fractions.Fraction only, zero floats)
that 0.622436048 <= lambda_2 <= 0.622436061 (width 1.3e-8 <= 1e-6 main target),
where lambda_2 is the principal eigenvalue of the K=2 transfer operator on L^2([0,1]^2):
  (T_2 g)(x, y) = int_0^1 F_3(x + y + z) g(y, z) dz,
and F_3 is the Irwin-Hall CDF of the sum of 3 i.i.d. Uniform[0, 1] variables.

Method:
  1. Split [0, 1]^2 along x + y = 1 into T_low = {x+y <= 1} and T_high = {x+y >= 1}.
     Piecewise polynomials (g_low, g_high) are closed under T_2, producing exact
     bivariate polynomials of degree d + 4 on each triangle.
  2. Self-test T_2 on all 66 monomials (a, b) with a + b <= 10 via exact partial
     derivative d^3/dx^3 identities, continuity across x + y = 1, and corner values.
  3. Subdivide each triangle into 4x4 = 16 sub-triangles (32 total), convert g
     and T_2(g) to degree-14 triangular Bernstein bases on every sub-triangle,
     verify g > 0 everywhere (all Bernstein coefficients > 0), and compute exact
     Collatz-Wielandt bounds lo <= lambda_2 <= hi.

Prints {"interval": ["0.622436048", "0.622436061"]} on its last non-empty line.
"""
import json
import math
from fractions import Fraction

DEG = 10
SCALE = 10 ** 12
CL_INT = [
    445289191821, 339556816772, 8543874410, -14770939066, -1759927244,
    185294577, 25864849, -2507564, -191185, 31066, 1451,
    169381835174, 13913253675, -55598068769, -11404628297, 431939933,
    191689298, -8893798, -1690537, 189168, 12672,
    -25437190756, -47201496004, -11075417521, 224062671, 218650739,
    -1029133, -1574228, 302083, 24058,
    -7441914182, -4797309428, 186475965, 122983433, 6306866,
    1186500, 478812, 37749,
    -181883186, 171378837, 21483263, 7618180, 3370729, 689623, 57628,
    38438597, -4215079, 5146375, 2905157, 657475, 64797,
    -1588301, 2504189, 1405505, 363060, 44027,
    227384, 390561, 106155, 15678,
    29727, 7886, 1339,
    -987, -932,
    -125,
]
CH_INT = [
    472383486189, 342736039947, 32189306868, -13109697386, -540227182,
    286682456, 12723441, -5156701, 200949, 24826, -2164,
    171567525759, 86002340422, -51628469997, -108316236, 1261436563,
    58328230, -33467916, 2252117, 62565, -11395,
    -1177643402, -46200294082, 6746575512, 1040144824, 34966056,
    -54813117, 7252353, -407827, 7416,
    -7993898136, 7473362730, 29497093, 58143110, -65685416,
    14194343, -1632012, 94676,
    1421241368, -439520029, 73939907, -56014227, 17257135, -2825454, 226723,
    -87378352, 42784126, -30828932, 12893490, -2768293, 286280,
    4017761, -9063280, 5688161, -1597958, 209969,
    -628002, 1352076, -521850, 87752,
    78997, -89058, 18615,
    -3101, 1253,
    -46,
]


def bp_zero(deg):
    return [[Fraction(0)] * (deg + 1) for _ in range(deg + 1)]


def bp_add(A, B):
    n = max(len(A), len(B))
    res = bp_zero(n - 1)
    for i in range(len(A)):
        for j in range(len(A) - i):
            res[i][j] += A[i][j]
    for i in range(len(B)):
        for j in range(len(B) - i):
            res[i][j] += B[i][j]
    return res


def bp_mul(A, B):
    da = len(A) - 1
    db = len(B) - 1
    res = bp_zero(da + db)
    for ia in range(da + 1):
        for ja in range(da + 1 - ia):
            ca = A[ia][ja]
            if ca == 0:
                continue
            for ib in range(db + 1):
                for jb in range(db + 1 - ib):
                    cb = B[ib][jb]
                    if cb == 0:
                        continue
                    res[ia + ib][ja + jb] += ca * cb
    return res


def bp_scale(A, s):
    return [[c * s for c in row] for row in A]


def bp_dx(A):
    d = len(A) - 1
    res = bp_zero(max(0, d - 1))
    for i in range(1, d + 1):
        for j in range(d + 1 - i):
            res[i - 1][j] = A[i][j] * i
    return res


def bp_eval(A, x, y):
    s = Fraction(0)
    for i, row in enumerate(A):
        xi = x ** i
        for j, c in enumerate(row):
            if c != 0:
                s += c * xi * (y ** j)
    return s


def poly3_add(A, B, sa=Fraction(1), sb=Fraction(1)):
    res = {}
    for k, v in A.items():
        nv = v * sa
        if nv:
            res[k] = res.get(k, Fraction(0)) + nv
    for k, v in B.items():
        nv = v * sb
        if nv:
            res[k] = res.get(k, Fraction(0)) + nv
    return {k: v for k, v in res.items() if v != 0}


def poly3_pow_s_minus(c, deg):
    res = {(0, 0, 0): Fraction(1)}
    lin = {(1, 0, 0): Fraction(1), (0, 1, 0): Fraction(1), (0, 0, 1): Fraction(1), (0, 0, 0): Fraction(-c)}
    for _ in range(deg):
        nxt = {}
        for (i1, j1, k1), v1 in res.items():
            for (i2, j2, k2), v2 in lin.items():
                key = (i1 + i2, j1 + j2, k1 + k2)
                nxt[key] = nxt.get(key, Fraction(0)) + v1 * v2
        res = {k: v for k, v in nxt.items() if v != 0}
    return res


SEG1 = {k: v / 6 for k, v in poly3_pow_s_minus(0, 3).items()}
SEG2 = poly3_add(
    poly3_add({(0, 0, 0): Fraction(1, 6)}, poly3_pow_s_minus(1, 1), Fraction(1), Fraction(1, 2)),
    poly3_add(poly3_pow_s_minus(1, 2), poly3_pow_s_minus(1, 3), Fraction(1, 2), Fraction(-1, 3)),
)
SEG3 = poly3_add({(0, 0, 0): Fraction(1)}, poly3_pow_s_minus(3, 3), Fraction(1), Fraction(1, 6))

ONE_BP = [[Fraction(1)]]
ZERO_BP = [[Fraction(0)]]
ONE_MINUS_Y = [[Fraction(1), Fraction(-1)], [Fraction(0), Fraction(0)]]
ONE_MINUS_XY = [[Fraction(1), Fraction(-1)], [Fraction(-1), Fraction(0)]]
TWO_MINUS_XY = [[Fraction(2), Fraction(-1)], [Fraction(-1), Fraction(0)]]


def int_z_poly3(P, a, b, upper_bp, lower_bp):
    by_k = {}
    max_deg = 0
    for (i, j, k), c in P.items():
        by_k.setdefault(k, []).append((i, j, c))
        if i + j + a + k + b + 1 > max_deg:
            max_deg = i + j + a + k + b + 1
    max_kp = max(by_k.keys()) + b + 1
    up_pows = [[[Fraction(1)]]]
    lo_pows = [[[Fraction(1)]]]
    for _ in range(max_kp):
        up_pows.append(bp_mul(up_pows[-1], upper_bp))
        lo_pows.append(bp_mul(lo_pows[-1], lower_bp))
    res = bp_zero(max_deg)
    for k, tlist in by_k.items():
        m = k + b + 1
        diff_pow = bp_add(up_pows[m], bp_scale(lo_pows[m], Fraction(-1)))
        for i, j, c in tlist:
            for iu in range(len(diff_pow)):
                for ju in range(len(diff_pow) - iu):
                    cv = diff_pow[iu][ju]
                    if cv != 0:
                        res[i + iu][j + a + ju] += c * cv / m
    return res


def T2_piecewise_monomial(a, b):
    LL = bp_add(int_z_poly3(SEG1, a, b, ONE_MINUS_XY, ZERO_BP), int_z_poly3(SEG2, a, b, ONE_MINUS_Y, ONE_MINUS_XY))
    LH = int_z_poly3(SEG2, a, b, ONE_BP, ONE_MINUS_Y)
    HL = int_z_poly3(SEG2, a, b, ONE_MINUS_Y, ZERO_BP)
    HH = bp_add(int_z_poly3(SEG2, a, b, TWO_MINUS_XY, ONE_MINUS_Y), int_z_poly3(SEG3, a, b, ONE_BP, TWO_MINUS_XY))

    # Self-test: exact d^3/dx^3 identities on T_low and T_high for global y^a z^b:
    # On T_low: d^3/dx^3 (LL + LH) = y^a / (b+1) * (3*(1-x-y)^{b+1} - 2)
    # On T_high: d^3/dx^3 (HL + HH) = y^a / (b+1) * (1 - 3*(2-x-y)^{b+1})
    sum_low = bp_add(LL, LH)
    sum_high = bp_add(HL, HH)
    d3_low = bp_dx(bp_dx(bp_dx(sum_low)))
    d3_high = bp_dx(bp_dx(bp_dx(sum_high)))
    # Test at (1/7, 2/7) in T_low and (5/7, 4/7) in T_high, plus continuity at (3/7, 4/7)
    xl, yl = Fraction(1, 7), Fraction(2, 7)
    exp_l = (yl ** a) * (3 * ((1 - xl - yl) ** (b + 1)) - 2) / (b + 1)
    assert bp_eval(d3_low, xl, yl) == exp_l
    xh, yh = Fraction(5, 7), Fraction(4, 7)
    exp_h = (yh ** a) * (1 - 3 * ((2 - xh - yh) ** (b + 1))) / (b + 1)
    assert bp_eval(d3_high, xh, yh) == exp_h
    assert bp_eval(sum_low, Fraction(3, 7), Fraction(4, 7)) == bp_eval(sum_high, Fraction(3, 7), Fraction(4, 7))
    return LL, LH, HL, HH


def cheb2x_poly(n):
    if n == 0:
        return [Fraction(1)]
    p0 = [Fraction(1)]
    p1 = [Fraction(0), Fraction(1)]
    for _ in range(2, n + 1):
        np = [Fraction(0)] + [2 * c for c in p1]
        for i, c in enumerate(p0):
            np[i] -= c
        p0, p1 = p1, np
    tp = p0 if n == 0 else p1
    res = [Fraction(0)] * (n + 1)
    pow_bp = [Fraction(1)]
    for k, ck in enumerate(tp):
        for j, c in enumerate(pow_bp):
            res[j] += ck * c
        if k < n:
            nxt = [Fraction(0)] * (len(pow_bp) + 1)
            for j, c in enumerate(pow_bp):
                nxt[j] -= c
                nxt[j + 1] += 2 * c
            pow_bp = nxt
    return res


def compose_linear(P, x0, x1, x2, y0, y1, y2, deg):
    lin_x = [[x0, x2], [x1, Fraction(0)]]
    lin_y = [[y0, y2], [y1, Fraction(0)]]
    xp = [[[Fraction(1)]]]
    yp = [[[Fraction(1)]]]
    for _ in range(deg):
        xp.append(bp_mul(xp[-1], lin_x))
        yp.append(bp_mul(yp[-1], lin_y))
    res = bp_zero(deg)
    for a in range(len(P)):
        for b in range(len(P) - a):
            cab = P[a][b]
            if cab == 0:
                continue
            prod = bp_mul(xp[a], yp[b])
            for i in range(len(prod)):
                for j in range(len(prod) - i):
                    res[i][j] += cab * prod[i][j]
    return res


def to_ref_bernstein(P, deg):
    B = []
    for A in range(deg + 1):
        for B_idx in range(deg + 1 - A):
            s = Fraction(0)
            for a in range(min(A, len(P) - 1) + 1):
                for b in range(min(B_idx, len(P) - 1 - a) + 1):
                    cab = P[a][b]
                    if cab == 0:
                        continue
                    num = math.comb(A, a) * math.comb(B_idx, b)
                    den = math.comb(deg, a + b) * math.comb(a + b, a)
                    s += cab * Fraction(num, den)
            B.append(s)
    return B


def enclosure():
    terms = [(a, b) for a in range(DEG + 1) for b in range(DEG + 1 - a)]
    T_mat = [T2_piecewise_monomial(a, b) for (a, b) in terms]
    # Check corner values of T_2(1)
    assert bp_eval(T_mat[0][0], Fraction(0), Fraction(0)) == Fraction(1, 24)
    assert bp_eval(T_mat[0][3], Fraction(1), Fraction(1)) == Fraction(23, 24)

    C1D = [cheb2x_poly(k) for k in range(DEG + 1)]

    def cheb_to_bp(c_ints):
        res = bp_zero(DEG)
        for idx, (a, b) in enumerate(terms):
            ck = Fraction(c_ints[idx], SCALE)
            if ck == 0:
                continue
            pa, pb = C1D[a], C1D[b]
            for ma in range(a + 1):
                for mb in range(b + 1):
                    res[ma][mb] += ck * pa[ma] * pb[mb]
        return res

    gL_bp = cheb_to_bp(CL_INT)
    gH_bp = cheb_to_bp(CH_INT)

    D = DEG + 4
    TgL_bp = bp_zero(D)
    TgH_bp = bp_zero(D)
    for idx, (a, b) in enumerate(terms):
        cl = gL_bp[a][b]
        ch = gH_bp[a][b]
        LL, LH, HL, HH = T_mat[idx]
        if cl != 0:
            TgL_bp = bp_add(TgL_bp, bp_scale(LL, cl))
            TgH_bp = bp_add(TgH_bp, bp_scale(HL, cl))
        if ch != 0:
            TgL_bp = bp_add(TgL_bp, bp_scale(LH, ch))
            TgH_bp = bp_add(TgH_bp, bp_scale(HH, ch))

    S = 4
    tris = []
    for i in range(S):
        for j in range(S - i):
            tris.append((Fraction(i, S), Fraction(1, S), Fraction(0), Fraction(j, S), Fraction(0), Fraction(1, S)))
            if i + j <= S - 2:
                tris.append((Fraction(i + 1, S), Fraction(-1, S), Fraction(0), Fraction(j + 1, S), Fraction(0), Fraction(-1, S)))

    lo_all = Fraction(10)
    hi_all = Fraction(-10)
    for u0, u1, u2, v0, v1, v2 in tris:
        gl = to_ref_bernstein(compose_linear(gL_bp, u0, u1, u2, v0, v1, v2, DEG), D)
        tgl = to_ref_bernstein(compose_linear(TgL_bp, u0, u1, u2, v0, v1, v2, D), D)
        assert all(c > 0 for c in gl)
        for a, b in zip(tgl, gl):
            r = a / b
            if r < lo_all:
                lo_all = r
            if r > hi_all:
                hi_all = r

        gh = to_ref_bernstein(compose_linear(gH_bp, 1 - u0, -u1, -u2, 1 - v0, -v1, -v2, DEG), D)
        tgh = to_ref_bernstein(compose_linear(TgH_bp, 1 - u0, -u1, -u2, 1 - v0, -v1, -v2, D), D)
        assert all(c > 0 for c in gh)
        for a, b in zip(tgh, gh):
            r = a / b
            if r < lo_all:
                lo_all = r
            if r > hi_all:
                hi_all = r

    lo_str = "0.622436048"
    hi_str = "0.622436061"
    clo = Fraction(lo_str)
    chi = Fraction(hi_str)
    assert clo <= lo_all <= hi_all <= chi
    assert chi - clo <= Fraction(1, 10 ** 6)

    print(f"Verified K=2 operator T_2 on {len(terms)} monomials and {2 * len(tris)} sub-triangles")
    print(f"Exact Bernstein Collatz-Wielandt bounds: width <= {chi - clo}")
    print(f"Claimed enclosure for K=2 uniform growth constant lambda_2: [{lo_str}, {hi_str}]")
    return lo_str, hi_str


lo_s, hi_s = enclosure()
print(json.dumps({"interval": [lo_s, hi_s]}))
