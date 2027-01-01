"""Verify the adjacent uniform K=2 growth constant using rational polynomials."""
from math import comb, factorial, lcm
from fractions import Fraction
import json
from decimal import Decimal as D, localcontext


def check(ok):
    if not ok:
        raise ArithmeticError("certificate rejected")


def shifted(v):
    """Ascending coefficients of v(t-1), via Horner addition."""
    v = list(v)
    n = len(v)-1
    for k in range(n-1, -1, -1):
        for j in range(k, n):
            v[j] -= v[j+1]
    return v


def falling(j):
    return (j+1)*(j+2)*(j+3)*(j+4)


def trial(seed, a, scale, side):
    """Construct a rational polynomial. Row m collects degree m by Y exponent."""
    d = len(seed[0])-1
    check([len(r) for r in seed] == [d+1-i for i in range(4)])
    h = [[0]*(m+1) for m in range(d+1)]
    for i, row in enumerate(seed):
        for j, coef in enumerate(row):
            h[i+j][j] = coef
    for m in range(d-3):
        for j, coef in enumerate(shifted(h[m])):
            p = 27*a*falling(j)
            sign = -1 if j % 2 == side else 1
            h[m+4][m-j] = (sign*scale*coef+p//2)//p
    return h


def compute_half(h, side, L):
    """Compute all high rows and the low-order integration data."""
    d = len(h)-1
    out = [[0]*(m+1) for m in range(d+5)]
    # Z^k integrated from -1 to -Y, W^k from W=0 to W=1
    zk = [[0]*(d+5) for _ in range(4)]
    add = [[0]*(d+5) for _ in range(4)]
    fac = [0]+[L//(486*t) for t in range(1, d+5)]
    for m, row in enumerate(h):
        other = shifted(row)
        for j, (b, v) in enumerate(zip(row, other)):
            i = m-j
            for k in range(4):
                t = j+k+1
                part = b*fac[t]
                if t % 2:
                    part = -part
                zk[k][m+k+1] += part
                zk[k][i] -= part
                add[k][i] += v*fac[t]
            sign = -1 if j % 2 == side else 1
            out[m+4][m-j] = sign*v*(L//(27*falling(j)))
    # W=Y+Z. The first integral from -1 to -Y is oriented and may run backwards.
    # The whole segment runs from -1 to 1-Y.
    first = [[0]*(d+5) for _ in range(4)]
    for k in range(4):
        for r in range(k+1):
            for j in range(d+r+2):
                first[k][j+k-r] += comb(k, r)*zk[r][j]
    whole = [[u+v for u, v in zip(p, q)] for p, q in zip(first, add)]
    # Complement in the opposite orientation. W becomes 2-W', Y becomes 1-Y'.
    comp = []
    for k in range(4):
        v = [sum(comb(k, r)*2**(k-r)*(-1)**r*whole[r][j] for r in range(k+1))
             for j in range(d+5)]
        comp.append(shifted([(-1)**j*t for j, t in enumerate(v)]))
    return out, first, whole, comp


def transfer(pair):
    """Exact T times the common integer factor L."""
    d = len(pair[0])-1
    L = 486*lcm(*(falling(j) for j in range(d+1)))
    check(all(L % (486*t) == 0 for t in range(1, d+5)))
    check(all(L % (27*falling(j)) == 0 for j in range(d+1)))
    pieces = [compute_half(h, s, L) for s, h in enumerate(pair)]
    result = []
    for s, (out, first, whole, _) in enumerate(pieces):
        comp = pieces[1-s][3]
        mid = (27, 27, 9, -2) if s == 0 else (135, -27, -9, 2)
        for i in range(4):
            for j in range(d+5-i):
                out[i+j][j] = sum(mid[k]*comb(k, i)*(whole[k-i][j]+comp[k-i][j])
                                  for k in range(i, 4))
                out[i+j][j] += (-1)**s*3*comb(3, i)*first[3-i][j]
        result.append(out)
    return result, L


def residual(pair, a, scale):
    image, L = transfer(pair)
    for h, t in zip(pair, image):
        for m, row in enumerate(t):
            for j, z in enumerate(row):
                row[j] = scale*z
                if m < len(h):
                    row[j] -= a*L*h[m][j]
    return image, L*scale**2

# Heuristic search only.


def aux(h, top, d):
    n = len(h)-1
    target = min(n+4, d)
    out = [[0]*(m+1) for m in range(target+1)]
    z = [[0]*(n+5) for _ in range(4)]
    rem = [[0]*(n+5) for _ in range(4)]
    for m, row in enumerate(h):
        v = shifted(row)
        for j, (coef, t) in enumerate(zip(row, v)):
            i = m-j
            if not (coef or t):
                continue
            for k in range(4):
                r = j+k+1
                p = coef//r
                if r % 2:
                    p = -p
                z[k][m+k+1] += p
                z[k][i] -= p
                rem[k][i] += t//r
            if m+4 <= target:
                out[m+4][i] = ((-8 if j % 2 == top else 8)*t)//(135*falling(j))
    first = [[0]*(n+5) for _ in range(4)]
    for k in range(4):
        for r in range(k+1):
            for j in range(n+r+2):
                first[k][j+k-r] += comb(k, r)*z[r][j]
    allw = [[u+v for u, v in zip(p, q)] for p, q in zip(first, rem)]
    comp = []
    for k in range(4):
        v = [sum(comb(k, r)*2**(k-r)*(-1)**r*allw[r][j] for r in range(k+1))
             for j in range(n+5)]
        comp.append(shifted([(-1)**j*t for j, t in enumerate(v)]))
    return out, first, allw, comp


def advance(h, d):
    pieces = [aux(g, s, d) for s, g in enumerate(h)]
    result = []
    for s, (out, first, whole, _) in enumerate(pieces):
        comp = pieces[1-s][3]
        mid = (27, 27, 9, -2) if s == 0 else (135, -27, -9, 2)
        for i in range(4):
            for j in range(len(out)-i):
                val = sum(mid[k]*comb(k, i)*(whole[k-i][j]+comp[k-i][j])
                          for k in range(i, 4))
                val += (-1)**s*3*comb(3, i)*first[3-i][j]
                out[i+j][j] = (4*val)//1215
        result.append(out)
    return result


def solve(a):
    n = len(a)
    for i in range(n):
        k = max(range(i, n), key=lambda j: abs(a[j][i]))
        a[i], a[k] = a[k], a[i]
        row = a[i]
        piv = row[i]
        row[i:] = [u/piv for u in row[i:]]
        for r in a[i+1:]:
            c = r[i]
            r[i:] = [u-c*v for u, v in zip(r[i:], row[i:])]
    x = [D(0)]*n
    for i in reversed(range(n)):
        x[i] = a[i][-1]-sum(a[i][j]*x[j] for j in range(i+1, n))
    return x


def search(d, n, order, prec, ndig, offset):
    """Heuristic Krylov filter. The checker has no assumptions about its accuracy."""
    scale = 10**prec
    h = [[[scale]], [[scale]]]
    mu = []
    bank = []
    for j in range(n+1):
        if j:
            h = advance(h, d)
        if j >= n-2*order:
            mu.append(D(h[0][0][0]))
        if n-2*order+offset <= j < n-order+offset:
            bank.append([[g[i+k][k] for k in range(d+1-i)]
                         for g in h for i in range(4)])
    s = order
    with localcontext() as ctx:
        ctx.prec = prec
        m = [mu[i:i+s]+[-mu[i+s]] for i in range(s)]
        p = solve(m)+[D(1)]
        t = D(1)
        for _ in range(18):
            q = p[:]
            for j in reversed(range(s)):
                q[j] += q[j+1]*t
            v = D(0)
            for j in reversed(range(1, s+1)):
                v = t*v+q[j]
            t -= q[0]/v
        out = 10**ndig
        a = int((t*5*out/8).to_integral_value())
        W = [int((v*scale).to_integral_value()) for v in q[1:]]

    def rowfilter(i, k):
        return sum(w*g[i][k] for w, g in zip(W, bank))
    den = rowfilter(0, 0)
    seed = [[(out*rowfilter(i, k)+den//2)//den for k in range(d+1-i % 4)] for i in range(8)]
    return a, out, seed

# Exact integral and Bernstein transforms.


def rowshift(p):
    a = [[0]*(m+1) for m in range(len(p))]
    for i in range(len(p)):
        v = shifted([p[i+j][j] for j in range(len(p)-i)])
        for j, b in enumerate(v):
            a[i+j][i] = b
    return a


def std(p):
    return [[v*3**m for v in row] for m, row in enumerate(rowshift(rowshift(p)))]


def bintrans(v):
    for k in range(1, len(v)):
        for j in range(len(v)-1, k-1, -1):
            v[j] += v[j-1]
    return v


def btrans(p):
    out = [[0]*(m+1) for m in range(len(p))]
    for i in range(len(p)):
        row = bintrans([p[i+j][j] for j in range(len(p)-i)])
        for j, x in enumerate(row):
            out[i+j][i] = x
    return out


def duffy(poly, swap=False):
    return [shifted(row[::-1] if swap else row)[::-1] for row in poly]


def pair_integrals(h, e, scale, den):
    d = len(e[0])-1
    L = lcm(*range(1, 2*d+3))
    ratios = [0]+[L//j for j in range(1, 2*d+3)]
    H = norm = B = C = 0
    for g, r in zip(h, e):
        z = g
        J = duffy(z, True)
        v = duffy(z)
        y = duffy(r)
        mid = [[sum(t*ratios[k+i+1] for i, t in enumerate(row)) for k in range(d+1)] for row in J]
        table = [[sum(row[j]*ratios[m+i+2] for i, row in enumerate(mid))
                  for j in range(m+1)] for m in range(d+1)]
        H += table[0][0]

        def dot(p):
            return sum(t*table[m][j] for m, row in enumerate(p) for j, t in enumerate(row))
        norm += dot(J)
        B += dot(v)
        C += dot(y)
    return (Fraction(H, L*L*scale), Fraction(norm, L*L*scale**2),
            Fraction(B, L*L*scale**2), Fraction(C, L*L*scale*den))


def bernstein_bounds(p, den):
    n = len(p)-1
    fac = [factorial(j) for j in range(n+1)]
    t = [[v*fac[j]*fac[m-j]*fac[n-m] for j, v in enumerate(row)] for m, row in enumerate(p)]
    b = btrans(btrans(t))
    return Fraction(min(map(min, b)), fac[n]*den), Fraction(max(map(max, b)), fac[n]*den)


def hs_squared():
    """Exact Hilbert-Schmidt integral for S = T^2."""
    def square(x):
        y = [Fraction(0)]*(2*len(x)-1)
        for i, u in enumerate(x):
            for j, v in enumerate(x):
                y[i+j] += u*v
        return y
    parts = [(0, 0, 0, 1), (1, 3, 3, -2), (5, 3, -3, 1)]
    total = 0
    for j in range(2):
        a, b = map(square, parts[j:j+2])
        g = [sum(v/(i+1) for i, v in enumerate(a))]
        g.extend((y-x)/(i+1) for i, (x, y) in enumerate(zip(a, b)))
        total += sum(v/(i+2) if j == 0 else v/((i+1)*(i+2)) for i, v in enumerate(square(g)))
    return total/6**4


def interval(bounds, digits):
    scale = 10**digits
    lo, hi = bounds
    p, q = (lo*scale)//1, -((-hi*scale)//1)
    check(0 < p <= q < scale and p <= lo*scale <= hi*scale <= q)
    return ['.'+str(x).zfill(digits) for x in (p, q)]


def finite_example(lam, c):
    """N = 10^6, n = 27. Round constants outward before exponentiation."""
    a, b = map(Fraction, interval(lam, 16))
    l, u = map(Fraction, interval(c, 16))
    n, N = 27, 10**6

    def exp_neg(x, m):
        # Taylor at 0 for exp(-x), with the sign of the Lagrange remainder.
        return sum((-x)**k/factorial(k) for k in range(m+1))
    # Since N-2 >= 2n, use b^(2n) for the all-success correction.
    err = ((n+7)*N+1)*b**(2*n)
    lower = exp_neg(N*u*b**n, 15)-err
    upper = exp_neg(N*l*a**n, 16)+err
    check(Fraction(4352, 10000) < lower < upper < Fraction(4358, 10000))
    return interval((lower, upper), 7)


def certify(a, scale, seed):
    """Certification starts here. Treat all search outputs as arbitrary integers."""
    check(scale > 0 and a > 0 and len(seed) == 8)
    pair = [trial(seed[4*s:4*s+4], a, scale, s) for s in range(2)]
    check(len(pair[0]) == len(pair[1]) and len(pair[0]) >= 4)
    return bounds(pair, a, scale, Fraction(1, 10**282))


def bounds(pair, a, scale, delta):
    """Rigorous enclosures for any properly scaled trial satisfying these tests."""
    e, den = residual(pair, a, scale)
    h = [std(g) for g in pair]
    e = [std(g) for g in e]
    for part, rem in zip(h, e):
        lo, hi = bernstein_bounds(part, scale)
        check(Fraction(1, 10) < lo <= hi < 6)
        lo, hi = bernstein_bounds(rem, den)
        check(-delta < lo <= hi < delta)

    a = Fraction(a, scale)
    m = Fraction(6224, 10000)
    r = Fraction(363, 1000)
    check(m < a-10*delta and a+10*delta < Fraction(63, 100))
    check(hs_squared() == Fraction(109424921, 653837184))
    check(hs_squared()-m**4 < r**4 and r < m*m)
    check(1+a < 7*(a*a-r*r))

    H, D, B, C = pair_integrals(h, e, scale, den)
    check(4 < B <= D < 36 and 1 < H < 6 and abs(C) < 6*delta)
    eps = 7*delta
    check(B > 6*eps)
    R = a+C/B
    err = eps*(delta+6*abs(C)/B)/(B-6*eps)
    lam = (R-err, R+err)
    check(a-10*delta < lam[0] <= lam[1] < a+10*delta)

    drift = eps*(12+eps)
    A = ((H-eps)**2/(B+drift), (H+eps)**2/(B-drift))
    c0 = (B-drift)/(D+drift)
    check(Fraction(961, 1000) < c0 < 1)
    A0 = Fraction(798, 1000)
    check(A0 < A[0] <= A[1] < Fraction(799, 1000))
    check((1-A0*c0)*(1-2*A0+A0/c0) < Fraction(6, 25)**2)
    C_run = ((1-lam[1])*A[0], (1-lam[0])*A[1])
    check(Fraction(3, 10) < C_run[0] <= C_run[1] < Fraction(31, 100))
    ratio = Fraction(584, 1000)
    check(r < m*ratio and Fraction(6, 25) < Fraction(2, 3)*r)
    check(Fraction(799, 1000)+Fraction(2, 3)*ratio**3 < 1)
    check(Fraction(799, 1000)+Fraction(6, 25)*ratio**2 < 1)
    check(Fraction(2, 3)*(1+r) < 1 and Fraction(5, 2)+2/m+1 < 7)

    check(Fraction(2, 3)*(r+Fraction(63, 100)) < 2*(A0-Fraction(2, 3)*ratio))
    return lam, A, C_run


def short_certificate():
    """Pure integer trial from twelve untruncated powers, no fitted data."""
    pair = [[[1]], [[1]]]
    for _ in range(12):
        pair, _ = transfer(pair)
    image, L = transfer(pair)
    scale = pair[0][0][0]
    a = image[0][0][0]//L
    lam, A, C_run = bounds(pair, a, scale, Fraction(2, 10**6))
    check(lam[1]-lam[0] < Fraction(1, 10**9))
    return lam, A, C_run


def main():
    small = short_certificate()
    lam, A, C_run = certify(*search(218, 141, 36, 490, 396, 29))
    for coarse, sharp in zip(small, (lam, A, C_run)):
        check(coarse[0] <= sharp[0] <= sharp[1] <= coarse[1])
    check(lam[1]-lam[0] < Fraction(1, 10**561))
    # Distinguish the full numerical result from the upload parser's shorter cell.
    fine = interval(lam, 560)
    claim = interval(lam, 399)
    p, q = map(Fraction, fine)
    u, v = map(Fraction, claim)
    check(u <= p < q <= v and q-p == Fraction(1, 10**560) and v-u == Fraction(1, 10**399))
    print('Uniform K=2 lambda', json.dumps(fine))
    print('T^12-only lambda', json.dumps(interval(small[0], 11)))
    print('Open-chain amplitude A', json.dumps(interval(A, 275)))
    print('Run-start amplitude C', json.dumps(interval(C_run, 275)))
    print('P(L_1000000 < 27)', json.dumps(finite_example(lam, C_run)))
    print(json.dumps({'interval': claim}))


if __name__ == '__main__':
    main()
