"""Gaussian adjacent NK, K=1. Integer interval certificate."""
import json
import sys
from math import isqrt


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def ceil(a, b):
    return -(-a // b)


def atan(q, S):
    # Alternating pairs. At each step x = floor(S/q**j).
    x = S // q
    lo = hi = 0
    j = 1
    while x:
        lo += x // j
        hi += x // j + 1
        x //= q*q
        j += 2
        lo -= x // j + 1
        hi -= x // j
        x //= q*q
        j += 2
    return lo, hi + 1


def pi_bounds(S):
    a, b = atan(5, S)
    c, d = atan(239, S)
    return 16*a - 4*d, 16*b - 4*c


def weights(bits, size):
    # All bounds enclose S times the indicated quantity.
    S = 1 << bits
    pl, ph = pi_bounds(S)
    r = 2*S - isqrt(3*S*S)
    rl, rh = r - 1, r
    L, H = rl*rl >> bits, (rh*rh >> bits) + 1
    check(0 < L <= H and 125*H < 9*S and pl > 3*S, 'constants')
    al = isqrt(S*(S-H))
    ah = isqrt(S*(S-L)) + 1
    bl = al*rl // (2*ph)
    bh = ceil(ah*rh, 2*pl)
    table = []
    for j in range(1, 2*size, 2):
        table.append((al, ah, bl, bh))
        al = (al*L >> bits)*j // (j+1)
        ah = ceil(((ah*H >> bits)+1)*j, j+1)
        bl = (bl*L >> bits)*(j+1) // (j+2)
        bh = ceil(((bh*H >> bits)+1)*(j+1), j+2)
    return table


def sign(t, scale, s, bits, table):
    # x has absorbed the eigenvalue sign s. Both shear sizes are positive.
    zl = (scale << bits) // t
    zh = zl + 1
    xl = xh = 0
    yl = yh = 1 << bits
    for al, ah, bl, bh in table:
        a = al*zl >> bits
        A = (ah*zh >> bits) + 1
        b = bl*zl >> bits
        B = (bh*zh >> bits) + 1
        xl += (a if yl >= 0 else A)*yl >> bits
        xh += ((A if yh >= 0 else a)*yh >> bits) + 1
        yl -= ((B if xh >= 0 else b)*xh >> bits) + 1
        yh -= (b if xl >= 0 else B)*xl >> bits
        shift = max(xl.bit_length(), yl.bit_length()) - bits
        if shift > 8:
            xl >>= shift
            xh = (xh >> shift) + 1
            yl >>= shift
            yh = (yh >> shift) + 1
    low = 2*yl - (xh if s > 0 else -xl)
    high = 2*yh - (xl if s > 0 else -xh)
    check(low > 0 or high < 0, 'unresolved shooting sign')
    return low > 0


def improve(t, scale, rank, bits, table, p):
    # Untrusted search. Newton for t**rank times the shooting determinant.
    # dx and dy track t times the derivatives up to common normalization.
    z = (scale << p) // t
    s = 1 if rank % 2 else -1
    x = dx = dy = 0
    y = 1 << p
    for al, _, bl, _ in table:
        a = al*z >> bits
        b = bl*z >> bits
        if not (a or b):
            break
        dx += a*(dy-y) >> p
        x += a*y >> p
        dy -= b*(dx-x) >> p
        y -= b*x >> p
        h = max(x.bit_length(), y.bit_length()) - p
        if h > 8:
            x >>= h
            y >>= h
            dx >>= h
            dy >>= h
    f = 2*y - s*x
    return t - t*f // (2*dy - s*dx + rank*f)


def guess(t, scale, rank, bits, table):
    for p in (64, 64, 64, 80, 144, 256, 464, 896, 1664):
        if p >= bits:
            break
        t = improve(t, scale, rank, bits, table, p)
    return improve(t, scale, rank, bits, table, bits)


def bracket(c, scale, rank, bits, table):
    # c and the magnitude endpoints are in units of 1/scale.
    m = len(table)
    check(c-1 > 4 and 3*9**m*scale**2 < 125**m*(c-1),
          'Schur error at rank ' + str(rank))
    s = 1 if rank % 2 else -1
    left = sign(c-1, scale, s, bits, table)
    right = sign(c+1, scale, s, bits, table)
    check(left != right, 'missing bracket at rank ' + str(rank))
    return c-2, c+2


PLACES = 608
SCALE = 10**PLACES


def spectrum():
    lo, hi = [], []
    for group in range(8):
        unit = 10**(36*group)
        scale = SCALE // unit
        bits = scale.bit_length() + 80
        table = weights(bits, 580)
        for rank in range(64*group+1, 64*group+65):
            if rank == 1:
                seed = 57*scale // 100
            elif rank == 2:
                seed = 85*scale // 1000
            else:
                seed = lo[-1] // (4*unit)
            c = guess(seed, scale, rank, bits, table)
            a, b = bracket(c, scale, rank, bits, table)
            check(not lo or lo[-1] > b*unit, 'ordering')
            lo.append(a*unit)
            hi.append(b*unit)
    # Account for all other eigenvalues, including any multiplicities.
    rest = SCALE**2 - 3*sum(x*x for x in lo)
    check(0 < rest < 3*lo[-1]**2, 'indexing')
    check(3*sum(x*x for x in hi) < SCALE**2, 'tail lower bound')
    return lo, hi


def leading(a, b):
    scale = 10**4098
    bits = scale.bit_length() + 80
    table = weights(bits, 3600)
    c = a*(scale // SCALE)
    for p in (3950, 7720, bits):
        c = improve(c, scale, 1, bits, table, p)
    l, h = bracket(c, scale, 1, bits, table)
    l, h = l // 100, ceil(h, 100)
    check(h-l == 1 and a*10**(4096-PLACES) < l < h < b*10**(4096-PLACES),
          'primary enclosure')
    return ['0.' + str(x).zfill(4096) for x in (l, h)]


def cell(l, h, digits, places=PLACES):
    # Return m,e such that [l,h]/10**places lies in [m,m+1]*10**e.
    k = len(str(l)) - digits
    check(l > 0 and h >= l and k >= 0, 'table precision')
    m = l // 10**k
    check(h <= (m+1)*10**k, 'table rounding')
    return m, k-places


def report(lo, hi):
    for i in range(0, 512, 2):
        print('Pair', i//2+1, *cell(lo[i], hi[i], 24),
              *cell(lo[i+1], hi[i+1], 24))
    S = SCALE
    for k in (1, 2, 10, 20, 40, 64, 128, 256, 512):
        l = S*S - 3*sum(x*x for x in hi[:k])
        h = S*S - 3*sum(x*x for x in lo[:k])
        low = isqrt(l*S*S // (3*hi[0]**2))
        high = isqrt(h*S*S // (3*lo[0]**2)) + 1
        print('Relative', k, *cell(low, high, 9))
    check(high*10**298 < 4492*S, 'relative tail')
    print('Limit', *cell(lo[1]*S // hi[0], ceil(hi[1]*S, lo[0]), 36))


def asin_quarter(S):
    # At each step the ratio of successive terms is below 1/16.
    l, h = S // 4, ceil(S, 4)
    low = high = 0
    for j in range(0, 2*PLACES, 2):
        low += l
        high += h
        a = (j+1)**2
        b = 16*(j+2)*(j+3)
        l, h = l*a // b, ceil(h*a, b)
    return low, high + ceil(16*h, 15)


def power_bounds(l, h, n):
    # Binary powering, nonnegative endpoints on the common grid.
    S = SCALE
    a = b = S
    while n:
        if n % 2:
            a, b = a*l // S, ceil(b*h, S)
        n //= 2
        if n:
            l, h = l*l // S, ceil(h*h, S)
    return a, b


def rings(lo, hi):
    S = SCALE
    tail = isqrt(S*S // 3 - sum(x*x for x in lo)) + 1
    for n in (*range(2, 21), 32, 64, 100, 256, 512, 1000):
        l = 0
        h = power_bounds(0, 2*tail, n)[1]
        for i, (a, b) in enumerate(zip(lo, hi)):
            u, v = power_bounds(2*a, 2*b, n)
            if i % 2 and n % 2:
                l -= v
                h -= u
            else:
                l += u
                h += v
        print('Ring', n, *cell(l, h, 36))
        if n == 2:
            check(3*l <= 4*S <= 3*h and h-l < 10**(PLACES-580), 'M2')
            a, b = 3*hi[0]**2, 3*lo[0]**2
            low = isqrt((S*S-a)*S*S // a)
            high = isqrt((S*S-b)*S*S // b) + 1
            print('Maximum', *cell(low, high, 36))
        if n == 3:
            al, ah = asin_quarter(S)
            pl, ph = pi_bounds(S)
            x = S + 6*al*S // ph
            y = S + ceil(6*ah*S, pl)
            check(max(l, x) <= min(h, y), 'M3 overlap')
            print('M3 common cell', *cell(min(l, x), max(h, y), 581))


if __name__ == '__main__':
    check(sys.flags.optimize == 0, 'optimization disabled for this certificate')
    lower, upper = spectrum()
    interval = leading(lower[0], upper[0])
    report(lower, upper)
    rings(lower, upper)
    print('Full enclosure', *interval)
    # The repository's parser limits each endpoint to 400 characters.
    a, b = (int(x[2:]) for x in interval)
    unit = 10**(4096-399)
    l, h = a // unit, ceil(b, unit)
    check(h-l == 1 and 10**398 < l < h < 10**399, 'short enclosure')
    print(json.dumps({'interval': ['.' + str(l), '.' + str(h)]}))
