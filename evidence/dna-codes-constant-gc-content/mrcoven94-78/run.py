"""Ordinary constant-GC code, length 18, distance 12, weight 9."""
if not __debug__:
    raise SystemExit(1)

import json
from itertools import combinations
from math import comb, perm
from operator import ne

N, D, W = 18, 12, 9
ROWS = (40102, 76557, 149075, 58162, 87148, 145561, 201620, 173409, 116938)
# Two displaced indices, then two (high before offset, low) mask pairs.
EXCHANGE = (
    (0, 255, 107054, 229642, 23761, 149952),
    (105, 150, 94279, 185747, 36536, 204121),
    (77, 178, 79971, 174937, 50844, 222099),
    (0, 383, 170035, 229537, 26444, 75200),
    (0, 447, 214045, 229460, 15266, 37824),
    (77, 402, 233495, 221803, 12232, 88818),
    (0, 479, 199258, 149560, 46469, 28833),
    (150, 329, 141004, 185451, 104723, 60658),
    (0, 495, 152262, 28756, 101673, 74808),
    (0, 503, 165556, 37432, 92483, 28938),
    (178, 329, 230457, 174750, 29634, 60621),
    (0, 507, 188555, 149511, 71536, 3668),
    (105, 402, 144098, 203934, 115993, 88781),
    (0, 509, 208997, 74759, 52120, 3850),
    (0, 510, 142568, 3745, 119062, 37383),
)


def word(g, t):
    assert 0 <= g < 1 << N and 0 <= t < 1 << N
    g ^= 511
    return "".join("ATCG"[2*((g >> j) & 1) + ((t >> j) & 1)] for j in range(N))


def distance(x, y):
    return sum(map(ne, x, y))


def lower():
    assert (N, D, W) == (18, 12, 9) and len(ROWS) == W
    parent = {}
    for i in range(512):
        if i.bit_count() % 2 == 0:
            t = 0
            for j, h in enumerate(ROWS):
                if i >> j & 1:
                    t ^= h
            parent[i] = word(513*i, t)
    assert len(parent) == 256
    assert all(distance(x, y) >= D for x, y in combinations(parent.values(), 2))

    removed = set()
    extras = []
    for i, j, a, b, c, e in EXCHANGE:
        assert i < j and i in parent and j in parent
        for x in (word(a, b), word(c, e)):
            assert {k for k, y in parent.items() if distance(x, y) < D} == {i, j}
            extras.append(x)
        removed.update((i, j))
    assert len(removed) == 16 and len(extras) == 30
    words = sorted([v for k, v in parent.items() if k not in removed] + extras)
    assert len(words) == len(set(words)) == 270 > max(180, 2*49, 2*72)
    for x in words:
        assert len(x) == 18 and set(x) <= set("ACGT")
        assert sum(ch in "CG" for ch in x) == 9
    hist = [0]*(N+1)
    for x, y in combinations(words, 2):
        h = distance(x, y)
        assert 12 <= h <= 18
        hist[h] += 1
    assert sum(hist) == comb(len(words), 2) == 36315
    assert hist[12:] == [21009, 0, 2628, 0, 12618, 0, 60]
    return words, hist


# Each multiplier includes both choices of the first class.
PSD = {
    (0, 0, 2): 6589275,
    (0, 0, 3): 264605,
    (1, 0, 0): 1422489600,
    (1, 0, 1): 242031776,
    (1, 0, 2): 11136734,
    (1, 1, 0): 2295081600,
    (1, 1, 1): 108281670,
    (2, 0, 1): 118238400,
    (2, 1, 0): 1738104480,
    (3, 0, 0): 153709920,
}
OCC = {(1, 1, 1, 0): 22391040, (3, 0, 0, 0): 12675156480}


def sign(u, j, a):
    return sum((-1)**i * comb(j, i) * comb(u-j, a-i) for i in range(a+1))


def one_side(r, j, t):
    u = W-r
    score = 0
    for (a, b, ell), c in PSD.items():
        if max(a, b) <= u:
            contrast = sum((-1)**i * comb(ell, i) * perm(u-a, ell-i)
                           * perm(u-b, ell-i) * perm(r, i)**2 for i in range(ell+1))
            score += c*sign(u, j, a)*sign(u, t, b)*contrast
    for (a, b, p, q), c in OCC.items():
        if max(a, b) <= u:
            score += c*comb(u-j, a)*comb(u-t, b)*comb(u-a, p)*comb(u-b, q)
    return score


def value(r, j, t):
    return one_side(r, j, t) + one_side(r, t, j)


def occupancy(m):
    total = 0
    for keys in (PSD, OCC):
        for key, c in keys.items():
            assert type(c) is int and c > 0
            assert all(type(i) is int and i >= 0 for i in key)
            if keys is PSD:
                a, b, ell = key
                assert max(a, b)+ell <= W
                continue
            a, b, p, q = key
            assert max(a+p, b+q) <= W
            bins = comb(N, a)*comb(N-a, b)*comb(N-a-b, p)*comb(N-a-b-p, q)*2**(a+b)
            hits = m*comb(W, a)*comb(W, b)*comb(W-a, p)*comb(W-b, q)
            k, e = divmod(hits, bins)
            total += 2*c*((bins-e)*k*k + e*(k+1)**2)
    return total


def square_floor(s, h):
    # Sum of 17 integer squares, sum 8s, h odd entries.
    # The minimum has spread at most two (transfer two units).
    x = 8*s // 17
    costs = []
    for low in range(x-2, x+1):
        mid = h if low % 2 == 0 else 17-h
        twice = 8*s-17*low-mid
        if twice % 2 == 0 and 0 <= twice <= 2*(17-mid):
            high = twice//2
            costs.append((17-mid-high)*low**2 + mid*(low+1)**2 + high*(low+2)**2)
    return min(costs)


def parity(m):
    assert m == 599 and (N, W) == (18, 9)
    A, B = PSD[1, 0, 0], PSD[1, 0, 1]
    C, D2 = PSD[1, 1, 0], PSD[2, 0, 1]
    E, F = PSD[2, 1, 0], PSD[3, 0, 0]
    # Split the mixed triple contribution between its three pairs.
    assert E % 10 == F % 3 == 0
    same = min(D2*k*(16-k) + (16-k)*(2*E//5) + k*(F//3)
               for k in range(1, 16, 2))
    mixed = 2*C + 16*(3*E//10)
    assert (same, mixed) == (3237367392, 12933064704)
    # Reserve a share for every odd mixed incidence, then charge the
    # remaining pair contributions to the two endpoint columns equally.
    reserve = 733308464
    assert same % 2 == mixed % 2 == 0 and mixed >= 2*reserve > 0
    column = 83397262032
    for h in range(0, 18, 2):
        pair = h*(same//2) + (17-h)*(mixed//2-reserve)
        for s in range(1, 9, 2):
            variance = 17*square_floor(s, h) - (8*s)**2
            assert variance >= 0
            assert A*s*s + B*variance + pair >= column
        assert A*9**2 + pair >= column

    # Pure class contrasts of degree two. See the residual identity in README.
    assert 9*m % 34 == 19
    factor = 2*(N-1)*(N-2)
    assert factor == 2*16*15 + 4*15 + 4 == 544
    bounds = []
    for p in range(N+1):
        if p % 2 != (W*m) % 2:
            continue
        different = p*(N-p)
        residual = (comb(N, 2)-different)*15**2 + different*2**2
        pure = 2*PSD[0, 0, 2]*factor*residual//34**2
        bounds.append(N*column + 2*different*reserve + pure)
    assert len(bounds) == 9 and min(bounds) == 1716276037952
    return min(bounds)


def upper():
    m = 599
    assert (N, D, W) == (18, 12, 9)
    bins, odd = occupancy(m), parity(m)
    diagonal = value(0, 0, 0)
    scores = [(2*r+j+t, value(r, j, t)) for r in range(W+1)
              for j in range(W-r+1) for t in range(W-r+1) if 2*r+j+t >= D]
    peak = max(y for _, y in scores)
    assert len(scores) == 190 and diagonal == 6691640014080 and peak == 17318810880
    cap = m*(diagonal+(m-1)*peak)
    assert bins == 10210275241205760 and cap == 10211925063271680
    assert bins+odd-cap == 66453972032 > 0
    return m-1, dict(excluded=m, relations=len(scores), diagonal=diagonal, peak=peak,
                     occupancy=bins, parity=odd, cap=cap, gap=bins+odd-cap)


if __name__ == "__main__":
    words, histogram = lower()
    hi, proof = upper()
    assert hi == 598
    record = json.dumps(dict(table="GC", n=N, d=D, w=W, size=len(words),
                             lower_bound=len(words), upper_bound=hi, min_distance=D,
                             words=words, unordered_distances=histogram,
                             certificate=proof), separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(hi)]})
    assert record.isascii() and len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)
