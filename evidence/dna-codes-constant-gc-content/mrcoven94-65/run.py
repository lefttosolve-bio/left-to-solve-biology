"""Certified ordinary constant-GC interval at (19, 10, 9)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N, D, W = 19, 10, 9
LOWER, LIMIT = 3114, 73991
FULL = (1 << N) - 1
U, V, SHIFT = 245214, 287281, 514048

# Bit i describes the i-th digit, starting at zero. Each digit is 2*x_i+y_i.
ROWS = (
    (470176, 343144), (55816, 483688), (187488, 93376),
    (205096, 269864), (187816, 192896), (179336, 506376),
    (231656, 411976), (193504, 282720), (435552, 108192),
    (216616, 153952), (359328, 279624),
    (202408, 508961), (185928, 361218), (64384, 68556), (440896, 226768),
)


def add(p, q):
    return p[0] ^ q[0], p[1] ^ q[1]


def omega(p):
    x, y = p
    return x ^ y, x


def check_shifts(span, offsets):
    # Optimize all binary shifts for each full-support projection in the search.
    tested = 0
    best = 0
    for seed in ROWS[:11]:
        for p in span:
            u, v = add(seed, p)
            if u | v != FULL:
                continue
            tested += 1

            def gc(word):
                x, y = word
                return (x & v) ^ (y & u)

            space = [gc(w) for w in span]
            # Complete the projected span to the entire binary space.
            pivots = {}
            for h in space:
                while h:
                    k = h.bit_length() - 1
                    if k not in pivots:
                        pivots[k] = h
                        break
                    h ^= pivots[k]
            assert len(set(space)) == 1 << len(pivots)
            reps = [0]
            for k in range(N):
                if k not in pivots:
                    reps += [a | (1 << k) for a in reps]
            assert len(space) * len(reps) == 1 << N
            counts = {a: sum((a ^ h).bit_count() == W for h in space) for a in reps}

            shifts = []
            for q in offsets:
                val = gc(q)
                for k in sorted(pivots, reverse=True):
                    if val >> k & 1:
                        val ^= pivots[k]
                shifts.append(val)
            best = max(best, max(sum(counts[a ^ b] for b in shifts) for a in reps))
    assert tested == 24 and best == LOWER
    return tested


def lower_bound():
    assert len(ROWS) == 15 and all(0 <= h <= FULL for w in ROWS for h in w)
    assert U | V == FULL and 0 <= SHIFT <= FULL
    span = [(0, 0)]
    for w in ROWS[11:]:
        for r in (w, omega(w)):
            span += [add(p, r) for p in span]
    offsets = [(0, 0)]
    for w in ROWS[:11]:
        offsets.extend((w, omega(w), omega(omega(w))))
    assert len(set(span)) == 256 and len(set(offsets)) == 34
    assert (U, V) in {add(ROWS[10], p) for p in span}
    tested = check_shifts(span, offsets)
    parent = {add(p, q) for p in span for q in offsets}
    assert len(parent) == 8704
    # Every difference lies in a translate of the same binary span.
    for i, q in enumerate(offsets):
        for z in offsets[:i+1]:
            delta = add(q, z)
            for p in span:
                x, y = add(p, delta)
                assert not (x | y) or (x | y).bit_count() >= D

    words = []
    for x, y in parent:
        g = (x & V) ^ (y & U) ^ SHIFT
        if g.bit_count() == W:
            t = (y & V) | (x & (FULL ^ V))
            words.append(''.join('ATCG'[2*((g >> i) & 1) + ((t >> i) & 1)]
                                 for i in range(N)))
    words.sort()
    assert len(words) == len(set(words)) == LOWER
    packed = []
    for word in words:
        assert len(word) == 19 and set(word) <= set('ACGT')
        assert word.count('C') + word.count('G') == 9
        # Four independent bits per character. A mismatch flips two bits.
        packed.append(sum(1 << (4*i + 'ACGT'.index(c)) for i, c in enumerate(word)))
    hist = [0] * (N+1)
    for i, word in enumerate(packed):
        for j in range(i):
            distance = (word ^ packed[j]).bit_count() // 2
            assert distance >= D
            hist[distance] += 1
    assert hist[D] and sum(hist) == comb(LOWER, 2)
    return words, hist, tested


# Nonnegative integer multipliers for Gram and occupancy kernels.
COEFF = {
    (0, 0, 2): 2529291087235,
    (0, 0, 3): 149041724616,
    (0, 0, 4): 4856039371,
    (0, 0, 5): 110283599,
    (0, 0, 6): 1827486,
    (0, 1, 0): 699283899971495,
    (0, 1, 1): 103706999832320,
    (0, 1, 2): 6485337760112,
    (0, 1, 3): 229844677492,
    (0, 1, 4): 5640550241,
    (0, 1, 5): 83613380,
    (0, 2, 0): 882903778845502,
    (0, 2, 1): 98272414828487,
    (0, 2, 2): 4397875715427,
    (0, 2, 3): 121672100278,
    (0, 2, 4): 1660572818,
    (0, 3, 0): 832880262315561,
    (0, 3, 1): 62283205490586,
    (0, 3, 2): 2154394610762,
    (0, 3, 3): 27385370527,
    (0, 4, 0): 486849140792684,
    (0, 4, 1): 27317211797082,
    (0, 4, 2): 332917634022,
    (0, 5, 0): 180157715239696,
    (0, 5, 1): 2224169323948,
    (0, 8, 0): 102,
    (1, 0, 1): 51318429901337,
    (1, 0, 2): 3686354712835,
    (1, 0, 3): 135046900274,
    (1, 0, 4): 2907426905,
    (1, 0, 5): 42073699,
    (1, 1, 0): 992102755186710,
    (1, 1, 1): 111420691961201,
    (1, 1, 2): 5379493219924,
    (1, 1, 3): 152172826190,
    (1, 1, 4): 2520096165,
    (1, 2, 0): 847052964209213,
    (1, 2, 1): 70739024667683,
    (1, 2, 2): 2606195744693,
    (1, 2, 3): 45679833465,
    (1, 3, 0): 514580484291840,
    (1, 3, 1): 32737094015258,
    (1, 3, 2): 652955704947,
    (1, 4, 0): 224797883068816,
    (1, 4, 1): 6431689160630,
    (1, 5, 0): 31138370535264,
    (2, 0, 0): 651047491534753,
    (2, 0, 1): 73779266530537,
    (2, 0, 2): 3325884511023,
    (2, 0, 3): 70714592427,
    (2, 0, 4): 717707779,
    (2, 1, 0): 1069305874081002,
    (2, 1, 1): 92816271236693,
    (2, 1, 2): 3413867766614,
    (2, 1, 3): 65204397797,
    (2, 2, 0): 627226732905113,
    (2, 2, 1): 40869480966291,
    (2, 2, 2): 991518299811,
    (2, 3, 0): 267605834949447,
    (2, 3, 1): 10545159167988,
    (2, 4, 0): 58905277713567,
    (2, 7, 0): 25,
    (2, 10, 0): 845,
    (3, 0, 0): 872538892549674,
    (3, 0, 1): 64797656842238,
    (3, 0, 2): 1571525301465,
    (3, 0, 3): 6770982192,
    (3, 1, 0): 878954818161947,
    (3, 1, 1): 56107228006696,
    (3, 1, 2): 1355840020869,
    (3, 2, 0): 352228853428816,
    (3, 2, 1): 15234316627089,
    (3, 3, 0): 88726950638270,
    (4, 0, 0): 726561979155612,
    (4, 0, 1): 29062479166224,
    (4, 1, 0): 500438097887877,
    (4, 1, 1): 20017523915515,
    (4, 2, 0): 124553482140979,
    (5, 0, 0): 311383705352427,
    (5, 1, 0): 155691852676198,
    (6, 0, 1): 26,
    (7, 0, 0): 784,
    (7, 0, 1): 33,
    (2, 4, 0, 0): 215773654843704,
    (3, 3, 0, 0): 300042301918020,
    (4, 0, 2, 0): 1992855714258405,
    (5, 0, 1, 0): 4982139285636690,
    (6, 0, 0, 0): 11957134285544622,
}


@cache
def kraw(n, a, j):
    return sum((-1)**i * comb(j, i) * comb(n-j, a-i) for i in range(a+1))


@cache
def contrast(a, b, ell, r):
    return sum((-1)**i * comb(ell, i) * perm(W-r-a, ell-i)
               * perm(N-W-r-b, ell-i) * perm(r, i)**2 for i in range(ell+1))


def kernel(idx, r, j, t):
    a, b, *tail = idx
    u, v = W-r, N-W-r
    if a > u or b > v:
        return 0
    if len(tail) == 2:
        c, d = tail
        return comb(u-j, a)*comb(v-t, b)*comb(u-a, c)*comb(v-b, d)
    ell, = tail
    return kraw(u, a, j)*kraw(v, b, t)*contrast(a, b, ell, r)


def collisions(idx, m):
    a, b, c, d = idx
    cells = (comb(N, a)*comb(N-a, b)*comb(N-a-b, c)
             * comb(N-a-b-c, d)*2**(a+b))
    hits = m*comb(W, a)*comb(N-W, b)*comb(W-a, c)*comb(N-W-b, d)
    q, e = divmod(hits, cells)
    return (cells-e)*q*q + e*(q+1)**2


def upper_bound():
    m = LIMIT
    floor = 0
    cells = 0
    for idx, coeff in COEFF.items():
        assert type(coeff) is int and coeff > 0
        assert len(idx) in (3, 4) and sum(idx) > 0
        assert all(type(i) is int and i >= 0 for i in idx)
        a, b, *tail = idx
        if len(idx) == 3:
            ell, = tail
            assert a + ell <= W and b + ell <= N-W
        else:
            c, d = tail
            assert a + c <= W and b + d <= N-W
            floor += coeff * collisions(idx, m)
            cells += 1
    assert cells == 5 and len(COEFF) == 88

    def score(r, j, t):
        return sum(c * kernel(idx, r, j, t) for idx, c in COEFF.items())

    diagonal = score(0, 0, 0)
    off = [score(r, j, t) for r in range(W+1)
           for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    assert len(off) == 315
    gap = floor - m*diagonal - m*(m-1)*max(off)
    assert gap == 11856703267641068085 and gap > 0
    return dict(excluded=m, diagonal=diagonal, max_off=max(off),
                floor=floor, gap=gap, classes=len(off))


def main():
    words, hist, tested = lower_bound()
    cert = upper_bound()
    high = cert["excluded"] - 1
    print(json.dumps(dict(problem="dna-codes-constant-gc-content",
                          table="GC", variant="ordinary-gc", n=N, d=D, w=W,
                          size=len(words), lower_bound=len(words), upper_bound=high,
                          min_distance=D, unordered_distances=hist, projections=tested,
                          upper_certificate=cert, words=words), separators=(',', ':')))
    print(json.dumps({"interval": [str(len(words)), str(high)]}))


if __name__ == "__main__":
    main()
