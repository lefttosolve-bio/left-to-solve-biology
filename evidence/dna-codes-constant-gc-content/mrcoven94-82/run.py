"""Exact certificates for ordinary GC(15,9,7). No input or search."""
if not __debug__:
    raise SystemExit(1)

import json
from itertools import combinations
from math import comb, perm
from operator import ne

N, D, W = 15, 9, 7
OFFSET = 31168
ROWS = (
    (14238, 14253), (1731, 363), (15262, 23877),
    (23275, 23286), (2885, 437), (23787, 26502),
    (504, 29176), (29183, 455), (29183, 3584),
)


def decode(g, t):
    assert 0 <= g < 1 << N and 0 <= t < 1 << N
    return "".join("ATCG"[2*((g >> i) & 1) + ((t >> i) & 1)] for i in range(N))


def construct():
    # XOR in each new row, keeping both choices of its coefficient.
    pairs = [(OFFSET, 0)]
    for a, b in ROWS:
        pairs += [(g ^ a, t ^ b) for g, t in pairs]
    assert len(pairs) == len(set(pairs)) == 512
    counts = [0] * (N + 1)
    words = []
    for g, t in pairs:
        assert 0 <= g < 1 << N and 0 <= t < 1 << N
        counts[g.bit_count()] += 1
        if (g, t) != (OFFSET, 0):
            assert ((g ^ OFFSET) | t).bit_count() >= 9
        if g.bit_count() == W:
            words.append(decode(g, t))
    assert counts[1::2] == [0, 36, 12, 312, 104, 36, 12, 0]
    assert sum(counts[1::2]) == 512
    removed = set()
    additions = []
    for high, low in [(7948, 25568), (15889, 18062), (24104, 525)]:
        for t in (low, low ^ 4039):
            x = decode(high, t)
            removed.update(y for y in words if sum(map(ne, x, y)) < D)
            additions.append(x)
    assert len(words) == 312 and len(removed) == 4 and len(additions) == 6
    assert removed == {decode(g, t) for g, t in (
        (21292, 9486), (13596, 17959), (13596, 18912), (21292, 10953))}
    return sorted((set(words) - removed).union(additions))


def verify(words):
    assert (N, D, W) == (15, 9, 7)
    assert len(words) == len(set(words)) == 314 > max(240, 2*109)
    for x in words:
        assert type(x) is str and len(x) == 15 and set(x) <= set("ACGT")
        assert x.count("G") + x.count("C") == 7
    hist = [0] * 16
    for x, y in combinations(words, 2):
        d = sum(map(ne, x, y))
        assert 9 <= d <= 15
        hist[d] += 1
    assert sum(hist) == comb(len(words), 2) == 49141
    assert hist[9:] == [8853, 9110, 11418, 7882, 7178, 3720, 980]
    return hist


def saturation(words):
    # Each bit stands for a suffix of length eight. Group them by GC count.
    def pack(x):
        return sum("ATCG".index(c) << (2*i) for i, c in enumerate(x))

    codes = [pack(x) for x in words]
    # Toggling the low bits in 4039 is a fixed-point-free isometry.
    toggle = sum(((4039 >> i) & 1) << (2*i) for i in range(15))
    assert toggle & 1 and {x ^ toggle for x in codes} == set(codes)
    twice = single = 0
    for weight in range(8):
        suffix = [y for y in range(1 << 16) if (y & 0xAAAA).bit_count() == weight]
        size = len(suffix)
        assert size == comb(8, weight)*256
        all_bits = (1 << size)-1
        pos = {y: i for i, y in enumerate(suffix)}
        masks = []
        for i in range(8):
            # The first suffix occupies the least significant bit.
            digits = bytes((y >> (2*i)) & 3 for y in reversed(suffix))
            masks.append([int(digits.translate(bytes(49 if j == a else 48
                                                    for j in range(256))), 2)
                          for a in range(4)])
        expected = {}
        rows = []
        for x in codes:
            front, back = x & 0x3FFF, x >> 14
            if back in pos:
                expected[front] = expected.get(front, 0) | (1 << pos[back])
            # close[k] means at most k suffix mismatches.
            close = [all_bits]*9
            for i, column in enumerate(masks):
                agree = column[(back >> (2*i)) & 3]
                for k in range(i, 0, -1):
                    close[k] = (close[k] & agree) | close[k-1]
                close[0] &= agree
            rows.append((front, close))

        for prefix in range(0, 1 << 14, 2):
            if (prefix & 0x2AAA).bit_count() != 7-weight:
                continue
            zero, one = all_bits, 0
            for front, close in rows:
                diff = prefix ^ front
                distance = ((diff | (diff >> 1)) & 0x1555).bit_count()
                hit = close[8-distance]
                # A hit toggles zero to one, or one to two or more.
                one ^= (one | zero) & hit
                zero ^= zero & hit
                if not (zero or one):
                    break
            assert zero == 0 and one == expected.get(prefix, 0)
            single += 2*one.bit_count()
            twice += 2*(size-one.bit_count())
    assert single == len(words) and twice + single == comb(15, 7)*2**15
    return dict(single=single, at_least_two=twice)


M = 2045
WEIGHTS = {
    (0, 0, 2): 18853501,
    (0, 0, 3): 1096268,
    (0, 0, 4): 30014,
    (0, 1, 0): 2202223177,
    (0, 1, 1): 347947730,
    (0, 1, 2): 20299977,
    (0, 1, 3): 475328,
    (0, 2, 0): 2241480026,
    (0, 2, 1): 215360859,
    (0, 2, 2): 4711566,
    (0, 3, 0): 982434405,
    (0, 3, 1): 20049682,
    (1, 0, 1): 273559699,
    (1, 0, 2): 19497287,
    (1, 0, 3): 622952,
    (1, 1, 0): 3668472787,
    (1, 1, 1): 318627266,
    (1, 1, 2): 10081345,
    (1, 2, 0): 2160872859,
    (1, 2, 1): 95332626,
    (1, 3, 0): 381330505,
    (2, 0, 0): 643155723,
    (2, 0, 1): 173610564,
    (2, 0, 2): 8607220,
    (2, 1, 0): 2144542734,
    (2, 1, 1): 126456963,
    (2, 2, 0): 762661009,
    (3, 0, 0): 212415214,
    (3, 0, 1): 62901879,
    (3, 1, 0): 754822549,
    (0, 3, 1, 0): 1125874590,
    (3, 1, 0, 0): 6226703439,
    (4, 0, 0, 0): 24405152293,
}


def signs(u, h, a):
    return sum((-1)**i * comb(h, i) * comb(u-h, a-i) for i in range(a+1))


def value(r, j, t):
    u, v = W-r, N-W-r
    total = 0
    for key, coefficient in WEIGHTS.items():
        a, b, *rest = key
        if a > u or b > v:
            continue
        if len(key) == 3:
            ell, = rest
            contrast = sum((-1)**i * comb(ell, i) * perm(r, i)**2
                           * perm(u-a, ell-i) * perm(v-b, ell-i)
                           for i in range(ell+1))
            term = signs(u, j, a) * signs(v, t, b) * contrast
        else:
            p, q = rest
            term = comb(u-j, a)*comb(v-t, b)*comb(u-a, p)*comb(v-b, q)
        total += coefficient * term
    return total


def bound():
    floor = 0
    assert type(M) is int and M > 1
    for key, c in WEIGHTS.items():
        assert type(c) is int and c > 0
        assert all(type(i) is int and i >= 0 for i in key)
        assert sum(key) > 0
        if len(key) == 3:
            a, b, ell = key
            assert a+ell <= W and b+ell <= N-W
            continue
        a, b, p, q = key
        assert a+p <= W and b+q <= N-W
        bins = 2**(a+b)*comb(N, a)*comb(N-a, b)*comb(N-a-b, p)*comb(N-a-b-p, q)
        hits = M*comb(W, a)*comb(N-W, b)*comb(W-a, p)*comb(N-W-b, q)
        k, rem = divmod(hits, bins)
        floor += c*((bins-rem)*k*k + rem*(k+1)**2)

    diag = value(0, 0, 0)
    scores = [value(r, j, t) for r in range(W+1) for j in range(W-r+1)
              for t in range(N-W-r+1) if 2*r + j + t >= D]
    assert len(scores) == 146
    peak = max(scores)
    ceiling = M*diag + M*(M-1)*peak
    assert floor - ceiling == 3861347270585 > 0
    return dict(excluded=M, relations=len(scores), diagonal=diag, peak=peak,
                occupancy=floor, ceiling=ceiling, gap=floor-ceiling)


if __name__ == "__main__":
    words = construct()
    hist = verify(words)
    certificate = bound()
    hi = certificate["excluded"] - 1
    assert hi == 2044
    record = json.dumps(dict(table="GC", n=N, d=D, w=W, size=len(words),
                             lower_bound=len(words), upper_bound=hi,
                             min_distance=D, words=words, unordered_distances=hist,
                             coverage=saturation(words),
                             upper_certificate=certificate), separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(hi)]})
    assert record.isascii() and len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
