"""One ordinary constant-GC interval at (10,3,5)."""

if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from itertools import combinations
from math import comb, perm

N, D, W = 10, 3, 5
LOWER, UPPER = 11520, 17797
B = (1, 3, 15, 4, 9, 2, 12, 11, 13, 8)
S = (0, 3, 12, 15, 9, 10, 5, 6, 2, 1, 14, 13, 11, 8, 7, 4)
SEEDS = (
    (55, 11), (59, 3), (61, 4), (62, 0), (103, 8), (107, 4),
    (109, 3), (110, 6), (117, 5), (118, 3), (121, 6), (122, 1),
    (167, 13), (171, 5), (173, 0), (182, 6), (185, 14), (188, 13),
)


def rotate(x):
    # Advance the two blocks of five by one position each.
    return ((x << 1) & 990) | ((x >> 4) & 33)


def witness():
    assert (N, D, W) == (10, 3, 5)
    assert len(set(B)) == len(B) == N and all(0 < b < 16 for b in B)
    low = [0]
    for b in B:
        low += [x ^ b for x in low]
    rows = [[] for _ in range(16)]
    for t, z in enumerate(low):
        assert low[rotate(t)] == S[z]
        rows[z].append(t)
    assert len(low) == 1024 and all(len(row) == 64 for row in rows)
    masks = [g for g in range(1024) if g.bit_count() == W]
    groups = {}
    for start in SEEDS:
        g, z = start
        for _ in range(10):
            assert g in masks and g not in groups and 0 <= z < 16
            groups[g] = z
            g, z = rotate(g) ^ 1023, S[z ^ low[g & 992]]
        assert (g, z) == start
    assert len(groups) == 180
    words = []
    for g, z in groups.items():
        for t in rows[z]:
            word = ''.join('ATCG'[2*((g >> i) & 1) + ((t >> i) & 1)] for i in range(N))
            assert len(word) == N and set(word) <= set('ACGT')
            assert word.count('C') + word.count('G') == W
            assert sum((c in 'CG') << i for i, c in enumerate(word)) == g
            assert sum((c in 'TG') << i for i, c in enumerate(word)) == t
            words.append(word)
    assert len(words) == len(set(words)) == LOWER
    return sorted(words), groups, masks, low, rows


def check_pairs(words):
    # Bit j represents a comparison against literal string j.
    all_bits = (1 << len(words)) - 1
    different = []
    for column in zip(*words, strict=True):
        flags = {c: bytearray((len(words)+7)//8) for c in 'ACGT'}
        for j, c in enumerate(column):
            flags[c][j//8] |= 1 << (j % 8)
        different.append({c: all_bits ^ int.from_bytes(v, 'little') for c, v in flags.items()})
    assert len(different) == N
    for i, x in enumerate(words):
        one = two = three = 0
        for masks, c in zip(different, x, strict=True):
            delta = masks[c]
            three |= two & delta
            two |= one & delta
            one |= delta
        assert three == all_bits ^ (1 << i)


def histogram(groups, rows):
    freq = Counter((g ^ h, s ^ t) for (g, s), (h, t) in combinations(groups.items(), 2))
    hist = [0] * (N + 1)
    for (u, key), count in freq.items():
        for v in rows[key]:
            hist[(u | v).bit_count()] += count * 64
    for v in rows[0]:
        if v:
            hist[v.bit_count()] += len(groups) * 32
    assert sum(hist) == comb(LOWER, 2) == 66349440 and sum(hist[:D]) == 0
    return hist


def exchange(groups, masks, low, rows):
    # An outside row is indexed by (high mask, low syndrome).
    # Its neighbors have the same relative offsets at every low mask.
    limit = 8
    neighbors = {}
    inverse = defaultdict(list)
    counts = Counter()
    for g in masks:
        swaps = []
        for h, t in groups.items():
            u = g ^ h
            if u.bit_count() == 2:
                b = u & -u
                swaps.extend((h, v, t ^ low[v]) for v in (0, b, u ^ b, u))
        for s in range(16):
            if groups.get(g) == s:
                continue
            offsets = [(h, v) for h, v, y in swaps if y == s]
            if g in groups:
                offsets.extend((g, v) for v in rows[s ^ groups[g]] if v.bit_count() < D)
            d = len(offsets)
            assert d == len(set(offsets)) and d >= 2
            counts[d] += 64
            if d <= limit:
                neighbors[g, s] = offsets
                for h, v in offsets:
                    inverse[h].append((g, s, v))
    assert sum(counts.values()) == 252*1024 - LOWER

    def fit(need, options, budget):
        if need == 0:
            return True
        while len(options) >= need:
            g, t, extra = options.pop()
            if len(extra) > budget:
                continue
            follow = [(h, v, other - extra) for h, v, other in options
                      if ((h ^ g) | (v ^ t)).bit_count() >= D
                      and len(other | extra) <= budget]
            if fit(need-1, follow, budget-len(extra)):
                return True
        return False

    def possible(g, s, offsets):
        # Relative to the outside word at (g, s), look for other outside
        # words that share at least one neighbor with it.
        budget = limit - len(offsets)
        options = {}
        for h, v in offsets:
            shared = False
            for p, q, w in inverse[h]:
                t = v ^ w
                if (p, q) not in neighbors or ((g ^ p) | t).bit_count() < D:
                    continue
                assert q == s ^ low[t]
                extra = frozenset((a, b ^ t) for a, b in neighbors[p, q]
                                  if (a, b ^ t) not in offsets)
                if len(extra) <= budget:
                    options[p, t] = extra
                    shared = True
            if not shared:
                return False
        return fit(len(offsets), [(p, t, e) for (p, t), e in options.items()], budget)

    sizes = [len(neighbors)]
    while neighbors:
        drop = [x for x, row in neighbors.items() if not possible(*x, row)]
        assert drop, sizes
        for x in drop:
            del neighbors[x]
        sizes.append(len(neighbors))
    return dict(limit=limit, outside_degrees=dict(sorted(counts.items())), surviving_rows=sizes)


WEIGHTS = {
    (0, 0, 2): 25200,
    (0, 0, 3): 5250,
    (0, 0, 4): 675,
    (0, 1, 0): 1982400,
    (0, 1, 1): 922560,
    (0, 1, 2): 212220,
    (0, 1, 3): 40880,
    (0, 1, 4): 10010,
    (0, 2, 0): 7576200,
    (0, 2, 1): 2628360,
    (0, 2, 2): 506700,
    (0, 2, 3): 60060,
    (0, 3, 0): 24422400,
    (0, 3, 1): 8303040,
    (0, 3, 2): 1441440,
    (0, 4, 0): 49896000,
    (1, 0, 0): 2380800,
    (1, 0, 1): 1081920,
    (1, 0, 2): 257040,
    (1, 0, 3): 54160,
    (1, 0, 4): 15820,
    (1, 1, 0): 6467904,
    (1, 1, 1): 2376108,
    (1, 1, 2): 520320,
    (1, 1, 3): 106512,
    (1, 1, 4): 31206,
    (1, 2, 0): 14071104,
    (1, 2, 1): 4767552,
    (1, 2, 2): 972048,
    (1, 2, 3): 171024,
    (1, 3, 0): 29054592,
    (1, 3, 1): 9087120,
    (1, 3, 2): 1067472,
    (1, 4, 0): 53222400,
    (1, 4, 1): 3326400,
    (2, 0, 0): 8694000,
    (2, 0, 1): 3150000,
    (2, 0, 2): 693000,
    (2, 0, 3): 147000,
    (2, 1, 0): 13953600,
    (2, 1, 1): 4708800,
    (2, 1, 2): 949200,
    (2, 1, 3): 159600,
    (2, 2, 0): 21772800,
    (2, 2, 1): 6804000,
    (2, 2, 2): 1096200,
    (2, 3, 0): 34473600,
    (2, 3, 1): 9374400,
    (2, 4, 0): 49896000,
    (2, 5, 0): 16632000,
    (3, 0, 0): 23040000,
    (3, 0, 1): 7473600,
    (3, 0, 2): 957600,
    (3, 1, 0): 29332800,
    (3, 1, 1): 9261000,
    (3, 1, 2): 1171800,
    (3, 2, 0): 34473600,
    (3, 2, 1): 9374400,
    (3, 3, 0): 46872000,
    (3, 3, 1): 12474000,
    (3, 4, 0): 55440000,
    (3, 4, 1): 5544000,
    (3, 5, 0): 83160000,
    (4, 0, 0): 49896000,
    (4, 1, 0): 53222400,
    (4, 1, 1): 3326400,
    (4, 2, 0): 49896000,
    (4, 3, 0): 60984000,
    (4, 3, 1): 11088000,
    (4, 4, 0): 66528000,
    (4, 4, 1): 16632000,
    (4, 5, 0): 133056000,
    (5, 2, 0): 66528000,
    (5, 3, 0): 83160000,
    (5, 4, 0): 166320000,
    (5, 5, 0): 199584000,
    (1, 3, 0, 2): 66769920,
    (3, 3, 0, 0): 193536000,
}


def sign_sum(u, a, j):
    return sum((-1) ** i * comb(j, i) * comb(u - j, a - i) for i in range(a + 1))


def entry(key, r, j, t):
    u = W - r
    a, b, ell = key[:3]
    if a > u or b > u:
        return 0
    if len(key) == 4:
        return comb(u - j, a) * comb(u - t, b) * comb(u - a, ell) * comb(u - b, key[3])
    pairs = sum(
        (-1) ** i
        * comb(ell, i)
        * perm(r, i) ** 2
        * perm(u - a, ell - i)
        * perm(u - b, ell - i)
        for i in range(ell + 1)
    )
    return sign_sum(u, a, j) * sign_sum(u, b, t) * pairs


def upper():
    m = UPPER + 1
    floor = 0
    bins = []
    assert len(WEIGHTS) == 78
    for key, c in WEIGHTS.items():
        assert type(c) is int and c > 0
        assert all(type(x) is int and 0 <= x <= W for x in key)
        assert len(key) in (3, 4) and sum(key)
        if len(key) == 3:
            a, b, ell = key
            assert max(a, b) + ell <= W
            continue
        a, b, p, q = key
        assert a + p <= W and b + q <= W
        count = (
            comb(N, a)
            * comb(N - a, b)
            * comb(N - a - b, p)
            * comb(N - a - b - p, q)
            * 2 ** (a + b)
        )
        hits = comb(W, a) * comb(W, b) * comb(W - a, p) * comb(W - b, q)
        assert hits == entry(key, 0, 0, 0)
        k, s = divmod(m * hits, count)
        minimum = (count - s) * k * k + s * (k + 1) ** 2
        bins.append([list(key), count, hits, k, s, minimum])
        floor += c * minimum

    def score(r, j, t):
        return sum(c * entry(key, r, j, t) for key, c in WEIGHTS.items())

    diag = score(0, 0, 0)
    scores = []
    for r in range(W + 1):
        for j in range(W - r + 1):
            for t in range(W - r + 1):
                if 2 * r + j + t >= D:
                    scores.append(score(r, j, t))
    cap = m * diag + m * (m - 1) * max(scores)
    assert len(bins) == 2 and floor > cap
    assert len(scores) == 84 and max(scores) == 900000
    assert diag == 127734660000 and floor - cap == 29085552000
    return {
        "excluded": m,
        "types": len(scores),
        "diagonal": diag,
        "max_off": max(scores),
        "patterns": bins,
        "floor": floor,
        "ceiling": cap,
        "gap": floor - cap,
    }


def main():
    words, groups, masks, low, rows = witness()
    check_pairs(words)
    result = {
        "problem": "dna-codes-constant-gc-content",
        "table": "GC",
        "variant": "ordinary-gc",
        "n": N, "d": D, "w": W,
        "size": len(words),
        "words": words,
        "unordered_distances": histogram(groups, rows),
        "exchange": exchange(groups, masks, low, rows),
        "dual": upper(),
    }
    line = json.dumps(result, separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(UPPER)]})
    assert line.isascii() and len(line) + len(claim) + 2 < 950000
    print(line)
    print(claim)


if __name__ == "__main__":
    main()
