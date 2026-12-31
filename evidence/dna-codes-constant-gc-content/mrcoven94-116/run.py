"""Ordinary GC, length 11. Exact integer certificates for one cell."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from itertools import combinations
from math import comb, perm

N, D, W = 11, 3, 5
LOWER, UPPER = 39552, 61255
B = (5, 11, 1, 3, 6, 10, 9, 14, 2, 15, 8)
A = (12, 13, 0, 9, 15)
# Indexed by the first six bits of the GC mask. Negative means omit.
C = (
    14, -1,  4,  5, -1, 12, 15, -1,  5,  4, -1, 14, 14, -1,  4,  5,
    -1, 15, 12, -1,  0,  4, -1, 14, 13, -1,  7,  6, -1, 15, 12, -1,
     0,  1, -1, 11, 11, -1,  1,  0, -1, 10,  9, -1,  0,  1, -1, 11,
     8, -1,  2,  3, -1, 10,  9, -1,  3,  2, -1,  8,  8, -1,  2, -1,
)


def sums(labels):
    out = [0]
    for x in labels:
        out += [v ^ x for v in out]
    return out


def witness():
    assert (N, D, W) == (11, 3, 5)
    assert len(B) == len(set(B)) == 11 and min(B) > 0 and max(B) < 16
    assert len(C) == 64 and len(A) == 5
    high, low = sums(A), sums(B)
    rows = [[] for _ in range(16)]
    for t, s in enumerate(low):
        rows[s].append(t)
    assert all(len(row) == 128 for row in rows)
    masks = [g for g in range(2048) if g.bit_count() == W]
    groups = {g: C[g & 63] ^ high[g >> 6] for g in masks if C[g & 63] >= 0}
    assert len(groups) == 309
    words = []
    for g, s in groups.items():
        for t in rows[s]:
            x = ''.join('ATCG'[2*((g >> i) & 1) + ((t >> i) & 1)] for i in range(N))
            assert len(x) == 11 and set(x) <= set('ACGT')
            assert x.count('C') + x.count('G') == 5
            words.append(x)
    assert len(set(words)) == len(words) == LOWER
    words.sort()
    return words, groups, masks, low, rows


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
    hist = [0] * 12
    for (u, key), count in freq.items():
        for v in rows[key]:
            hist[(u | v).bit_count()] += count * 128
    for v in rows[0]:
        if v:
            hist[v.bit_count()] += len(groups) * 64
    assert sum(hist) == comb(LOWER, 2) == 782160576 and sum(hist[:D]) == 0
    return hist


def exchange(groups, masks, low, rows):
    # An outside row is indexed by (high mask, low syndrome).
    # Its neighbors have the same relative offsets at every low mask.
    limit = 9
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
            counts[d] += 128
            if d <= limit:
                neighbors[g, s] = offsets
                for h, v in offsets:
                    inverse[h].append((g, s, v))
    assert sum(counts.values()) == 462*2048 - LOWER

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
        assert drop
        for x in drop:
            del neighbors[x]
        sizes.append(len(neighbors))
    assert sizes == [4644, 45, 9, 0]
    return dict(limit=limit, outside_degrees=dict(sorted(counts.items())), surviving_rows=sizes)


PSD = {
    (0, 0, 2): 2442475279927,
    (0, 0, 3): 482464252825,
    (0, 0, 4): 59365718609,
    (0, 1, 0): 261815479591476,
    (0, 1, 1): 98866804081433,
    (0, 1, 2): 19228034227729,
    (0, 1, 3): 2929044086284,
    (0, 1, 4): 435823806375,
    (0, 1, 5): 84212720127,
    (0, 2, 0): 920509605440917,
    (0, 2, 1): 279323715139283,
    (0, 2, 2): 47719049120568,
    (0, 2, 3): 5802594608824,
    (0, 2, 4): 33717461994,
    (0, 3, 0): 2474155033430038,
    (0, 3, 1): 733817972378477,
    (0, 3, 2): 120871308625309,
    (0, 3, 3): 6143344237080,
    (0, 4, 0): 5628581888434096,
    (0, 4, 1): 1521127651838453,
    (0, 5, 0): 12015679719628378,
    (0, 6, 0): 102,
    (1, 0, 0): 278305656367753,
    (1, 0, 1): 114541601470940,
    (1, 0, 2): 24207939875839,
    (1, 0, 3): 4194449034668,
    (1, 0, 4): 841005675374,
    (1, 1, 0): 892175560237250,
    (1, 1, 1): 287937477994248,
    (1, 1, 2): 54505159503372,
    (1, 1, 3): 8736783839675,
    (1, 1, 4): 1559841338260,
    (1, 2, 0): 1929665357555834,
    (1, 2, 1): 586104409858838,
    (1, 2, 2): 105609722998966,
    (1, 2, 3): 15024358619207,
    (1, 2, 4): 1552492453121,
    (1, 3, 0): 3718716064640280,
    (1, 3, 1): 1091397851810898,
    (1, 3, 2): 173116165652806,
    (1, 3, 3): 3564371162311,
    (1, 4, 0): 7266487496750956,
    (1, 4, 1): 2050554564346957,
    (1, 4, 2): 119950510429286,
    (1, 5, 0): 12015679719628264,
    (1, 6, 0): 9994488969374238,
    (2, 0, 0): 1244455307160970,
    (2, 0, 1): 417398176520037,
    (2, 0, 2): 82456017463921,
    (2, 0, 3): 12674676310606,
    (2, 1, 0): 2351569247013684,
    (2, 1, 1): 754184420136975,
    (2, 1, 2): 148923561776416,
    (2, 1, 3): 25698824714774,
    (2, 2, 0): 3588103075724164,
    (2, 2, 1): 1072635246204526,
    (2, 2, 2): 178748454820239,
    (2, 2, 3): 10259173150334,
    (2, 3, 0): 5838768624138694,
    (2, 3, 1): 1735862353101793,
    (2, 3, 2): 271777570938262,
    (2, 4, 0): 8791872081647169,
    (2, 4, 1): 2311950200141724,
    (2, 5, 0): 13579787943621766,
    (2, 5, 1): 1564108223993406,
    (2, 6, 0): 13880651948706420,
    (3, 0, 0): 4029409908888459,
    (3, 0, 1): 1305652465993837,
    (3, 0, 2): 184317809041808,
    (3, 1, 0): 5403015050721423,
    (3, 1, 1): 1665050882320935,
    (3, 1, 2): 200314939910653,
    (3, 2, 0): 6928037343442473,
    (3, 2, 1): 2013562801722958,
    (3, 2, 2): 167571286132406,
    (3, 3, 0): 8605696526240447,
    (3, 3, 1): 2265406311290049,
    (3, 4, 0): 11559751000708632,
    (3, 4, 1): 3003919929907101,
    (3, 5, 0): 13479499941926952,
    (3, 5, 1): 1463820222298536,
    (3, 6, 0): 24031359439256888,
    (4, 0, 0): 10261892561575236,
    (4, 0, 1): 573407284530955,
    (4, 1, 0): 12168751493511162,
    (4, 1, 1): 1549388439433180,
    (4, 2, 0): 11317521386853170,
    (4, 3, 0): 12812680881267578,
    (4, 3, 1): 1029720605897632,
    (4, 4, 0): 12598550555278004,
    (4, 4, 1): 582870835649689,
    (4, 5, 0): 14833067462768926,
    (4, 5, 1): 2817387743140550,
    (4, 6, 0): 22904404342000792,
    (5, 4, 0): 7624219052732798,
    (5, 5, 0): 7624219052732948,
    (5, 6, 0): 22872657158198452,
}


OCC = {
    (3, 4, 0, 0): 58358876021725680,
    (4, 3, 0, 0): 29788088865075396,
}


def kraw(u, a, j):
    return sum((-1)**i * comb(j, i) * comb(u-j, a-i) for i in range(a+1))


def score(r, j, t):
    u, v = W-r, N-W-r
    value = 0
    for (a, b, ell), weight in PSD.items():
        if a > u or b > v:
            continue
        contrast = sum((-1)**i * comb(ell, i) * perm(u-a, ell-i)
                       * perm(v-b, ell-i) * perm(r, i)**2 for i in range(ell+1))
        value += weight * kraw(u, a, j) * kraw(v, b, t) * contrast
    for (a, b, x, y), weight in OCC.items():
        if a <= u and b <= v:
            value += (weight * comb(u-j, a) * comb(v-t, b)
                      * comb(u-a, x) * comb(v-b, y))
    return value


def upper_bound():
    m = UPPER + 1
    for (a, b, ell), weight in PSD.items():
        assert type(weight) is int and weight > 0
        assert a >= 0 and b >= 0 and 0 <= ell <= min(W-a, N-W-b)
    floor = 0
    for (a, b, x, y), weight in OCC.items():
        assert type(weight) is int and weight > 0
        assert min(a, b, x, y) >= 0 and a+x <= W and b+y <= N-W
        cells = (comb(N, a) * comb(N-a, b) * comb(N-a-b, x)
                 * comb(N-a-b-x, y) * 2**(a+b))
        hits = m * comb(W, a) * comb(N-W, b) * comb(W-a, x) * comb(N-W-b, y)
        q, s = divmod(hits, cells)
        floor += weight * ((cells-s)*q*q + s*(q+1)**2)
    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1) for j in range(W-r+1)
              for t in range(N-W-r+1) if 2*r+j+t >= D]
    off = max(values)
    cap = m*diag + m*(m-1)*off
    assert len(values) == 105 and floor - cap == 29583873870905977344 > 0
    return dict(excluded=m, types=len(values), diagonal=diag, max_off=off,
                floor=floor, ceiling=cap, gap=floor-cap)


def main():
    words, groups, masks, low, rows = witness()
    check_pairs(words)
    hist = histogram(groups, rows)
    local = exchange(groups, masks, low, rows)
    dual = upper_bound()
    data = dict(problem="dna-codes-constant-gc-content", table="GC",
                variant="ordinary-gc", n=N, d=D, w=W, size=len(words),
                words=words, unordered_distances=hist, exchange=local, dual=dual)
    record = json.dumps(data, separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(dual["excluded"]-1)]})
    assert record.isascii() and len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
