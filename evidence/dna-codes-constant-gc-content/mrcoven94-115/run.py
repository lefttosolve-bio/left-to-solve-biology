"""Ordinary constant GC at length 12, distance 5, weight 6."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from itertools import combinations
from math import comb, perm

N, D, W = 12, 5, 6
A = (275, 269, 543, 1059, 1236, 732, 1258, 693, 390, 256, 512, 1024)
B = (169, 210, 228, 248, 1, 2, 4, 8, 16, 32, 64, 128)
BLOCKS = ((0, 1, 8, 9), (2, 5, 7, 10), (3, 4, 6, 11))
EXTRA = {1198: 222, 1443: 218, 1811: 121, 2284: 138, 2652: 41, 2897: 45}
MASKS = range(1 << N)
LAYER = [g for g in MASKS if g.bit_count() == W]


def sums(labels):
    row = [0]
    for label in labels:
        row += [s ^ label for s in row]
    return row


def witness(high, low):
    assert (N, D, W) == (12, 5, 6)
    assert sorted(sum(BLOCKS, ())) == list(range(N))
    for i, block in enumerate(BLOCKS):
        assert len(block) == 4 and all(A[j] >> 8 == 1 << i for j in block)
    fibers = defaultdict(list)
    for t, z in enumerate(low):
        fibers[z].append(t)
    assert set(fibers) == set(range(256))
    assert all(len(row) == 16 for row in fibers.values())
    parent = [(g, t) for g in MASKS if high[g] < 256 for t in fibers[high[g]]]
    assert len(parent) == 8192
    assert min((g | t).bit_count() for g, t in parent if g or t) == 5
    rows = {g: high[g] for g in LAYER if high[g] < 256}
    assert len(LAYER) == 924 and len(rows) == 252
    assert not rows.keys() & EXTRA.keys() and set(EXTRA) <= set(LAYER)
    rows.update(EXTRA)

    words, packed = [], []
    for g, z in rows.items():
        for t in fibers[z]:
            word = ''.join('ATCG'[2*((g >> i) & 1) + ((t >> i) & 1)]
                           for i in range(12))
            assert len(word) == 12 and set(word) <= set('ACGT')
            assert word.count('C') + word.count('G') == 6
            # Recover both planes from the literal output.
            p = sum(1 << i for i, c in enumerate(word) if c in 'CG')
            q = sum(1 << i for i, c in enumerate(word) if c in 'TG')
            assert (p, q) == (g, t)
            words.append(word)
            packed.append((p, q))
    assert len(words) == len(set(words)) == 4128
    hist = [0]*13
    for (p, q), (r, s) in combinations(packed, 2):
        d = ((p ^ r) | (q ^ s)).bit_count()
        assert 5 <= d <= 12
        hist[d] += 1
    assert hist[5] and sum(hist) == comb(4128, 2)
    return sorted(words), rows, hist


def conflicts(rows, low):
    # For a GC difference u and a low checksum difference z,
    # list all possible low XORs producing a distance below five.
    short = [defaultdict(list) for _ in MASKS]
    for u in MASKS:
        if u.bit_count() in (0, 2, 4):
            for v in MASKS:
                if (u | v).bit_count() < D:
                    short[u][low[v]].append(v)

    counts, small = Counter(), {}
    for g in LAYER:
        neighbors = [[] for _ in range(256)]
        for h, x in rows.items():
            for delta, vs in short[g ^ h].items():
                neighbors[x ^ delta].extend((h, v) for v in vs)
        for z, group in enumerate(neighbors):
            if rows.get(g) == z:
                assert group == [(g, 0)]
                continue
            counts[len(group)] += 16
            if len(group) <= 7:
                small[g, z] = group
    assert sum(counts.values()) == 924*4096 - 4128 and min(counts) == 3
    return dict(sorted(counts.items())), small


def certify_exchanges(small):
    # A label (h, k, v XOR w) with h < k refers to 16 distinct pairs.
    # For each outside row, match three distinct labels to that row.
    owner, options = {}, {}

    def augment(row, seen):
        for label in options[row]:
            if label not in owner:
                owner[label] = row
                return True
        for label in options[row]:
            if label in seen or owner[label] == row:
                continue
            seen.add(label)
            if augment(owner[label], seen):
                owner[label] = row
                return True
        return False

    for row, group in sorted(small.items(), key=lambda item: len(item[1])):
        options[row] = [(min(h, k), max(h, k), v ^ w)
                        for (h, v), (k, w) in combinations(group, 2) if h != k]
        for _ in range(3):
            assert augment(row, set())
    assert len(owner) == 3*len(small) == 20538
    assert Counter(owner.values()) == {row: 3 for row in small}
    for (h, k, delta), row in owner.items():
        assert h < k and any(a == h and b == k and v ^ w == delta
                             for a, v in small[row] for b, w in small[row])
    assert all(comb(r, 2) <= 3*r for r in range(8))
    return len(owner)


UPPER = 14465
PSD = {
    (0, 0, 2): 96181121781,
    (0, 0, 3): 19951042759,
    (0, 0, 4): 3113953016,
    (0, 0, 5): 526434069,
    (0, 0, 6): 142477859,
    (1, 0, 0): 9758589323569,
    (1, 0, 1): 3576610308961,
    (1, 0, 2): 677737214144,
    (1, 0, 3): 101815344221,
    (1, 0, 4): 15515606198,
    (1, 0, 5): 3356090786,
    (1, 1, 0): 16403198975423,
    (1, 1, 1): 3767088760011,
    (1, 1, 2): 534154206060,
    (1, 1, 3): 63822803127,
    (1, 1, 4): 7155582264,
    (1, 1, 5): 636524704,
    (2, 0, 0): 20495452008172,
    (2, 0, 1): 5274785048838,
    (2, 0, 2): 798218753175,
    (2, 0, 3): 88615263340,
    (2, 1, 0): 47866679339320,
    (2, 1, 1): 9313417139275,
    (2, 1, 2): 1087466423077,
    (2, 1, 3): 96262447976,
    (2, 2, 0): 28313418443605,
    (2, 2, 1): 4129040189692,
    (2, 2, 2): 262161281885,
    (3, 0, 0): 25958377659632,
    (3, 0, 1): 5809134093832,
    (3, 0, 2): 731217477357,
    (3, 1, 0): 51637568769728,
    (3, 1, 1): 7653618897364,
    (3, 1, 2): 479027814071,
    (3, 2, 0): 53224186298191,
    (3, 2, 1): 4378022505145,
    (3, 2, 3): 383943993108,
    (3, 3, 0): 22811911611718,
    (3, 3, 2): 155670911897,
    (3, 3, 3): 789335123333,
    (4, 0, 0): 13643615270363,
    (4, 0, 1): 2039831744182,
    (4, 1, 0): 34403393590948,
    (4, 2, 0): 37005659164583,
    (4, 2, 2): 4169284489477,
    (4, 3, 0): 42036659836169,
    (4, 3, 2): 5321459763023,
    (4, 4, 0): 35162850512893,
    (4, 4, 1): 875400267191,
    (5, 1, 0): 9020713175126,
    (5, 2, 0): 11946638940482,
    (5, 3, 0): 65326278156963,
    (5, 4, 0): 169159630824567,
    (5, 5, 0): 161126016524623,
    (6, 0, 0): 200545159571974,
    (6, 5, 0): 951029128218104,
    (6, 6, 0): 731239248508645,
}
OCC = {
    (4, 2, 0, 0): 616940913009337,
    (5, 0, 0, 0): 1771322782939002,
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
    # Add the same kernels with the two classes exchanged.
    diag = 2*score(0, 0, 0)
    floor *= 2
    values = [score(r, j, t) + score(r, t, j) for r in range(W+1) for j in range(W-r+1)
              for t in range(N-W-r+1) if 2*r+j+t >= D]
    off = max(values)
    cap = m*diag + m*(m-1)*off
    assert len(values) == 118 and floor > cap
    return dict(excluded=m, types=len(values), diagonal=diag, max_off=off,
                floor=floor, ceiling=cap, gap=floor-cap)


def main():
    high, low = sums(A), sums(B)
    words, rows, hist = witness(high, low)
    counts, small = conflicts(rows, low)
    labels = certify_exchanges(small)
    dual = upper_bound()
    result = dict(problem="dna-codes-constant-gc-content", table="GC",
                  variant="ordinary-gc", n=N, d=D, w=W, size=len(words),
                  words=words, unordered_distances=hist, outside_counts=counts,
                  matched_labels=labels, dual=dual)
    record = json.dumps(result, separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(UPPER)]})
    assert record.isascii() and len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
