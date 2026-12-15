"""Exact ordinary constant-GC certificates for (11, 7, 5)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from itertools import combinations
from math import comb, perm

N, D, W = 11, 7, 5
LOWER, UPPER = 84, 275
SEEDS = ('GATCTGGTTAG', 'GCGTCTTTAAC', 'GGAGGTCATAT', 'CGTGGGATAAA', 'GACTGACTGAA')
FLIP = dict(zip('ACGT', 'TGCA', strict=True))


def pack(word):
    return sum((int(c in 'GC') + 2048 * int(c in 'TG')) << i
               for i, c in enumerate(word))


def distance(x, y):
    delta = x ^ y
    return ((delta | (delta >> 11)) & 2047).bit_count()


def step(x):
    # Rotate two ten-bit blocks, keep the two final bits, toggle the sign at 0.
    g, t = x & 2047, x >> 11
    g = (g & 1024) | ((g << 1) & 1023) | ((g >> 9) & 1)
    t = (t & 1024) | ((t << 1) & 1023) | ((t >> 9) & 1)
    return g | ((t ^ 1) << 11)


def witness():
    assert (N, D, W, LOWER, UPPER) == (11, 7, 5, 84, 275)
    words = []
    for seed, period in zip(SEEDS, (20, 20, 20, 20, 4), strict=True):
        x = seed
        for _ in range(period):
            assert len(x) == 11 and set(x) <= set('ACGT')
            assert x.count('G') + x.count('C') == 5
            words.append(x)
            y = FLIP[x[9]] + x[:9] + x[10]
            assert step(pack(x)) == pack(y)
            x = y
        assert x == seed
    words.sort()
    assert len(words) == len(set(words)) == LOWER
    hist = [0] * 12
    for x, y in combinations(words, 2):
        d = sum(a != b for a, b in zip(x, y, strict=True))
        assert d == distance(pack(x), pack(y)) and d >= 7
        hist[d] += 1
    assert sum(hist) == comb(84, 2) == 3486
    assert hist[7:] == [1020, 1220, 580, 426, 240]
    return words, hist


def family_bound(code):
    # Representatives of all orbits, including internally invalid ones.
    seen = bytearray(1 << 22)
    full, rest = [], []
    for g in range(2048):
        if g.bit_count() != W:
            continue
        for x in range(g, 1 << 22, 2048):
            if seen[x]:
                continue
            row = []
            y = x
            while not seen[y]:
                seen[y] = 1
                row.append(y)
                y = step(y)
            assert y == x and 20 % len(row) == 0
            if len(row) == 20 and all(distance(x, t) >= D for t in row[1:]):
                full.append(row)
            else:
                rest.append(row)
    rows = full + rest
    n = len(full)
    assert (n, len(rows)) == (5040, 47312)
    assert sum(map(len, rows)) == comb(N, W) * 2**N
    assert all(sum(x in code for x in row) == 20 for row in full if row[0] in code)
    assert sum(row[0] in code for row in full) == 4
    columns = [[bytearray((len(rows)+7)//8) for j in range(4)] for i in range(N)]
    for i, row in enumerate(rows):
        x = row[0]
        for j, col in enumerate(columns):
            col[((x >> j) & 1) + 2*((x >> (11+j)) & 1)][i//8] |= 1 << (i%8)
    masks = [[int.from_bytes(v, "little") for v in col] for col in columns]
    def filter_rows(row, cols, length):
        good = (1 << length)-1
        for x in row:
            a = b = c = d = e = 0
            for j, col in enumerate(cols):
                hit = col[((x >> j) & 1) + 2*((x >> (11+j)) & 1)]
                e |= d & hit
                d |= c & hit
                c |= b & hit
                b |= a & hit
                a |= hit
            good &= ~e
        return good

    small = [[v & ((1 << n)-1) for v in col] for col in masks]
    earlier = [filter_rows(row, small, i) for i, row in enumerate(full)]
    cores = set()
    def visit(bits, core):
        if len(core) == 4:
            cores.add(core)
            return
        while bits.bit_count() >= 4-len(core):
            i = bits.bit_length()-1
            bits ^= 1 << i
            visit(bits & earlier[i], core + (i,))

    visit((1 << n)-1, ())
    assert len(cores) == 27072

    # Signed permutations of the first ten places, a GC flip there,
    # and separate C/G and A/T swaps at the last place.
    owner = {x: i for i, row in enumerate(full) for x in row}
    def move(x, op):
        g, t = x & 2047, x >> 11
        if op == 0:
            return x ^ ((g & 1023) << 11)
        if op in (1, 2):
            return x ^ ((1 << 21) if 1 + (g >> 10) == op else 0)
        assert op in (3, 19)
        y = x & (1024 | (1 << 21))
        for i in range(10):
            flip, j = divmod(op*i, 10)
            y |= (((x >> i) & 2049) ^ ((flip & 1) << 11)) << j
        return y

    actions = []
    for op in (0, 1, 2, 3, 19):
        action = [owner[move(row[0], op)] for row in full]
        assert sorted(action) == list(range(n))
        for i, row in enumerate(full):
            assert all(owner[move(x, op)] == action[i] for x in row)
        actions.append(action)
    compatible = {}
    def residual(i):
        if i not in compatible:
            compatible[i] = filter_rows(full[i], masks, len(rows))
        return compatible[i]

    counts, optimal = Counter(), Counter()
    def complete(core, multiplicity):
        u, v, w, z = core
        bits = residual(u) & residual(v) & residual(w) & residual(z)
        extra = []
        while bits:
            i = bits.bit_length()-1
            assert i >= n
            bits ^= 1 << i
            extra.extend(rows[i])
        counts[len(extra)] += multiplicity
        if not extra:
            return
        assert len(extra) in (4, 8)
        base = [x for i in core for x in rows[i]]
        for sub in combinations(extra, 5):
            assert any(distance(x, y) < D for x, y in combinations(sub, 2))
        for sub in combinations(extra, 4):
            if all(distance(x, y) >= D for x, y in combinations(sub, 2)):
                pairs = sum(distance(x, y) == D for x, y in combinations(base + list(sub), 2))
                optimal[pairs] += multiplicity

    classes = 0
    for core in sorted(cores):
        if core not in cores:
            continue
        block = {core}
        queue = [core]
        for member in queue:
            for action in actions:
                nxt = tuple(sorted((action[i] for i in member), reverse=True))
                if nxt not in block:
                    block.add(nxt)
                    queue.append(nxt)
        assert block <= cores
        cores.difference_update(block)
        classes += 1
        complete(core, len(block))
    assert not cores
    assert sum(optimal.values()) == 2560 and optimal[1020] == 64
    assert counts == {0: 25472, 4: 1536, 8: 64}
    assert min(optimal) == sum(distance(x, y) == D for x, y in combinations(code, 2))
    return dict(full_orbits=n, symmetry_classes=classes, cores=sum(counts.values()), residual_sizes=counts,
                maximum=84, completions=sum(optimal.values()), pairs_at_seven=optimal)


PSD = {
    (0, 0, 2): 36,
    (0, 0, 3): 7,
    (0, 1, 0): 840,
    (0, 1, 1): 360,
    (0, 1, 2): 78,
    (0, 2, 0): 80,
    (0, 2, 1): 464,
    (1, 0, 0): 2448,
    (1, 0, 1): 513,
    (1, 0, 2): 69,
    (1, 1, 0): 5200,
    (1, 1, 1): 784,
    (1, 2, 0): 4176,
    (2, 0, 1): 320,
    (2, 1, 0): 2880,
}

OCC = {
    (0, 3, 0, 0): 34560,
    (1, 2, 0, 0): 1152,
    (2, 1, 0, 0): 11520,
    (3, 0, 0, 0): 34560,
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
    assert len(values) == 63
    assert (diag, off) == (3641040, 12240)
    assert floor - cap == 3836160 > 0
    return dict(excluded=m, types=len(values), diagonal=diag, max_off=off,
                floor=floor, ceiling=cap, gap=floor-cap)


def main():
    words, hist = witness()
    code = list(map(pack, words))
    family = family_bound(set(code))
    dual = upper_bound()
    data = dict(problem="dna-codes-constant-gc-content", table="GC",
                variant="ordinary-gc", n=N, d=D, w=W, size=len(words),
                words=words, unordered_distances=hist, dual=dual,
                four_orbit_cores=family)
    record = json.dumps(data, separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(dual["excluded"]-1)]})
    assert record.isascii() and len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
