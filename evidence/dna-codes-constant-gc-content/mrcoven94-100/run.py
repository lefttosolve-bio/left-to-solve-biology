"""One ordinary constant-GC cell. All proof arithmetic is integral."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from itertools import product
from math import comb, perm
from operator import ne

N, D, W = 14, 9, 7
FULL = (1 << N) - 1
LOWER, UPPER = 136, 550
GC = (6, 98, 116, 178, 166, 235, 152, 99, 131, 177, 230, 212, 45, 57)
LOW = (80, 48, 54, 71, 120, 127, 95, 155, 124, 67, 88, 91, 5, 14)


def projection_max():
    def halves(first):
        groups = {}
        choices = [(a, b, a ^ b) for a, b in zip(GC, LOW)]
        for columns in product(*choices[first:first+7]):
            key = 0
            row = [0]
            for c in columns:
                key ^= c
                row += [x ^ c for x in row]
            groups.setdefault(key, []).append(row)
        return groups

    # At weight seven the binary character sum depends only on weight.
    K = [sum((-1)**i * comb(j, i) * comb(14-j, 7-i)
             for i in range(8)) for j in range(15)]
    left, right = halves(0), halves(7)
    best = 128
    tested = 0
    for key, rows in left.items():
        for a in rows:
            for b in right.get(key, ()):
                tested += 1
                # One 14-bit dependence mask for each element of the dual.
                index = {}
                for i, h in enumerate(a):
                    index.setdefault(h, []).append(i)
                checks = [i | (j << 7) for j, h in enumerate(b)
                          for i in index.get(h, ())]
                # Put the dual space in binary subset order.
                span = [0]
                for x in checks:
                    if x not in span:
                        span += [y ^ x for y in span]
                assert len(span) == len(checks)
                vals = [K[x.bit_count()] for x in span]
                step = 1
                while step < len(vals):
                    for i in range(0, len(vals), step*2):
                        for j in range(i, i+step):
                            u, v = vals[j], vals[j+step]
                            vals[j], vals[j+step] = u+v, u-v
                    step *= 2
                assert max(vals) % 64 == 0
                best = max(best, max(vals)//64)
    return tested, best


def encode(message, columns):
    return sum(((message & a).bit_count() & 1) << i
               for i, a in enumerate(columns))


def lower_bound():
    assert len(GC) == len(LOW) == N
    assert all(0 < x < 256 for x in GC + LOW)
    assert all(a != b for a, b in zip(GC, LOW))
    code = []
    weights = [0]*15
    for m in range(256):
        g, t = encode(m, GC), encode(m, LOW)
        assert m == 0 or (g | t).bit_count() >= D
        g ^= 1664
        weights[g.bit_count()] += 1
        if g.bit_count() == W:
            code.append((g << N) | t)
    words = sorted("".join("ATCG"[2*((x >> (i+N)) & 1) + ((x >> i) & 1)]
                           for i in range(N)) for x in code)
    assert len(code) == len(words) == len(set(words)) == 136
    hist = [0]*15
    for i, word in enumerate(words):
        assert len(word) == 14 and set(word) <= set("ACGT")
        assert word.count("G") + word.count("C") == 7
        for j in range(i):
            distance = sum(map(ne, word, words[j]))
            assert 9 <= distance <= 14
            hist[distance] += 1
    assert hist[9] and sum(hist) == comb(LOWER, 2) == 9180
    return code, words, weights, hist


def halves():
    # Index the truth tables by (positions in the common class, low bits).
    # Bit t is the answer for the candidate low mask t.
    repeat = ((1 << 16384)-1) // ((1 << 128)-1)
    left, right = {}, {}
    for mask in range(128):
        bits = mask
        while True:
            lo = [0]*7
            hi = [0]*7
            for x in range(128):
                matches = mask.bit_count() - ((x ^ bits) & mask).bit_count()
                k = min(6, matches)
                lo[k] |= 1 << x
                hi[k] |= 1 << (128*x)
            for i in range(5, -1, -1):
                hi[i] |= hi[i+1]
            left[mask, bits] = [v*repeat for v in lo]
            right[mask, bits] = [v*((1 << 128)-1) for v in reversed(hi)]
            if not bits:
                break
            bits = (bits-1) & mask
    return left, right


def coverage(code):
    # Fixed-point-free translation exchanging complementary GC supports.
    selected = set(code)
    flip, = [x ^ code[0] for x in code if (x ^ code[0]) >> N == FULL
             and all(y ^ x ^ code[0] in selected for y in code)]
    left, right = halves()
    small = {}
    all_bits = (1 << 16384)-1
    checked = 0
    for g in range(1 << 13):
        if g.bit_count() != W:
            continue
        checked += 1
        # Binary addition in parallel, saturating at seven.
        ones = twos = fours = 0
        for x in code:
            common = FULL ^ g ^ (x >> N)
            if common.bit_count() < 6:
                continue
            v = x & common
            a = left[common & 127, v & 127]
            b = right[common >> 7, v >> 7]
            hits = ((a[0] & b[0]) | (a[1] & b[1]) | (a[2] & b[2])
                    | (a[3] & b[3]) | (a[4] & b[4]) | (a[5] & b[5])
                    | (a[6] & b[6]))
            carry = ones & hits
            high = twos & carry
            overflow = fours & high
            ones = (ones ^ hits) | overflow
            twos = (twos ^ carry) | overflow
            fours |= high
        candidates = all_bits ^ (ones & twos & fours)
        while candidates:
            bit = candidates & -candidates
            candidates -= bit
            x = (g << N) | (bit.bit_length()-1)
            if x in selected:
                continue
            for z in (x, x ^ flip):
                neighbors = 0
                for i, y in enumerate(code):
                    diff = z ^ y
                    if ((diff | (diff >> N)) & FULL).bit_count() < D:
                        neighbors |= 1 << i
                assert 3 <= neighbors.bit_count() <= 6
                small[z] = neighbors
    assert 2*checked == comb(N, W)
    return small


def exchanges(small):
    sets = Counter(small.values())
    by_size = {k: [s for s in sets if s.bit_count() == k] for k in range(3, 7)}
    unions = {k: set(rows) for k, rows in by_size.items()}
    maxima = []
    for k in range(3, 7):
        best = 0
        for s in unions[k]:
            count = sets[s]
            if k == 6:
                t = (s-1) & s
                while t:
                    count += sets[t]
                    t = (t-1) & s
                best = max(best, count)
                continue
            for j in range(3, 6):
                for t in by_size[j]:
                    u = s | t
                    if u == s and t != s:
                        count += sets[t]
                    elif k < u.bit_count() <= 6:
                        unions[u.bit_count()].add(u)
            best = max(best, count)
        maxima.append(best)
        assert best <= k
    counts = [sum(sets[t] for t in row) for row in by_size.values()]
    assert counts == [28, 190, 1590, 8944]
    assert maxima == [1, 2, 2, 4]
    return dict(degrees_3_to_6=counts, unions=[len(x) for x in unions.values()],
                max_insertions=maxima)


# (GC signs, AT signs, contrasts), including the class-swapped copy.
PSD = {
    (0, 0, 2): 755, (0, 0, 3): 39, (1, 0, 0): 61320,
    (1, 0, 1): 20640, (1, 0, 2): 1170, (1, 1, 0): 123240,
    (1, 1, 1): 8580, (2, 0, 0): 49140, (2, 0, 1): 8580,
    (2, 1, 0): 102960,
}
# (exact GC letters, exact AT letters), also with both orientations.
OCC = {(2, 1): 67392, (3, 0): 891072}


def kraw(u, a, j):
    return sum((-1)**i * comb(j, i) * comb(u-j, a-i) for i in range(a+1))


def kernel(a, b, ell, r, j, t):
    u = W-r
    if u < max(a, b):
        return 0
    signed = sum((-1)**i * comb(ell, i) * perm(u-a, ell-i)
                 * perm(u-b, ell-i) * perm(r, i)**2 for i in range(ell+1))
    return kraw(u, a, j)*kraw(u, b, t)*signed


def score(r, j, t):
    u = W-r
    value = 0
    for x, y in ((j, t), (t, j)):
        for idx, weight in PSD.items():
            value += weight*kernel(*idx, r, x, y)
        for (a, b), weight in OCC.items():
            value += weight*comb(u-x, a)*comb(u-y, b)
    return value


def upper_bound():
    m = UPPER+1
    for (a, b, ell), weight in PSD.items():
        assert type(weight) is int and weight > 0
        assert 0 <= a <= W and 0 <= b <= W and 0 <= ell <= W-max(a, b)
    floor = 0
    for (a, b), weight in OCC.items():
        assert type(weight) is int and weight > 0
        assert 0 <= a <= W and 0 <= b <= W and a+b == 3
        cells = comb(N, a)*comb(N-a, b)*2**(a+b)
        hits = m*comb(W, a)*comb(W, b)
        q, s = divmod(hits, cells)
        floor += 2*weight*((cells-s)*q*q + s*(q+1)**2)
    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1) for j in range(W-r+1)
              for t in range(W-r+1) if 2*r+j+t >= D]
    off = max(values)
    cap = m*diag + m*(m-1)*off
    assert diag == 209219808 and off == 708960
    assert floor > cap and floor-cap == 150950688
    return dict(excluded=m, types=len(values), diagonal=diag, max_off=off,
                floor=floor, ceiling=cap, gap=floor-cap)


def main():
    assert (N, D, W, LOWER, UPPER) == (14, 9, 7, 136, 550)
    code, words, weights, hist = lower_bound()
    tested, best = projection_max()
    assert best == len(words)
    local = exchanges(coverage(code))
    dual = upper_bound()
    result = dict(problem="dna-codes-constant-gc-content", table="GC",
                  variant="ordinary-gc", n=N, d=D, w=W, size=len(words),
                  parent_weights=weights, projections=tested, best_layer=best,
                  unordered_distances=hist, exchanges=local, dual=dual, words=words)
    record = json.dumps(result, separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(dual["excluded"]-1)]})
    assert record.isascii() and len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
