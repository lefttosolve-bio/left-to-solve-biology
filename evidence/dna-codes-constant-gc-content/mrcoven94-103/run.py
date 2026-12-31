"""Ordinary constant GC at (13,7,6). Standalone integer certificates."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter, defaultdict
from itertools import product
from math import comb, perm
from operator import ne

N, D, W = 13, 7, 6
FULL = (1 << N) - 1
LOWER, UPPER = 514, 3682
GC = (24, 183, 569, 93, 527, 1002, 72, 611, 744, 201, 87, 528, 355)
LOW = (44, 110, 295, 166, 266, 383, 140, 466, 404, 78, 169, 304, 689)
DROP = (16, 63, 130, 168, 211, 251, 272, 285, 298, 334, 353, 381, 416, 460)
ADD = ((723, 3262), (1111, 6676), (1307, 63), (1307, 7827),
       (1566, 2723), (1566, 5135), (1678, 572), (1678, 7312),
       (1874, 3620), (1874, 4232), (2262, 2052), (2262, 5800),
       (3462, 2990), (3462, 5378), (3715, 306), (3715, 8094))


def projection_max():
    def halves(first, end):
        groups = {}
        choices = [(a, b, a ^ b) for a, b in zip(GC, LOW)]
        for columns in product(*choices[first:end]):
            key = 0
            row = [0]
            for c in columns:
                key ^= c
                row += [x ^ c for x in row]
            groups.setdefault(key, []).append(row)
        return groups

    # At weight six the binary character sum depends only on weight.
    K = [sum((-1)**i * comb(j, i) * comb(13-j, 6-i)
             for i in range(7)) for j in range(14)]
    left, right = halves(0, 6), halves(6, 13)
    best = 0
    tested = 0
    for key, rows in left.items():
        for a in rows:
            for b in right.get(key, ()):
                tested += 1
                # One 13-bit dependence mask for each element of the dual.
                index = {}
                for i, h in enumerate(a):
                    index.setdefault(h, []).append(i)
                checks = [i | (j << 6) for j, h in enumerate(b)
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
                assert max(vals) % 8 == 0
                best = max(best, max(vals)//8)
    return tested, best


def encode(message, columns):
    return sum(((message & a).bit_count() & 1) << i
               for i, a in enumerate(columns))



def distance(x, y):
    return ((x[0] ^ y[0]) | (x[1] ^ y[1])).bit_count()


def lower_bound():
    assert len(GC) == len(LOW) == N
    assert all(0 < x < 1024 for x in GC + LOW)
    assert all(a != b for a, b in zip(GC, LOW))
    layer = []
    for m in range(1024):
        g, t = encode(m, GC), encode(m, LOW)
        assert m == 0 or (g | t).bit_count() >= D
        g ^= 15
        if g.bit_count() == W:
            layer.append((g, t))
    assert len(set(layer)) == len(layer) == 512
    assert sorted({i for x in ADD for i, y in enumerate(layer)
                   if distance(x, y) < D}) == list(DROP)
    code = [x for i, x in enumerate(layer) if i not in DROP] + list(ADD)
    words = []
    hist = [0] * 14
    for g, t in code:
        assert 0 <= g <= FULL and 0 <= t <= FULL
        x = "".join("ATCG"[2*((g >> i) & 1) + ((t >> i) & 1)] for i in range(N))
        assert len(x) == 13 and set(x) <= set("ACGT")
        assert x.count("C") + x.count("G") == 6
        for y in words:
            d = sum(map(ne, x, y))
            assert 7 <= d <= 13
            hist[d] += 1
        words.append(x)
    assert len(set(words)) == len(words) == LOWER
    assert hist[D:] == [12747, 16834, 28684, 28376, 27646, 14813, 2741]
    assert sum(hist) == comb(LOWER, 2) == 131841
    return code, sorted(words), hist


def halves(width, left):
    # One bit per candidate low mask. A bit is on at every threshold
    # up to the number of matches within this part of the word.
    repeat = ((1 << 8192)-1) // ((1 << 64)-1)
    table = {}
    for mask in range(1 << width):
        v = mask
        while True:
            bins = [0] * 8
            for t in range(1 << width):
                count = mask.bit_count() - ((t ^ v) & mask).bit_count()
                bins[count] |= 1 << (t if left else 64*t)
            for k in range(6, -1, -1):
                bins[k] |= bins[k+1]
            if left:
                table[mask, v] = [z * repeat for z in bins[:7]]
            else:
                table[mask, v] = [z * ((1 << 64)-1) for z in reversed(bins[1:])]
            if not v:
                break
            v = (v-1) & mask
    return table


def coverage(code):
    left, right = halves(6, True), halves(7, False)
    full = (1 << 8192)-1
    selected = set(code)
    small = {}
    total = 0
    for g in range(8192):
        if g.bit_count() != W:
            continue
        total += 8192
        ones = twos = fours = 0
        for h, t in code:
            common = FULL ^ g ^ h
            if common.bit_count() < 7:
                continue
            v = t & common
            a = left[common & 63, v & 63]
            b = right[common >> 6, v >> 6]
            hits = ((a[0] & b[0]) | (a[1] & b[1]) | (a[2] & b[2])
                    | (a[3] & b[3]) | (a[4] & b[4]) | (a[5] & b[5])
                    | (a[6] & b[6]))
            # Independent three-bit counters, saturating at seven.
            carry = ones & hits
            high = twos & carry
            overflow = fours & high
            ones = (ones ^ hits) | overflow
            twos = (twos ^ carry) | overflow
            fours |= high
        candidates = full ^ (twos & fours)
        while candidates:
            bit = candidates & -candidates
            candidates -= bit
            x = (g, bit.bit_length()-1)
            if x in selected:
                continue
            neighbors = sum(1 << i for i, y in enumerate(code) if distance(x, y) < D)
            assert 1 <= neighbors.bit_count() <= 5
            small[x] = neighbors
    assert total == 14057472
    return small


def local(small, limit):
    by_set = defaultdict(list)
    linked = defaultdict(list)
    unions = [set() for _ in range(limit+1)]
    for x, mask in small.items():
        by_set[mask].append(x)
    for mask in by_set:
        size = mask.bit_count()
        unions[size].add(mask)
        if size < limit:
            rem = mask
            while rem:
                bit = rem & -rem
                linked[bit].append(mask)
                rem -= bit

    # Branch on including or excluding each possible first insertion.
    def test(words, k):
        if len(words) <= k:
            return True
        if not k:
            return False
        while len(words) > k:
            x = words.pop()
            compatible = [y for y in words if distance(x, y) >= D]
            if not test(compatible, k-1):
                return False
        return True

    # Any improving exchange has a connected improving component.
    maxima = []
    for k in range(1, limit+1):
        best = 0
        for u in unions[k]:
            freed = []
            v = u
            while v:
                if v in by_set:
                    freed.extend(by_set[v])
                v = (v-1) & u
            best = max(best, len(freed))
            assert test(freed, k)
            if k < limit:
                v = u
                while v:
                    bit = v & -v
                    v -= bit
                    for mask in linked[bit]:
                        z = mask | u
                        j = z.bit_count()
                        if k < j <= limit:
                            unions[j].add(z)
        maxima.append(best)
    degrees = Counter(m.bit_count() for m in small.values())
    counts = [degrees[k] for k in range(1, 6)]
    sizes = [len(u) for u in unions[1:]]
    assert counts == [30, 93, 561, 3244, 14405]
    assert sizes == [28, 91, 641, 4646, 32753]
    assert maxima == [2, 4, 6, 8, 10]
    return dict(degrees_1_to_5=counts, connected_unions=sizes, max_freed=maxima)


PSD = {
    (0, 0, 2): 64222920, (0, 0, 3): 6898864,
    (0, 0, 4): 393849, (0, 0, 5): 6455,
    (0, 1, 0): 906458982, (0, 1, 1): 960487240,
    (0, 1, 2): 140272838, (0, 1, 3): 11438742,
    (0, 1, 4): 591573, (0, 1, 5): 8728,
    (0, 2, 0): 2228533981, (0, 2, 1): 863481491,
    (0, 2, 2): 100206289, (0, 2, 3): 5595400,
    (0, 2, 5): 40317, (0, 3, 0): 3707648082,
    (0, 3, 1): 784077369, (0, 3, 2): 61372152,
    (0, 4, 1): 16108051, (0, 6, 0): 2996903943,
    (0, 7, 0): 42878599542, (1, 0, 0): 8427702680,
    (1, 0, 1): 1636835701, (1, 0, 2): 155451133,
    (1, 0, 3): 8880658, (1, 0, 4): 158549,
    (1, 1, 0): 11123446455, (1, 1, 1): 1758445309,
    (1, 1, 2): 143944668, (1, 1, 3): 6872272,
    (1, 2, 0): 10695782478, (1, 2, 1): 1290770332,
    (1, 2, 2): 67606602, (1, 2, 5): 379803,
    (1, 3, 0): 6423138662, (1, 3, 1): 442738234,
    (1, 3, 4): 1147002, (1, 4, 0): 3576739294,
    (1, 5, 1): 46534128, (2, 0, 0): 12429484466,
    (2, 0, 1): 1558224541, (2, 0, 2): 86820196,
    (2, 1, 0): 12760114128, (2, 1, 1): 1355981161,
    (2, 1, 2): 60408256, (2, 1, 4): 411103,
    (2, 2, 0): 7692093092, (2, 2, 1): 480755818,
    (2, 3, 0): 3924796645, (2, 3, 3): 6813883,
    (2, 4, 2): 100696207, (2, 5, 0): 275494418,
    (3, 0, 0): 10211858918, (3, 0, 1): 758926364,
    (3, 1, 0): 6344796126, (3, 1, 1): 276696104,
    (3, 2, 0): 3448614103, (3, 3, 2): 60104733,
    (3, 5, 0): 1581142307, (4, 1, 0): 539270897,
    (4, 2, 1): 307539779, (4, 4, 0): 463077453,
    (4, 5, 2): 1109904279, (5, 0, 1): 3387617928,
    (5, 6, 0): 18792225507, (6, 7, 0): 134918243718,
}


OCC = {
    (0, 5, 0, 0): 46899469535, (1, 4, 0, 0): 89446378764,
    (3, 0, 2, 0): 34291976424, (3, 2, 0, 0): 25915220884,
    (4, 1, 0, 0): 16443938626,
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
    assert len(values) == 118 and floor > cap
    assert floor-cap == 53531642698315
    return dict(excluded=m, types=len(values), diagonal=diag, max_off=off,
                floor=floor, ceiling=cap, gap=floor-cap)


def main():
    assert (N, D, W, LOWER, UPPER) == (13, 7, 6, 514, 3682)
    code, words, hist = lower_bound()
    tested, best = projection_max()
    assert (tested, best) == (1500, 512)
    dual = upper_bound()
    exchanges = local(coverage(code), 5)
    result = dict(problem="dna-codes-constant-gc-content", table="GC",
                  variant="ordinary-gc", n=N, d=D, w=W, size=len(words),
                  projections=tested, best_layer=best, unordered_distances=hist,
                  exchanges=exchanges, dual=dual, words=words)
    record = json.dumps(result, separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(dual["excluded"]-1)]})
    assert record.isascii() and len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
