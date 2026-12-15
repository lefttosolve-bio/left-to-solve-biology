"""A4^GC(12,9,6) = 44. Integer witness and matching dual certificate."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from itertools import combinations, product
from math import comb

N, D, W = 12, 9, 6
LETTERS = "ATCG"
POSITIONS = range(N)
PAIRS = tuple(combinations(POSITIONS, 2))
FULL = (1 << N) - 1


def matrix():
    # First bit plane from the nonzero squares modulo 11.
    squares = {x*x % 11 for x in range(1, 11)}
    high = [2047 ^ sum(1 << ((x+i) % 11) for x in squares) for i in range(11)]

    def extend(low):
        i = len(low)
        if i == 11:
            return low
        for t in range(2048):
            if t.bit_count() != 6 or (t ^ high[i]).bit_count() != 6:
                continue
            if all((t ^ b).bit_count() == (t ^ b ^ high[i] ^ high[j]).bit_count() == 6
                   for j, b in enumerate(low)):
                result = extend(low + [t])
                if result is not None:
                    return result
        return None

    low = extend([])
    assert low is not None and len(low) == 11
    rows = list(zip(high, low))
    # Including the zero row, each difference contains each symbol three times.
    for (a, b), (c, d) in combinations([(0, 0)] + rows, 2):
        diff = Counter((2*((a ^ c) >> i & 1) + ((b ^ d) >> i & 1)) for i in POSITIONS)
        assert diff == {0: 3, 1: 3, 2: 3, 3: 3}
    return rows


def witness():
    words = []
    for a, b in matrix():
        for p, q in product((0, FULL), repeat=2):
            g, t = a ^ p, b ^ q
            x = "".join(LETTERS[2*((g >> i) & 1) + ((t >> i) & 1)] for i in POSITIONS)
            assert len(x) == 12 and set(x) <= set("ACGT")
            assert x.count("G") + x.count("C") == 6
            words.append(x)
    assert len(words) == len(set(words)) == 44
    distances = [0] * 13
    for x, y in combinations(words, 2):
        h = sum(x[i] != y[i] for i in POSITIONS)
        assert 9 <= h <= 12
        distances[h] += 1
    assert distances[9:] == [880, 0, 0, 66]
    assert sum(distances) == comb(44, 2) == 946
    return sorted(words), distances


# Order: two class contrasts, one GC sign, one AT sign, each sign
# with one contrast, then both signs. Last three are exact pair patterns.
PSD = (1, 30, 30, 10, 10, 110)
OCC = (660, 660, 220)


def kernels(r, j, t):
    u = W - r
    g, a = u - 2*j, u - 2*t
    contrast = u*(u-1) - r*r
    double = (u*(u-1))**2 - 2*(u*r)**2 + (r*(r-1))**2
    return (double, g, a, g*contrast, a*contrast, g*a,
            comb(u-j, 2), comb(u-t, 2), (u-j)*(u-t))


def direct(r, j, t):
    # Products of features on a canonical word pair of this type.
    u = W - r
    x = "C"*6 + "A"*6
    y = "G"*j + "C"*(u-j) + "A"*r + "T"*t + "A"*(u-t) + "C"*r
    assert len(x) == len(y) == N
    assert sum(c != d for c, d in zip(x, y)) == 2*r+j+t
    X = [int(c in "CG") for c in x]
    Y = [int(c in "CG") for c in y]
    signs = [[(1 if x[i] == y[i] else -1) if X[i] == Y[i] == z else 0
              for i in POSITIONS] for z in (1, 0)]
    edges = [(i, k, (X[i]-X[k])*(Y[i]-Y[k])) for i, k in PAIRS]
    double = sum(v*w for i, k, v in edges for p, q, w in edges
                 if i != p and i != q and k != p and k != q)
    along = [sum(s[p]*v for i, k, v in edges for p in POSITIONS if p != i and p != k)
             for s in signs]
    cross = sum(signs[0][i]*signs[1][k] for i in POSITIONS for k in POSITIONS if i != k)
    occ = Counter(X[i]+X[k] for i, k in PAIRS if x[i] == y[i] and x[k] == y[k])
    return (double, *map(sum, signs), *along, cross, occ[2], occ[0], occ[1])


def scores():
    weights = PSD + OCC
    assert all(type(w) is int and w > 0 for w in weights)
    allowed = Counter()
    for r in range(7):
        for j, t in product(range(7-r), repeat=2):
            values = kernels(r, j, t)
            assert values == direct(r, j, t)
            score = sum(w*v for w, v in zip(weights, values, strict=True))
            h = 2*r+j+t
            assert score == 900 + 330*(h-9)*(h-12)
            if h == 0:
                diag = score
            if h >= D:
                allowed[score] += 1
    assert diag == 36540 and max(allowed) == 900
    return diag, allowed


def totals(m, diag, off):
    patterns = (4*comb(N, 2), 4*comb(N, 2), 4*N*(N-1))
    per_word = (comb(W, 2), comb(N-W, 2), W*(N-W))
    minima = []
    for count, hits in zip(patterns, per_word, strict=True):
        q, s = divmod(m*hits, count)
        minima.append((count-s)*q*q + s*(q+1)**2)
    floor = sum(w*v for w, v in zip(OCC, minima, strict=True))
    cap = m*diag + m*(m-1)*off
    return dict(size=m, minima=minima, floor=floor, ceiling=cap, gap=floor-cap)


def main():
    assert (N, D, W) == (12, 9, 6)
    words, hist = witness()
    diag, allowed = scores()
    size = len(words)
    tight = totals(size, diag, max(allowed))
    dual = totals(size+1, diag, max(allowed))
    assert tight["gap"] == 0
    assert dual["floor"] > dual["ceiling"] and dual["gap"] == 38700
    result = dict(problem="dna-codes-constant-gc-content", table="GC",
                  variant="ordinary-gc", n=N, d=D, w=W, size=size,
                  words=words, unordered_distances=hist, diagonal=diag,
                  allowed_scores=dict(allowed), equality=tight, excluded=dual)
    record = json.dumps(result, separators=(",", ":"))
    claim = json.dumps({"interval": [str(size), str(dual["size"]-1)]})
    assert record.isascii() and len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
