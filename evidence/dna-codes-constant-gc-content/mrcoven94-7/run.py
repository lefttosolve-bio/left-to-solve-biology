"""Certificate for the ordinary GC table, length 18, distance 10, weight 9."""
import json
from collections import Counter, defaultdict
from functools import reduce
from itertools import combinations, product
from math import comb
from operator import xor

if not __debug__:
    raise SystemExit(1)

N, D, W = 18, 10, 9
BASES = "ATCG"
MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
# Gulliver's three generator polynomials, constant coefficient first.
GEN = ("200101", "012222", "331111")
ROWS = tuple(tuple(int(g[(j - i) % 6]) for g in GEN for j in range(6))
             for i in range(6))
SCALE = tuple(map(int, "112233132132311223"))
OFFSET = tuple(map(int, "000000000001011101"))


def construct():
    parent = [(0,) * N]
    for row in ROWS:
        parent = [tuple(x ^ MUL[a][y] for x, y in zip(v, row, strict=True))
                  for v in parent for a in range(4)]
    assert len(parent) == len(set(parent)) == 4096
    assert min(N - v.count(0) for v in parent[1:]) == D
    words = []
    for v in parent:
        word = "".join(BASES[MUL[a][x] ^ (b << 1)]
                       for x, a, b in zip(v, SCALE, OFFSET, strict=True))
        if word.count("G") + word.count("C") == W:
            words.append(word)
    return words


def verify_words(words):
    assert len(words) == len(set(words)) == 1840 > 920
    for x in words:
        assert len(x) == N and set(x) <= set(BASES)
        assert sum(a in "GC" for a in x) == W
    counts = Counter()
    for x, y in combinations(words, 2):
        d = sum(a != b for a, b in zip(x, y, strict=True))
        assert d >= D
        counts[d] += 1
    assert sum(counts.values()) == comb(len(words), 2)
    assert counts == {10: 155280, 12: 491664, 14: 669840, 16: 364824, 18: 10272}


def kraw(q, j, d):
    return sum((-1)**i * (q - 1)**(j - i) * comb(d, i) * comb(N - d, j - i)
               for i in range(j + 1))


def upper_bound():
    # Dual polynomial on the Hamming distance of an ordered pair.
    m = 19850
    coeff = {2: 7000, 3: 3990, 4: 1127, 5: 208}

    def f(d):
        return (15488 * comb(N - d, 5) - 90916
                + sum(c * kraw(4, j, d) for j, c in coeff.items()))

    assert all(f(d) <= 0 for d in range(D, N + 1))
    cap = m * f(0)
    # Balance integer counts within each GC class of five-position cells.
    collisions = 0
    for k in range(6):
        cells = comb(N, 5) * comb(5, k) * 32
        hits = m * comb(W, k) * comb(N - W, 5 - k)
        a, r = divmod(hits, cells)
        collisions += (cells - r) * a**2 + r * (a + 1)**2
    assert collisions == 3414468960
    lower = 15488 * collisions - 90916 * m**2

    def sign(s, x):
        return 1 - 2 * ((s & x).bit_count() & 1)

    for x, y in product(range(4), repeat=2):
        assert sign(2, x) == (1 if BASES[x] in "AT" else -1)
        assert sum(sign(s, x) * sign(s, y) for s in (1, 2, 3)) == 4 * (x == y) - 1
        for s in range(4):
            assert sign(s, x ^ y) == sign(s, x) * sign(s, y)

    assert m % 4 == 2
    for j, c in coeff.items():
        h = comb(N, j)
        # Cauchy on the all-GC character sums. Round down conservatively.
        gc, _ = divmod((m * kraw(2, j, W))**2, h)
        # t is the number of nonzero column XORs. Count positive products.
        positive = min(h * 3**j + kraw(4, j, t) for t in range(N + 1))
        assert positive % 2 == 0
        other = 4 * max(0, (positive >> 1) - h)
        lower += c * (gc + other)
    assert lower == 18710190012619 > cap == 18709739776000
    return m - 1


# Additional result restricted to relabelings of this parent code.
def binary_columns():
    def form(col, a):
        return sum((MUL[a][MUL[b][x]] >> 1) << (2 * i + j)
                   for i, x in enumerate(col) for j, b in enumerate((1, 2)))

    partitions = {tuple((MUL[a][x] >> 1) ^ b for x in range(4))
                  for a in (1, 2, 3) for b in (0, 1)}
    assert len(partitions) == 6 and all(sum(p) == 2 for p in partitions)
    return [tuple(form(col, a) for a in (1, 2, 3)) for col in zip(*ROWS, strict=True)]


def zero_sum_choices(cols):
    # Normalize the first multiplier to one, then match equal half sums.
    right = defaultdict(list)
    for v in product(*cols[9:]):
        right[reduce(xor, v)].append(v)
    for v in product(cols[0][:1], *cols[1:9]):
        for end in right.get(reduce(xor, v), ()):
            yield v + end


def dependencies(v):
    # Each dependent column gives a relation with a new highest set bit.
    basis = {}
    for i, x in enumerate(v):
        mask = 1 << i
        while x:
            pivot = x.bit_length()
            if pivot not in basis:
                basis[pivot] = x, mask
                break
            y, b = basis[pivot]
            x ^= y
            mask ^= b
        if x == 0:
            yield mask


def best_scaled_count(v, values):
    masks = [0]
    for b in dependencies(v):
        masks += [x ^ b for x in masks]
    # Walsh transform over coordinates in the relation basis.
    a = [values[x.bit_count()] for x in masks]
    step = 1
    while step < len(a):
        for j in range(0, len(a), 2 * step):
            for i in range(j, j + step):
                x, y = a[i], a[i + step]
                a[i], a[i + step] = x + y, x - y
        step *= 2
    return max(a)


def check_relabelings(size):
    cols = binary_columns()
    singles = {x for col in cols for x in col}
    pairs = {x ^ y for a, b in combinations(cols, 2) for x in a for y in b}
    assert 0 not in singles | pairs and not singles & pairs
    assert len(singles) == 54 and len(pairs) == 9 * comb(N, 2)
    # Nonconstant parity case. Even deviations have second moment at least 8.
    fourth = N + 6 * comb(N, 2)
    assert (2048 - size) * fourth < 4096 * 8**2
    # Constant parity case. The transform returns counts scaled by 64.
    values = [kraw(2, W, d) for d in range(N + 1)]
    totals = Counter(best_scaled_count(v, values) for v in zero_sum_choices(cols))
    assert sum(totals.values()) == 31812
    assert max(totals) == 64 * size and totals[64 * size] == 12


if __name__ == "__main__":
    code = construct()
    verify_words(code)
    upper = upper_bound()
    check_relabelings(len(code))
    print(json.dumps({"table": "GC", "n": N, "d": D, "w": W, "words": code}))
    print(json.dumps({"interval": [str(len(code)), str(upper)]}))
