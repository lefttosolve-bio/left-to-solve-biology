"""Exact lower and upper certificates for GC,RC (14, 6, 7)."""
if not __debug__:
    raise SystemExit(1)

import json
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, perm

N, D, W, M = 14, 6, 7, 4096
COMP = str.maketrans("ACGT", "TGCA")
DIAGONAL = (7169, 6722, 7236, 10248, 2640, 15456, 5248, 11520)
LIFTS = (
    (69, 9728),
    (11520, 1088),
    (12403, 2112),
    (569, 5632),
    (3778, 14336),
    (10464, 14912),
)
FORMS = (1, 2, 1, 3, 3, 1, 1)
SHIFT = 1
TOGGLE = 173


def rc(word):
    return word[::-1].translate(COMP)


def weight(x):
    return ((x | (x >> 1)) & 5461).bit_count()


def block(x):
    letters = []
    for i, f in enumerate(FORMS):
        q = (x >> (2*i)) & 3
        g = ((q & f).bit_count() & 1) ^ ((SHIFT >> i) & 1)
        t = (q >> (f == 1)) & 1
        letters.append("ATCG"[2*g + t])
    return "".join(letters)


def construct():
    assert len(FORMS) == 7 and all(f in (1, 2, 3) for f in FORMS)
    assert 0 <= SHIFT < 128
    assert len(DIAGONAL) == 8 and len(LIFTS) == 6
    diagonal = [0]
    for a in DIAGONAL:
        assert 0 < a < 16384
        diagonal += [x ^ a for x in diagonal]
    assert len(set(diagonal)) == 256 and TOGGLE in diagonal
    assert min(map(weight, diagonal[1:])) >= 3
    span = [(a, a) for a in diagonal]
    for u, b in LIFTS:
        assert u in diagonal and 0 < u < 16384 and 0 <= b < 16384
        span += [(x ^ u ^ b, y ^ b) for x, y in span]
    assert len(span) == len(set(span)) == 16384
    assert min(weight(x) + weight(y) for x, y in span[1:]) == D
    words = {block(x) + rc(block(y ^ TOGGLE)) for x, y in span}
    assert len(words) == len(span) and all(rc(x) in words for x in words)
    counts = {x: x.count("C") + x.count("G") for x in words}
    assert Counter(counts.values()) == {3: 1024, 5: 3072, 7: 8192, 9: 3072, 11: 1024}
    layer = {x for x in words if counts[x] == W}
    reps = sorted(x for x in layer if x < rc(x))
    assert layer == set(reps) | set(map(rc, reps))
    return reps


def distances(strings):
    # Bit i in a column mask refers to string i. Add the mismatches in
    # parallel, one four-bit counter per earlier string. No carry crosses
    # from one string to another.
    cols = [{c: 0 for c in "ACGT"} for _ in range(N)]
    hist = [0]*(N+1)
    earlier = 0
    for x in strings:
        bit = earlier + 1
        a = b = c = d = 0
        for col, letter in zip(cols, x, strict=True):
            carry = earlier ^ col[letter]
            col[letter] |= bit
            a, carry = a ^ carry, a & carry
            b, carry = b ^ carry, b & carry
            c, carry = c ^ carry, c & carry
            d ^= carry
        assert (d | (b & c)) == earlier  # At least six in each lane.
        for h in range(D, N+1):
            mask = earlier
            for k, plane in enumerate((a, b, c, d)):
                mask &= plane if h >> k & 1 else ~plane
            hist[h] += mask.bit_count()
        earlier |= bit
    assert sum(hist) == comb(len(strings), 2)
    return hist


def check_maximality(doubled):
    # For a fixed GC mask the low masks form one coset of a common
    # translation group. Recover this structure from the strings.
    fibers = {}
    for x in doubled:
        g = sum(1 << i for i, c in enumerate(x) if c in "CG")
        t = sum(1 << i for i, c in enumerate(x) if c in "TG")
        fibers.setdefault(g, set()).add(t)
    first = next(iter(fibers.values()))
    start = min(first)
    group = {x ^ start for x in first}
    assert len(group) == 32 and all(x ^ y in group for x in group for y in group)
    base = {g: min(row) for g, row in fibers.items()}
    assert len(base) == 256
    assert all(fibers[g] == {x ^ t for x in group} for g, t in base.items())

    index = [-1]*(1 << N)
    reps = []
    for t in range(1 << N):
        if index[t] == -1:
            for x in group:
                assert index[t ^ x] == -1
                index[t ^ x] = len(reps)
            reps.append(t)
    assert len(reps) == 512 and min(index) >= 0

    # The indices use XOR as the group operation. Check every translation
    # used below on every representative before using this property.
    for v in set(base.values()):
        assert all(index[t ^ v] == i ^ index[v] for i, t in enumerate(reps))

    # For each short GC difference, enumerate all low differences that
    # would give distance < 6. Count by coset, with 16 bits per count.
    table = {}
    for s in range(1 << N):
        k = s.bit_count()
        if k not in (0, 2, 4):
            continue
        outside = [i for i in range(N) if not (s >> i & 1)]
        inside = [0]
        for i in range(N):
            if s >> i & 1:
                inside += [x | (1 << i) for x in inside]
        value = 0
        for size in range(D-k):
            for positions in combinations(outside, size):
                t = sum(1 << i for i in positions)
                for x in inside:
                    value += 1 << (16*index[t | x])
        table[s] = value

    # Swapping adjacent blocks of 2^i fields XORs field indices by 2^i.
    # No field can exceed the total number of doubled words, 8192.
    assert 2*M < 1 << 16
    swaps = {}
    for i in range(9):
        mask = sum(1 << (16*j) for j in range(512) if not (j >> i & 1))
        swaps[1 << i] = (16 << i, 65535*mask)
    shifts = {v: [z for k, z in swaps.items() if index[v] & k]
              for v in set(base.values())}
    checked = tight = 0
    for g in range(1 << N):
        if g.bit_count() != W:
            continue
        total = 0
        for h, v in base.items():
            value = table.get(g ^ h)
            if value is not None:
                for shift, mask in shifts[v]:
                    value = ((value & mask) << shift) | ((value >> shift) & mask)
                total += value
        counts = [(total >> (16*i)) & 65535 for i in range(512)]
        if g in base:
            assert counts.pop(index[base[g]]) == 1
        assert min(counts) >= 6
        checked += len(counts)*len(group)
        tight += counts.count(6)*len(group)
    assert checked == comb(N, W)*(1 << N) - 2*M and tight == 1024


def lower_bound():
    assert (N, D, W) == (14, 6, 7) and M > 3712
    words = construct()
    mates = [rc(x) for x in words]
    doubled = words + mates
    assert len(words) == M and len(set(doubled)) == len(doubled) == 2*M
    for word in doubled:
        assert len(word) == N and set(word) <= set("ACGT")
        assert word.count("G") + word.count("C") == W
    own = [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        assert rc(y) == x
        h = sum(a != b for a, b in zip(x, y, strict=True))
        assert D <= h <= N and h % 2 == 0
        own[h] += 1
    pairs = distances(doubled)
    assert sum(own) == M and pairs[D] > 0
    assert own[D:] == [256, 0, 528, 0, 1360, 0, 1200, 0, 752]
    assert pairs[D:] == [506624, 910336, 2310912, 4966912, 7395072,
                         7913472, 6130944, 2675200, 740864]
    check_maximality(doubled)
    return words, own, pairs


COEFF = {
    (0, 0, 2): 1139857928,
    (0, 0, 3): 121849621,
    (0, 0, 4): 7803351,
    (0, 0, 5): 318392,
    (0, 1, 0): 1481801305782,
    (0, 1, 1): 293500754081,
    (0, 1, 2): 33597444786,
    (0, 1, 3): 3132959102,
    (0, 1, 4): 288455380,
    (0, 1, 5): 31746201,
    (0, 1, 6): 5853685,
    (0, 2, 0): 1204591772815,
    (0, 2, 1): 235619399192,
    (0, 2, 2): 26019286367,
    (0, 2, 3): 2232505112,
    (0, 2, 4): 160777574,
    (0, 3, 0): 1442529316429,
    (0, 3, 1): 267480719983,
    (0, 3, 2): 27743497445,
    (0, 3, 3): 2046387373,
    (0, 4, 0): 203018021954,
    (0, 4, 1): 22557557995,
    (0, 5, 1): 76754600463,
    (0, 6, 0): 473415635306,
    (0, 7, 0): 53123286460390,
    (1, 0, 0): 908025982809,
    (1, 0, 1): 173679957921,
    (1, 0, 2): 18729738017,
    (1, 0, 3): 1642860721,
    (1, 0, 4): 151464058,
    (1, 0, 5): 20248753,
    (1, 0, 6): 5810367,
    (1, 1, 0): 2076336606181,
    (1, 1, 1): 370480166319,
    (1, 1, 2): 37743845891,
    (1, 1, 3): 3016561002,
    (1, 1, 4): 218605371,
    (1, 1, 5): 14662981,
    (1, 2, 0): 2245732676546,
    (1, 2, 1): 373326319360,
    (1, 2, 2): 33849359993,
    (1, 2, 3): 2159138800,
    (1, 2, 4): 91707013,
    (1, 3, 0): 1767141696281,
    (1, 3, 1): 256636214309,
    (1, 3, 2): 16098750241,
    (1, 4, 0): 1806443750861,
    (1, 4, 1): 200715972318,
    (1, 5, 0): 511894077005,
    (1, 6, 0): 1579289844042,
    (1, 6, 1): 301632456252,
    (1, 7, 0): 13652170305969,
    (2, 0, 0): 796062803620,
    (2, 0, 1): 145120112167,
    (2, 0, 2): 14050960181,
    (2, 0, 3): 962593199,
    (2, 0, 4): 47006350,
    (2, 1, 0): 2244198533579,
    (2, 1, 1): 372729230672,
    (2, 1, 2): 33739537212,
    (2, 1, 3): 2144540447,
    (2, 1, 4): 90177983,
    (2, 2, 0): 1418241125562,
    (2, 2, 1): 200570294813,
    (2, 2, 2): 11920306498,
    (2, 2, 5): 81396275,
    (2, 3, 0): 1149918879235,
    (2, 3, 1): 118461504252,
    (2, 3, 4): 1258068560,
    (2, 4, 0): 258534526602,
    (2, 4, 3): 7181514628,
    (2, 5, 1): 3881232149,
    (2, 6, 0): 1812411490881,
    (3, 0, 0): 1256347394830,
    (3, 0, 1): 223658793381,
    (3, 0, 2): 21849870382,
    (3, 0, 3): 1554081221,
    (3, 0, 4): 87057378,
    (3, 1, 0): 1775421658198,
    (3, 1, 1): 257800583954,
    (3, 1, 2): 16170624910,
    (3, 2, 0): 1153368863368,
    (3, 2, 1): 118806502665,
    (3, 2, 4): 1261662294,
    (3, 3, 0): 188079913791,
    (3, 3, 3): 3626694649,
    (3, 3, 4): 3264025184,
    (3, 4, 1): 2069990479,
    (3, 4, 2): 517497620,
    (3, 5, 0): 157771035718,
    (3, 5, 1): 365667665493,
    (4, 0, 0): 229151651757,
    (4, 0, 1): 25461294640,
    (4, 1, 0): 1821968679457,
    (4, 1, 1): 202440964384,
    (4, 2, 0): 263709502800,
    (4, 2, 3): 7325263967,
    (4, 3, 1): 1034995240,
    (4, 3, 2): 258748810,
    (4, 4, 1): 324931162514,
    (4, 4, 2): 81232790628,
    (4, 5, 1): 458079657964,
    (4, 7, 0): 14408799641134,
    (5, 0, 1): 68201514801,
    (5, 1, 0): 532593981800,
    (5, 3, 0): 135777386874,
    (5, 3, 1): 357581765183,
    (5, 4, 1): 456785913914,
    (5, 5, 1): 780423332378,
    (5, 6, 1): 7778099359371,
    (5, 7, 0): 4451818058061,
    (6, 0, 0): 598261936097,
    (6, 1, 0): 2743831708213,
    (6, 1, 1): 1296298541115,
    (6, 2, 0): 1835052011750,
    (6, 5, 1): 7843631088280,
    (6, 6, 1): 14742328090781,
    (7, 0, 0): 31500576991322,
    (7, 1, 0): 14785490093461,
    (7, 4, 0): 20366842610479,
    (7, 5, 0): 7633494023202,
    (0, 5, 0, 0): 67465189648428,
    (0, 6, 0, 0): 215668851400003,
    (3, 0, 3, 0): 16468839591307,
    (3, 3, 0, 0): 1332332670054,
    (5, 0, 0, 0): 67198390875519,
    (6, 0, 0, 0): 223327816173935,
}
LIMIT = 47194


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
    assert m == 47194 and m % 2 == 0 and len(COEFF) == 127
    guarantee = 0
    for idx, c in COEFF.items():
        a, b, *tail = idx
        assert all(type(i) is int and i >= 0 for i in idx)
        assert type(c) is int and c > 0 and a <= W and b <= N-W
        if len(tail) == 1:
            assert tail[0] <= min(W-a, N-W-b) and sum(idx) > 0
        else:
            p, q = tail
            assert p <= W-a and q <= N-W-b
            guarantee += c*collisions(idx, m)

    def score(r, j, t):
        return sum(c*kernel(idx, r, j, t) for idx, c in COEFF.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    cap = m*diag + m*(m-1)*max(values)
    assert len(values) == 170
    assert diag == 99999999985720174
    assert max(values) == 121288395180
    assert guarantee - cap == 70826823190658822
    assert guarantee == 4989607547001909900138 and guarantee > cap
    return m//2 - 1


if __name__ == "__main__":
    words, own, pairs = lower_bound()
    hi = upper_bound()
    assert hi == 23596
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W, "size": M,
                         "upper_bound": hi,
                         "self_distances": own, "unordered_distances": pairs,
                         "words": words}, separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
