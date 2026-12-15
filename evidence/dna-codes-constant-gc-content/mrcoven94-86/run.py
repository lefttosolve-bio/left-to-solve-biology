"""Ordinary GC(15,10,7). Exact integer certificates for both endpoints."""

if not __debug__:
    raise SystemExit(1)

import json
from itertools import chain, combinations, product
from math import comb, perm
from operator import ne

N, D, W = 15, 10, 7
GEN = (3, 1, 0, 1, 3, 1, 3, 3, 2, 0, 1, 1)
SELECT = (2, 0, 0, 2, 1, 1, 2, 2, 2, 1, 0, 0, 0, 0, 0)


def parent():
    base = sum(c << (2 * i) for i, c in enumerate(GEN))
    mult = sum((0, 2, 3, 1)[c] << (2 * i) for i, c in enumerate(GEN))
    rows = [r << (2 * i) for i in range(4) for r in (base, mult)]
    words = [0]
    for r in rows:
        words += [x ^ r for x in words]
    assert len(set(words)) == len(words) == 256
    assert {((x << 2) & ((1 << 30) - 1)) | (x >> 28) for x in words} == set(words)
    assert min(((x | (x >> 1)) & 0x15555555).bit_count() for x in words[1:]) == 10
    # Every column has three possible nonconstant linear GC tests.
    cols = []
    for i in range(N):
        a, b = [
            sum(((r >> (2 * i + j)) & 1) << k for k, r in enumerate(rows)) for j in (1, 0)
        ]
        cols.append((a, b, a ^ b))
    return cols


def construct(cols):
    codes = []
    sizes = [0] * 16
    for m in range(256):
        letters = []
        for i, (line, k) in enumerate(zip(cols, SELECT, strict=True)):
            high = ((m & line[k]).bit_count() & 1) ^ (i == 6)
            low = (m & line[(k + 1) % 3]).bit_count() & 1
            letters.append("ATCG"[2 * high + low])
        word = "".join(letters)
        gc = word.count("C") + word.count("G")
        sizes[gc] += 1
        if gc == W:
            codes.append(word)
    assert sizes[1::2] == [1, 9, 32, 126, 61, 25, 2, 0] and sum(sizes[1::2]) == 256
    return sorted(codes)


def projection_maximum(cols):
    assert len(set().union(*cols)) == 45 and 0 not in set().union(*cols)
    for u, v, w in combinations(cols, 3):
        assert all(x ^ y not in w for x in u for y in v)

    # The high choices on each column are indexed by 0, 1 and 2.
    def selections(start, stop):
        for sel in product(range(3), repeat=stop - start):
            s = 0
            for i, k in enumerate(sel, start):
                s ^= cols[i][k]
            yield s, sel

    left = [[] for _ in range(256)]
    for s, head in selections(0, 7):
        left[s].append(head)
    values = [
        sum((-1) ** i * comb(h, i) * comb(N - h, W - i) for i in range(W + 1))
        for h in range(N + 1)
    ]
    total = tested = peak = 0
    for s, tail in selections(7, N):
        for head in left[s]:
            total += 1
            sel = head + tail
            if any(sel[i:] + sel[:i] < sel for i in range(1, N)):
                continue
            tested += 1
            # Low byte for elimination, upper bits for the column subset.
            pivots = [0] * 8
            dual = [0]
            for i, k in enumerate(sel):
                row = (256 << i) | cols[i][k]
                while row & 255:
                    j = (row & -row).bit_length() - 1
                    if not pivots[j]:
                        pivots[j] = row
                        break
                    row ^= pivots[j]
                else:
                    relation = row >> 8
                    dual += [x ^ relation for x in dual]
            # Evaluate all signs on the independent relations at once.
            f = [values[y.bit_count()] for y in dual]
            stride = 1
            while stride < len(f):
                for j in range(0, len(f), 2 * stride):
                    for i in range(j, j + stride):
                        p, q = f[i], f[i + stride]
                        f[i], f[i + stride] = p + q, p - q
                stride *= 2
            peak = max(peak, max(f))
    assert (total, tested, peak) == (56118, 3750, 126 * 128)
    return {"zero_sum": total, "rotations": tested, "maximum": peak // 128}


def verify(words):
    assert (N, D, W) == (15, 10, 7)
    assert len(words) == len(set(words)) == 126 > max(124, 2 * 37)
    for x in words:
        assert type(x) is str and len(x) == 15 and set(x) <= set("ACGT")
        assert x.count("G") + x.count("C") == 7
    hist = [0] * 16
    for x, y in combinations(words, 2):
        d = sum(map(ne, x, y))
        assert 10 <= d <= 15
        hist[d] += 1
    assert sum(hist) == comb(len(words), 2) == 7875
    assert hist[10:] == [3108, 2671, 495, 0, 1412, 189]
    return hist


def coverage(words):
    def pack(x):
        return sum("ATCG".index(c) << (2 * i) for i, c in enumerate(x))

    codes = list(map(pack, words))
    code_set = set(codes)
    small = []
    total = members = 0
    for weight in range(8):
        suffix = [y for y in range(1 << 16) if (y & 0xAAAA).bit_count() == weight]
        size = len(suffix)
        assert size == comb(8, weight) * 256
        all_bits = (1 << size) - 1
        masks = []
        for i in range(8):
            digits = bytes((y >> (2 * i)) & 3 for y in reversed(suffix))
            masks.append(
                [
                    int(digits.translate(bytes(49 if j == a else 48 for j in range(256))), 2)
                    for a in range(4)
                ]
            )
        rows = []
        for x in codes:
            front, back = x & 0x3FFF, x >> 14
            # Bit j of close[k] permits k mismatches in suffix j.
            close = [all_bits] * 10
            for i, column in enumerate(masks):
                agree = column[(back >> (2 * i)) & 3]
                for k in range(i, 0, -1):
                    close[k] = (close[k] & agree) | close[k - 1]
                close[0] &= agree
            rows.append((front, close))

        for prefix in range(1 << 14):
            if (prefix & 0x2AAA).bit_count() != 7 - weight:
                continue
            total += size
            # Count neighbors modulo eight. The first overflow clears live.
            one = two = four = 0
            live = all_bits
            # Closer prefixes first, to reach eight hits sooner.
            by_distance = [[] for _ in range(8)]
            for front, close in rows:
                diff = prefix ^ front
                distance = ((diff | (diff >> 1)) & 0x1555).bit_count()
                by_distance[distance].append(close[9 - distance])
            for hit in chain.from_iterable(by_distance):
                carry = one & hit
                one ^= hit
                carry2 = two & carry
                two ^= carry
                live ^= live & four & carry2
                four ^= carry2
                if not live:
                    break
            while live:
                bit = live & -live
                live ^= bit
                x = prefix | (suffix[bit.bit_length() - 1] << 14)
                hits = 0
                for i, y in enumerate(codes):
                    z = x ^ y
                    if ((z | (z >> 1)) & 0x15555555).bit_count() < D:
                        hits |= 1 << i
                assert hits.bit_count() == bool(one & bit) + 2 * bool(two & bit) + 4 * bool(
                    four & bit
                )
                if x in code_set:
                    assert hits.bit_count() == 1
                    members += 1
                else:
                    assert hits.bit_count() >= 3
                    small.append(hits)
    assert members == 126 and total == comb(15, 7) * 2**15
    hist = [sum(x.bit_count() == i for x in small) for i in range(8)]
    assert hist == [0, 0, 0, 1, 4, 45, 362, 2287]
    # Each entry represents one outsider. Keep duplicate conflict masks.
    small.sort(key=int.bit_count)
    pair_count = triples = 0
    for i, x in enumerate(small):
        for j in range(i):
            union = x | small[j]
            if union.bit_count() > 7:
                continue
            pair_count += 1
            for k in range(j):
                triple = union | small[k]
                if triple.bit_count() > 7:
                    continue
                triples += 1
                for h in range(k):
                    assert (triple | small[h]).bit_count() > 7
    assert pair_count == 73 and triples == 2
    return {
        "layer": total,
        "members": members,
        "outsiders_below_eight": hist,
        "pairs": pair_count,
        "triples": triples,
        "quadruples": 0,
    }


M = 358
WEIGHTS = {
    (0, 0, 2): 55611,
    (0, 0, 3): 2104,
    (0, 1, 0): 819977,
    (0, 1, 1): 765066,
    (0, 1, 2): 36310,
    (0, 2, 0): 1790409,
    (0, 2, 1): 315954,
    (1, 0, 0): 4394500,
    (1, 0, 1): 836121,
    (1, 0, 2): 33126,
    (1, 1, 0): 10413602,
    (1, 1, 1): 555488,
    (1, 2, 0): 4107408,
    (2, 0, 0): 1638760,
    (2, 0, 1): 239533,
    (2, 1, 0): 3113931,
    (0, 3, 0, 0): 32859268,
    (2, 1, 0, 0): 7947820,
    (3, 0, 0, 0): 32859268,
}


def signs(u, h, a):
    return sum((-1) ** i * comb(h, i) * comb(u - h, a - i) for i in range(a + 1))


def value(r, j, t):
    u, v = W - r, N - W - r
    total = 0
    for key, coefficient in WEIGHTS.items():
        a, b, *rest = key
        if a > u or b > v:
            continue
        if len(key) == 3:
            (ell,) = rest
            contrast = sum(
                (-1) ** i
                * comb(ell, i)
                * perm(r, i) ** 2
                * perm(u - a, ell - i)
                * perm(v - b, ell - i)
                for i in range(ell + 1)
            )
            term = signs(u, j, a) * signs(v, t, b) * contrast
        else:
            p, q = rest
            term = comb(u - j, a) * comb(v - t, b) * comb(u - a, p) * comb(v - b, q)
        total += coefficient * term
    return total


def bound():
    floor = 0
    assert type(M) is int and M == 358
    assert len(WEIGHTS) == 19
    for key, c in WEIGHTS.items():
        assert type(c) is int and c > 0
        assert all(type(i) is int and i >= 0 for i in key)
        assert sum(key) > 0
        if len(key) == 3:
            a, b, ell = key
            assert a + ell <= W and b + ell <= N - W
            continue
        a, b, p, q = key
        assert a + b == 3 and p == q == 0
        assert a + p <= W and b + q <= N - W
        bins = (
            2 ** (a + b)
            * comb(N, a)
            * comb(N - a, b)
            * comb(N - a - b, p)
            * comb(N - a - b - p, q)
        )
        hits = M * comb(W, a) * comb(N - W, b) * comb(W - a, p) * comb(N - W - b, q)
        k, rem = divmod(hits, bins)
        floor += c * ((bins - rem) * k * k + rem * (k + 1) ** 2)

    diag = value(0, 0, 0)
    scores = [
        value(r, j, t)
        for r in range(W + 1)
        for j in range(W - r + 1)
        for t in range(N - W - r + 1)
        if 2 * r + j + t >= D
    ]
    assert len(scores) == 120
    peak = max(scores)
    ceiling = M * diag + M * (M - 1) * peak
    assert floor > ceiling and floor - ceiling == 910147430
    return {
        "excluded": M,
        "relations": len(scores),
        "diagonal": diag,
        "peak": peak,
        "occupancy": floor,
        "ceiling": ceiling,
        "gap": floor - ceiling,
    }


if __name__ == "__main__":
    cols = parent()
    words = construct(cols)
    hist = verify(words)
    certificate = bound()
    hi = certificate["excluded"] - 1
    assert hi == 357
    record = json.dumps(
        {
            "table": "GC",
            "n": N,
            "d": D,
            "w": W,
            "size": len(words),
            "lower_bound": len(words),
            "upper_bound": hi,
            "min_distance": D,
            "words": words,
            "unordered_distances": hist,
            "projections": projection_maximum(cols),
            "coverage": coverage(words),
            "upper_certificate": certificate,
        },
        separators=(",", ":"),
    )
    claim = json.dumps({"interval": [str(len(words)), str(hi)]})
    assert record.isascii() and len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
