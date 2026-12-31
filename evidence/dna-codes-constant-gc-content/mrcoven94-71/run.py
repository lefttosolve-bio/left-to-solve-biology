"""Ordinary GC(13,9,6). Explicit witness, local exchanges and integer dual."""
if not __debug__:
    raise SystemExit(1)

import json
from itertools import combinations
from math import comb
from operator import ne

N, D, W = 13, 9, 6
FULL = (1 << N) - 1
SEEDS = ("GATGGCCATCTAA", "GCACAGTGCTTAA")


def pack(x):
    g = sum((c in "CG") << i for i, c in enumerate(x))
    t = sum((c in "TG") << i for i, c in enumerate(x))
    return g, t


def rotate(x):
    return (x >> 1) | ((x & 1) << (N - 1))


def lower_bound():
    swap = str.maketrans("ATCG", "TAGC")
    words = []
    for x in SEEDS:
        for _ in range(N):
            words.extend((x, x.translate(swap)))
            x = x[1:] + x[0]
    assert len(set(words)) == len(words) == 52
    hist = [0] * (N + 1)
    for i, x in enumerate(words):
        assert len(x) == 13 and set(x) <= set("ACGT")
        assert x.count("C") + x.count("G") == 6
        for y in words[:i]:
            d = sum(map(ne, x, y))
            assert D <= d <= N
            hist[d] += 1
    assert hist[D:] == [468, 624, 156, 26, 52]
    assert sum(hist) == comb(len(words), 2)
    return words, hist


def neighborhoods(words):
    code = list(map(pack, words))
    assert len(set(code)) == 52
    # Each transform permutes code indices, hence also the bits of a
    # neighborhood mask. Verify the permutations on actual packed words.
    perms = []
    for k in range(N):
        for flip in (0, 1):
            bits = []
            for g, t in code:
                for _ in range(k):
                    g, t = rotate(g), rotate(t)
                bits.append(1 << code.index((g, t ^ (FULL * flip))))
            assert len(set(bits)) == len(code)
            perms.append(bits)

    # Each bit position of a big integer corresponds to a low mask 0..4095.
    # For a fixed GC difference, at most eight total mismatches are allowed.
    all_bits = (1 << 4096) - 1
    planes = [all_bits // ((1 << (1 << i)) + 1) << (1 << i)
              for i in range(12)]

    def close(u, t):
        # Add binary mismatch indicators into four bit planes.
        count = u.bit_count() + ((t & ~u) >> 12)
        acc = [all_bits if count >> i & 1 else 0 for i in range(4)]
        for i, plane in enumerate(planes):
            if u >> i & 1:
                continue
            carry = plane ^ (all_bits if t >> i & 1 else 0)
            for j in range(4):
                acc[j], carry = acc[j] ^ carry, acc[j] & carry
        a, b, c, d = acc
        return all_bits ^ (d & (a | b | c))

    layers = [[] for _ in range(8)]
    counts = {}
    total = 0
    for g in range(1 << N):
        if g.bit_count() != W:
            continue
        h = g
        for _ in range(N - 1):
            h = rotate(h)
            if h < g:
                break
        else:
            assert h != g
            total += 26 * 4096
            near = [close(g ^ h, t) for h, t in code]
            # A lane drops out as soon as it has eight neighbors.
            freq = [all_bits] + [0] * 7
            for z in near:
                for j in range(7, 0, -1):
                    freq[j] = (freq[j] & ~z) | (freq[j-1] & z)
                freq[0] &= ~z
            for d, group in enumerate(freq):
                while group:
                    b = group & -group
                    group ^= b
                    t = b.bit_length() - 1
                    indices = [i for i, z in enumerate(near) if z & b]
                    assert len(indices) == d
                    if (g, t) in code:
                        assert d == 1
                        continue
                    assert d >= 4
                    for j, perm in enumerate(perms):
                        mask = sum(perm[i] for i in indices)
                        assert mask.bit_count() == d
                        if j == 0:
                            layers[d].append(mask)
                        counts[mask] = counts.get(mask, 0) + 1
    assert total == comb(13, 6) * 8192
    assert list(map(len, layers)) == [0, 0, 0, 0, 12, 128, 975, 6313]
    return layers, counts


def rotations(g):
    for _ in range(N):
        yield g
        g = rotate(g)


def symmetric_bound():
    # Two different complementary pairs can agree in GC class at
    # at most 8 positions. The 13 shifts act freely on weight-six masks.
    reps = [g for g in range(FULL+1) if g.bit_count() == W and min(rotations(g)) == g]
    good = [g for g in reps if all((g ^ h).bit_count() >= 6
                                   for h in rotations(g) if h != g)]
    pairs = [(g, h) for g, h in combinations(good, 2)
             if all((g ^ t).bit_count() >= 6 for t in rotations(h))]
    assert 2 * (N-D) == 8 and N - 8 == 5
    assert (len(reps), len(good), pairs) == (132, 54, [(427, 633)])
    assert sorted(pack(x)[0] for x in SEEDS) == [427, 633]
    return {"support_orbits": len(reps), "self_compatible": len(good),
            "compatible_pairs": pairs, "symmetric_maximum": 2 * 2 * N}


def exchanges(words):
    layers, counts = neighborhoods(words)
    maxima = [0] * 8
    for d in range(4, 8):
        for anchor in layers[d]:
            # Assume a smallest neighborhood in the proposed insertion
            # has size d. By symmetry we can take it to be this anchor.
            inside = [1 << i for i in range(52) if anchor >> i & 1]
            outside = [1 << i for i in range(52) if not anchor >> i & 1]
            partial = {}
            for h in range(8-d):
                # Count eligible neighborhoods whose part outside the
                # anchor is exactly the specified h-element set.
                stems = [sum(s) for j in range(d-h, d+1)
                         for s in combinations(inside, j)]
                for extra in combinations(outside, h):
                    x = sum(extra)
                    number = sum(counts.get(x | stem, 0) for stem in stems)
                    if h < 7-d:
                        partial[x] = number
                    # Include all proper subsets of the extra positions.
                    y = x
                    while y:
                        y = (y-1) & x
                        number += partial[y]
                    maxima[d+h] = max(maxima[d+h], number)
    assert maxima == [0, 0, 0, 0, 2, 2, 4, 7]
    assert all(v <= i for i, v in enumerate(maxima))
    return {"outside_by_degree_0_to_7": [26*len(row) for row in layers],
            "max_freed_by_deletions_0_to_7": maxima}


def upper_bound():
    # A fixed C or G in a fixed position leaves length 12 and weight 5.
    n, w, m = 12, 5, 38
    weights = {(0, 1, 0): 14, (0, 1, 1): 1, (0, 2, 0): 11,
               (0, 0, 2, 0): 11, (1, 1, 0, 0): 22}

    def score(r, j, t):
        u, v = w-r, n-w-r
        # K_1 and K_2 on the common AT positions.
        z = v - 2*t
        assert (z*z - v) % 2 == 0
        values = {
            (0, 1, 0): z,
            (0, 1, 1): z * (u*(v-1) - r*r),
            (0, 2, 0): (z*z - v) // 2,
            (0, 0, 2, 0): comb(u, 2),
            (1, 1, 0, 0): (u-j)*(v-t),
        }
        return sum(c * values[i] for i, c in weights.items())

    def floor(patterns, per_word):
        q, e = divmod(m * per_word, patterns)
        return (patterns-e)*q*q + e*(q+1)**2

    assert all(type(c) is int and c > 0 for c in weights.values())
    guarantee = (weights[0, 0, 2, 0] * floor(comb(n, 2), comb(w, 2))
                 + weights[1, 1, 0, 0] * floor(4*n*(n-1), w*(n-w)))
    diag = score(0, 0, 0)
    scores = [score(r, j, t) for r in range(w+1)
              for j in range(w-r+1) for t in range(n-w-r+1)
              if 2*r+j+t >= D]
    assert (diag, len(scores), max(scores)) == (1419, 49, 33)
    ceiling = m*diag + m*(m-1)*max(scores)
    assert guarantee > ceiling and guarantee - ceiling == 484
    upper = (2*N*(m-1)) // W
    assert upper == 160 and (upper+1)*W > 2*N*(m-1)
    return {"shortened_n": n, "shortened_w": w, "excluded_shortened_size": m,
            "pair_types": len(scores), "diagonal": diag, "max_off_diagonal": max(scores),
            "guarantee": guarantee, "ceiling": ceiling, "gap": guarantee-ceiling,
            "upper": upper}


def main():
    assert (N, D, W) == (13, 9, 6)
    words, hist = lower_bound()
    proof = upper_bound()
    local = exchanges(words)
    record = json.dumps({"problem": "dna-codes-constant-gc-content",
                         "table": "GC", "variant": "ordinary-gc",
                         "n": N, "d": D, "w": W, "size": len(words),
                         "unordered_distances": hist, "upper_certificate": proof,
                         "local_check": local, "symmetric_family": symmetric_bound(),
                         "words": sorted(words)}, separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(proof["upper"])]})
    assert record.isascii() and len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
