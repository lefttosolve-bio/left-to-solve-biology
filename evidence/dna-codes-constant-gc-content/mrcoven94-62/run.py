"""Integer witnesses for ordinary constant-GC A_4^GC(17,11,8)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm
from operator import ne

N, D, W = 17, 11, 8
LOWER, UPPER = 198, 901
# Each generator is (GC mask, low mask), position zero first.
ROWS = (
    (3501, 56704),
    (42214, 59088),
    (8964, 58493),
    (41788, 47270),
    (56097, 53845),
    (60682, 16534),
    (11500, 98071),
    (29211, 23599),
)
# Triples index PSD kernels and quadruples index occupancy counts.
WEIGHTS = {
    (0, 0, 2): 16414020,
    (0, 0, 3): 929405,
    (0, 1, 0): 814055424,
    (0, 1, 1): 297714690,
    (0, 1, 2): 19322706,
    (0, 2, 1): 216494460,
    (0, 3, 0): 822931200,
    (1, 0, 0): 2562651000,
    (1, 0, 1): 285437880,
    (1, 0, 2): 17085705,
    (1, 1, 0): 5294295552,
    (1, 1, 1): 324541308,
    (1, 2, 0): 2424485700,
    (2, 0, 1): 158383680,
    (2, 1, 0): 2443633920,
    (0, 3, 0, 0): 12965621760,
    (1, 2, 0, 0): 153185760,
    (2, 0, 1, 0): 271514880,
    (3, 0, 0, 0): 19549071360,
}


def lower_bound():
    parent = [(0, 0)]
    for a, b in ROWS:
        assert 0 <= a < 1 << N and 0 <= b < 1 << N
        parent += [(g ^ a, t ^ b) for g, t in parent]
    assert len(parent) == len(set(parent)) == 256
    assert min((g | t).bit_count() for g, t in parent[1:]) == D
    assert len({g for g, t in parent}) == 256
    assert [t for g, t in parent if g == 0] == [0]
    counts = [0] * (N + 1)
    words = []
    for g, t in parent:
        counts[g.bit_count()] += 1
        if g.bit_count() == W:
            words.append("".join("ATCG"[2*((g >> j) & 1) + ((t >> j) & 1)]
                                 for j in range(N)))
    assert {i: v for i, v in enumerate(counts) if v} == {0: 1, 4: 28, 8: 198, 12: 28, 16: 1}
    words.sort()
    assert len(words) == len(set(words)) == LOWER
    hist = [0] * (N + 1)
    for i, x in enumerate(words):
        assert len(x) == 17 and set(x) <= set("ACGT")
        assert x.count("G") + x.count("C") == 8
        for j in range(i):
            distance = sum(map(ne, x, words[j]))
            assert 11 <= distance <= 17
            hist[distance] += 1
    assert sum(hist) == comb(LOWER, 2) and not any(hist[:D])
    assert hist[D:] == [7384, 3952, 3552, 0, 3736, 879, 0]
    return words, hist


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
    m = UPPER + 1
    guarantee = 0
    psd = cells = 0
    for idx, multiplier in WEIGHTS.items():
        assert type(multiplier) is int and multiplier > 0
        assert len(idx) in (3, 4) and all(type(i) is int and i >= 0 for i in idx)
        a, b, *tail = idx
        assert a <= W and b <= N-W and sum(idx) > 0
        if len(idx) == 3:
            assert tail[0] <= min(W-a, N-W-b)
            psd += 1
        else:
            c, d = tail
            assert c <= W-a and d <= N-W-b
            guarantee += multiplier * collisions(idx, m)
            cells += 1
    assert (psd, cells) == (15, 4)

    def score(r, j, t):
        return sum(c * kernel(i, r, j, t) for i, c in WEIGHTS.items())

    diag = score(0, 0, 0)
    scores = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1)
              if 2*r + j + t >= D]
    assert len(scores) == 174
    ceiling = m * diag + m * (m-1) * max(scores)
    assert guarantee > ceiling
    assert guarantee - ceiling == 5834135623680
    return {"excluded": m, "pair_types": len(scores), "diagonal": diag,
            "max_off_diagonal": max(scores), "guarantee": guarantee,
            "ceiling": ceiling, "gap": guarantee - ceiling}


def main():
    assert (N, D, W) == (17, 11, 8)
    words, hist = lower_bound()
    proof = upper_bound()
    record = json.dumps({"problem": "dna-codes-constant-gc-content",
                         "table": "GC", "variant": "ordinary-gc",
                         "n": N, "d": D, "w": W, "size": len(words),
                         "unordered_distances": hist, "upper_certificate": proof,
                         "words": words}, separators=(",", ":"))
    claim = json.dumps({"interval": [str(len(words)), str(proof["excluded"] - 1)]})
    assert record.isascii() and len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
