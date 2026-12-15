"""Ordinary constant-GC code at (17, 10, 8) and an integer dual certificate."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm
from operator import ne

N, D, W = 17, 10, 8
LOWER, UPPER = 588, 5427

# The first nine rows are from #734. The final row chooses the second
# translate and sets its last letter to T. Position zero is the low bit.
ROWS = (
    (0x000F, 0x62EF),
    (0x0033, 0x54F4),
    (0x00C3, 0x17F3),
    (0x0303, 0x81F8),
    (0x0C03, 0x98AF),
    (0x3003, 0xBEC2),
    (0xC003, 0xD34E),
    (0x5555, 0x005A),
    (0, 0xFFFF),
    (1094, 86683),
)

# Three indices specify a PSD term. Four specify an occupancy term.
WEIGHTS = {
    (0, 0, 2): 1613227158270,
    (0, 0, 3): 88291239192,
    (0, 0, 4): 2556242455,
    (0, 0, 5): 38184874,
    (0, 1, 0): 88616006519040,
    (0, 1, 1): 32070814873020,
    (0, 1, 2): 2055258085140,
    (0, 1, 3): 66814577775,
    (0, 1, 4): 1084794984,
    (0, 2, 0): 299211619779072,
    (0, 2, 1): 32180307317928,
    (0, 2, 2): 1342951214760,
    (0, 2, 3): 24942292830,
    (0, 3, 0): 231550975244160,
    (0, 3, 1): 17079846472260,
    (0, 3, 2): 405569864700,
    (0, 4, 0): 83249611885440,
    (0, 4, 1): 3437795481120,
    (1, 0, 1): 21599549959680,
    (1, 0, 2): 1530110369970,
    (1, 0, 3): 47146007106,
    (1, 0, 4): 633524346,
    (1, 1, 0): 296010013178880,
    (1, 1, 1): 29593061550360,
    (1, 1, 2): 1141305559560,
    (1, 1, 3): 18449506530,
    (1, 2, 0): 298295386028640,
    (1, 2, 1): 19433550450600,
    (1, 2, 2): 417525798690,
    (1, 3, 0): 167689324202400,
    (1, 3, 1): 6295881271680,
    (1, 4, 0): 44691341254560,
    (2, 0, 0): 38108993674752,
    (2, 0, 1): 12189126483072,
    (2, 0, 2): 520785727560,
    (2, 0, 3): 6891467310,
    (2, 1, 0): 155152242685440,
    (2, 1, 1): 10353921537960,
    (2, 1, 2): 191307916800,
    (2, 2, 0): 111473639877600,
    (2, 2, 1): 3724737896880,
    (2, 3, 0): 37155115277280,
    (3, 0, 1): 2311072283520,
    (3, 0, 2): 36110504430,
    (3, 1, 0): 27732867402240,
    (3, 1, 1): 866652106320,
    (3, 2, 0): 11266477382160,
    (0, 5, 0, 0): 2188308782499840,
    (1, 4, 0, 0): 237843052102656,
    (3, 2, 0, 0): 390774656143872,
    (4, 1, 0, 0): 354980702748672,
}


def lower_bound():
    parent = [(0, 0)]
    assert len(ROWS) == 10
    for a, b in ROWS:
        assert 0 <= a < 1 << N and 0 <= b < 1 << N
        parent += [(x ^ a, y ^ b) for x, y in parent]
    assert len(parent) == len(set(parent)) == 1024
    assert min((g | t).bit_count() for g, t in parent[1:512]) == 10
    assert min((g | (t & 65535)).bit_count() for g, t in parent[512:]) == 9

    words = []
    for i, (g, t) in enumerate(parent):
        assert g < 65536 and t >> 16 == i // 512
        assert (g | t).bit_count() >= D or i == 0
        if g.bit_count() == W:
            words.append("".join("ATCG"[2 * ((g >> j) & 1) + ((t >> j) & 1)]
                                 for j in range(N)))
    words.sort()
    assert len(words) == len(set(words)) == LOWER
    assert sum(x[-1] == "A" for x in words) == 396
    assert sum(x[-1] == "T" for x in words) == 192

    # Verify the actual strings, independently of the mask construction.
    hist = [0] * (N + 1)
    for i, x in enumerate(words):
        assert len(x) == 17 and set(x) <= set("ACGT")
        assert x.count("G") + x.count("C") == 8
        for j in range(i):
            distance = sum(map(ne, x, words[j]))
            assert 10 <= distance <= 17
            hist[distance] += 1
    assert sum(hist) == comb(LOWER, 2) and not any(hist[:D])
    assert hist[D:] == [42864, 0, 56448, 0, 63888, 0, 9378, 0]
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
    assert (psd, cells) == (47, 4)

    def score(r, j, t):
        return sum(c * kernel(i, r, j, t) for i, c in WEIGHTS.items())

    diag = score(0, 0, 0)
    scores = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1)
              if 2*r + j + t >= D]
    assert len(scores) == 206
    ceiling = m * diag + m * (m-1) * max(scores)
    assert guarantee > ceiling
    assert guarantee - ceiling == 39687292872235008
    return {"excluded": m, "pair_types": len(scores), "diagonal": diag,
            "max_off_diagonal": max(scores), "guarantee": guarantee,
            "ceiling": ceiling, "gap": guarantee - ceiling}


def main():
    assert (N, D, W) == (17, 10, 8)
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
