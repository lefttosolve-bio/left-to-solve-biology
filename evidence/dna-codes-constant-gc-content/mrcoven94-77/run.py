"""Integer certificate for the ordinary constant-GC cell (17, 9, 8)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N, D, W = 17, 9, 8
SIZE = 1888
SHIFT = 6144

# Binary generator rows in GC and within-class bit planes.
ROWS = (
    (55512, 257),
    (57825, 53456),
    (25186, 64250),
    (31354, 16448),
    (31868, 15420),
    (48316, 2056),
    (4618, 953),
    (3631, 3940),
    (5846, 7722),
    (4310, 3020),
    (6850, 67593),
    (67947, 3318),
)

# Triples label Gram kernels. Quadruples label occupancy kernels.
WEIGHTS = {
    (0, 0, 2): 25601167210730,
    (0, 0, 3): 2025895316677,
    (0, 0, 4): 96218674307,
    (0, 0, 5): 3273324910,
    (0, 0, 6): 68536803,
    (0, 0, 8): 906476,
    (0, 1, 0): 760750123179073,
    (0, 1, 1): 425943963695793,
    (0, 1, 2): 40745955340467,
    (0, 1, 3): 2181669558984,
    (0, 1, 4): 79463033676,
    (0, 1, 5): 1829483259,
    (0, 1, 8): 2068143,
    (0, 2, 0): 2796972581618977,
    (0, 2, 1): 502997490064023,
    (0, 2, 2): 35680733862617,
    (0, 2, 3): 1472819419857,
    (0, 2, 4): 34272901482,
    (0, 2, 7): 12697349,
    (0, 3, 0): 2683627294921936,
    (0, 3, 1): 382430037639268,
    (0, 3, 2): 21596151312141,
    (0, 3, 3): 577368171466,
    (0, 3, 5): 74422168,
    (0, 4, 0): 906121628877528,
    (0, 4, 1): 145212369239051,
    (0, 4, 2): 5740040474764,
    (0, 4, 4): 9238396305,
    (0, 5, 1): 42230518588082,
    (0, 6, 1): 2596925452603,
    (1, 0, 0): 2135676786672201,
    (1, 0, 1): 502067502675075,
    (1, 0, 2): 41451703238471,
    (1, 0, 3): 2050708207461,
    (1, 0, 4): 68730415406,
    (1, 0, 5): 1374714964,
    (1, 0, 6): 7127407,
    (1, 0, 7): 6542126,
    (1, 1, 0): 5416222416462291,
    (1, 1, 1): 666543562859688,
    (1, 1, 2): 39661488689716,
    (1, 1, 3): 1467664549913,
    (1, 1, 4): 31289143569,
    (1, 1, 7): 2837102,
    (1, 2, 0): 5587923912936216,
    (1, 2, 1): 550015167151941,
    (1, 2, 2): 25323965958188,
    (1, 2, 3): 597782174713,
    (1, 2, 6): 120210429,
    (1, 3, 0): 3858108416438932,
    (1, 3, 1): 300246474942593,
    (1, 3, 2): 8759225180740,
    (1, 3, 5): 1798877278,
    (1, 4, 0): 1546420550984111,
    (1, 4, 1): 77022010504716,
    (1, 4, 4): 12440416239,
    (1, 5, 0): 244627901373032,
    (1, 6, 1): 8792839478706,
    (1, 7, 0): 308485425258122,
    (1, 9, 0): 505587240550723,
    (2, 0, 0): 3071772452751185,
    (2, 0, 1): 459151222705959,
    (2, 0, 2): 29017169321338,
    (2, 0, 3): 1048460529657,
    (2, 0, 4): 18589689631,
    (2, 0, 6): 59465714,
    (2, 1, 0): 4661241182237748,
    (2, 1, 1): 456229915315377,
    (2, 1, 2): 20256111912866,
    (2, 1, 3): 449129510588,
    (2, 2, 0): 3745243380192106,
    (2, 2, 1): 277360885485386,
    (2, 2, 2): 7390863855236,
    (2, 2, 5): 794808975,
    (2, 3, 0): 2072573014480739,
    (2, 3, 1): 99515217107650,
    (2, 3, 4): 11651040134,
    (2, 4, 0): 511180191741101,
    (2, 4, 3): 223977415872,
    (2, 5, 2): 1728460104774,
    (2, 6, 0): 46403624091134,
    (3, 0, 0): 1373123282317885,
    (3, 0, 1): 223649812754257,
    (3, 0, 2): 11916153940338,
    (3, 0, 3): 205644671708,
    (3, 1, 0): 1854268369784048,
    (3, 1, 1): 150009559838655,
    (3, 1, 2): 4151591859565,
    (3, 1, 4): 2084954426,
    (3, 2, 0): 1246283099588510,
    (3, 2, 1): 57690703910440,
    (3, 3, 0): 409661217503014,
    (3, 3, 3): 165644354230,
    (3, 4, 2): 723708234283,
    (3, 4, 5): 33991042466,
    (3, 5, 1): 6928475012219,
    (3, 6, 0): 111407092695791,
    (4, 0, 1): 70085917104947,
    (4, 1, 0): 194642003083800,
    (4, 1, 1): 25082968300937,
    (4, 1, 3): 29517821751,
    (4, 2, 0): 86324765861367,
    (4, 3, 2): 834151414771,
    (4, 4, 1): 779713944240,
    (5, 0, 0): 556107839360952,
    (5, 2, 1): 5107756300089,
    (5, 4, 0): 27633284746026,
    (7, 1, 0): 778183283856064,
    (7, 8, 0): 497274870355549,
    (8, 0, 0): 4792681396507276,
    (8, 9, 0): 22349576247220812,
    (0, 6, 0, 0): 41511010335412504,
    (1, 5, 0, 0): 30594041654773684,
    (3, 3, 0, 0): 234381780398284,
    (4, 0, 2, 0): 2522395626317892,
    (4, 2, 0, 0): 13481220255937514,
}
EXCLUDED = 29058
GAP = 333557404200660431172


def lower_bound():
    assert len(ROWS) == 12 and 0 <= SHIFT < 1 << N
    parent = [(0, 0)]
    for a, b in ROWS:
        assert 0 <= a < 1 << N and 0 <= b < 1 << N
        parent += [(g ^ a, t ^ b) for g, t in parent]
    assert len(parent) == len(set(parent)) == 4096
    assert min((g | t).bit_count() for g, t in parent[1:]) == D
    words = []
    for h, t in parent:
        g = h ^ SHIFT
        if g.bit_count() == W:
            words.append("".join("ATCG"[2*((g >> j) & 1) + ((t >> j) & 1)]
                                 for j in range(N)))
    words.sort()
    assert len(words) == len(set(words)) == SIZE
    assert SIZE > max(1530, 2*579, 2*880)

    # Re-encode the literal output. Each letter occupies its own four-bit
    # field with exactly one bit set. Unequal letters give two XOR bits.
    packed = []
    for word in words:
        assert len(word) == 17 and set(word) <= set("ACGT")
        assert word.count("C") + word.count("G") == 8
        packed.append(sum(1 << (4*j + "ACGT".index(ch))
                          for j, ch in enumerate(word)))
    assert len(set(packed)) == SIZE
    hist = [0] * (N+1)
    for i, x in enumerate(packed):
        for y in packed[:i]:
            distance = (x ^ y).bit_count() // 2
            assert 9 <= distance <= 17
            hist[distance] += 1
    assert hist[D] > 0 and not any(hist[:D])
    assert sum(hist) == comb(SIZE, 2)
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
    m = EXCLUDED
    assert m == 29058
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
    assert (psd, cells) == (111, 5)

    def score(r, j, t):
        return sum(c * kernel(i, r, j, t) for i, c in WEIGHTS.items())

    diag = score(0, 0, 0)
    scores = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1)
              if 2*r + j + t >= D]
    assert len(scores) == 235
    ceiling = m * diag + m * (m-1) * max(scores)
    assert guarantee > ceiling
    assert guarantee - ceiling == GAP
    return {"excluded": m, "pair_types": len(scores), "diagonal": diag,
            "max_off_diagonal": max(scores), "guarantee": guarantee,
            "ceiling": ceiling, "gap": guarantee - ceiling}


def main():
    assert (N, D, W) == (17, 9, 8)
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
