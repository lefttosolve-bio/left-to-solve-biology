"""Exact certificate for ordinary A_4^GC(19, 12, 9)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm
from operator import ne

N, D, W = 19, 12, 9
ROWS = (40102, 76557, 149075, 58162, 87148, 145561, 201620, 173409, 116938)
# Each key is the nine-bit input of one displaced C-ending word.
EXCHANGES = {
    51: ((28213, 433407), (91825, 425933)),
    297: ((150311, 513236), (160057, 370780), (184681, 520100)),
}


def letters(g, t):
    assert 0 <= g < 1 << N and 0 <= t < 1 << N
    return ''.join('ATCG'[2*((g >> j) & 1) + ((t >> j) & 1)] for j in range(N))


def distance(x, y):
    return sum(map(ne, x, y))


def lower_bound():
    low = [0]
    for row in ROWS:
        low += [v ^ row for v in low]
    assert len(low) == 512 and max(low) < 1 << 18
    base = []
    layer = {}
    for i, v in enumerate(low):
        if i.bit_count() % 2:
            continue
        # Split pairs have one GC position each. Equal pairs contribute 0 or 2.
        base.append(letters((513*i) ^ 511, v))
        if i.bit_count() == 4:
            layer[i] = letters(513*i + (1 << 18), v ^ 1539)
    assert len(base) == 256 and len(layer) == 126
    assert all(x[-1] == 'A' for x in base)
    assert all(x[-1] == 'C' for x in layer.values())
    seed = base + list(layer.values())
    assert all(distance(x, y) >= D for k, x in enumerate(seed) for y in seed[:k])
    extra = []
    for i, replacements in EXCHANGES.items():
        for g, t in replacements:
            x = letters(g, t)
            assert x[-1] == 'T'
            assert [y for y in seed if distance(x, y) < D] == [layer[i]]
            extra.append(x)
    words = sorted(base + [x for i, x in layer.items() if i not in EXCHANGES] + extra)
    assert len(words) == len(set(words)) == 385
    for x in words:
        assert len(x) == 19 and set(x) <= set('ACGT')
        assert x.count('G') + x.count('C') == 9
    hist = [0] * (N+1)
    for k, x in enumerate(words):
        for y in words[:k]:
            d = distance(x, y)
            assert d >= D
            hist[d] += 1
    assert hist[D] and sum(hist) == comb(len(words), 2)
    return words, hist


# Three indices denote a Gram kernel, four a pattern occupancy kernel.
COEFF = {
    (0, 0, 2): 1298333286524,
    (0, 0, 3): 53228632587,
    (0, 0, 4): 720407069,
    (0, 1, 0): 34921962687821,
    (0, 1, 1): 26971826984571,
    (0, 1, 2): 1306975240474,
    (0, 1, 3): 23818892122,
    (0, 2, 0): 181594205976680,
    (0, 2, 1): 19245881659067,
    (0, 2, 2): 562037710152,
    (0, 3, 0): 74827580467553,
    (0, 3, 1): 7584984965593,
    (0, 4, 0): 32308754595536,
    (1, 0, 0): 155208723056997,
    (1, 0, 1): 22963615603541,
    (1, 0, 2): 1137445486598,
    (1, 0, 3): 13642275471,
    (1, 1, 0): 405094767178749,
    (1, 1, 1): 24716989146826,
    (1, 1, 2): 438355758965,
    (1, 2, 0): 277047570656729,
    (1, 2, 1): 9276146338953,
    (1, 3, 0): 89051004853949,
    (2, 0, 1): 10904204675993,
    (2, 0, 2): 134619810815,
    (2, 1, 0): 150273570691038,
    (2, 1, 1): 3874526430012,
    (2, 2, 0): 59367336569300,
    (3, 0, 0): 16406789443043,
    (3, 0, 1): 164067894430,
    (3, 1, 0): 2625086310887,
    (0, 4, 0, 0): 1382814696688987,
    (3, 1, 0, 0): 432937311580192,
}
LIMIT = 2280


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
    floor = 0
    cells = 0
    for idx, coeff in COEFF.items():
        assert type(coeff) is int and coeff > 0
        assert len(idx) in (3, 4) and sum(idx) > 0
        assert all(type(i) is int and i >= 0 for i in idx)
        a, b, *tail = idx
        if len(idx) == 3:
            ell, = tail
            assert a + ell <= W and b + ell <= N-W
        else:
            c, d = tail
            assert a + c <= W and b + d <= N-W
            floor += coeff * collisions(idx, m)
            cells += 1
    assert cells == 2 and len(COEFF) == 33

    def score(r, j, t):
        return sum(c * kernel(idx, r, j, t) for idx, c in COEFF.items())

    diagonal = score(0, 0, 0)
    off = [score(r, j, t) for r in range(W+1)
           for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    assert len(off) == 242
    gap = floor - m*diagonal - m*(m-1)*max(off)
    assert gap == 670948483489765680 and gap > 0
    return dict(excluded=m, diagonal=diagonal, max_off=max(off),
                floor=floor, gap=gap, classes=len(off))


def main():
    words, hist = lower_bound()
    cert = upper_bound()
    high = cert["excluded"] - 1
    print(json.dumps(dict(problem="dna-codes-constant-gc-content",
                          table="GC", variant="ordinary-gc", n=N, d=D, w=W,
                          size=len(words), lower_bound=len(words), upper_bound=high,
                          min_distance=D, unordered_distances=hist,
                          upper_certificate=cert, words=words), separators=(',', ':')))
    print(json.dumps({"interval": [str(len(words)), str(high)]}))


if __name__ == "__main__":
    main()
