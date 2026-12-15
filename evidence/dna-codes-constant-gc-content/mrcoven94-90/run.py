"""Integer certificates for the single GC,RC cell (19, 12, 9)."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm
from operator import ne

N, D, W, M = 19, 12, 9, 115
COMP = str.maketrans("ACGT", "TGCA")
ALPHABET = "ATCG"
TAGS = """
GGG CCC GTT GTT CTA GTT GTG AAA TTT TCC TCC AAA
TTT TCC GGA TTT CAC AAA GGT TTT GTG AAA AAT ATT
ATT CAG CAG AAT CTG AAT AAT CGA CTT CCG CCG CTT
CGG CCG AAG GAA CTT AAG AAG AAG AAG TTC CAA CGC
GAT CGC TCT CAA CAA TTG CGC TTG AGA CGC TAT ATA
TAT GCT GCT CTC GAG ATA TAT CTC GAG ATA ATA CCA
TAA TAA TAA CCT TGG TAA TAA TGG TGG TTA TAA GCC
ATG GGC CAT GGC GCC GTA TAC GGC CAT TAC GGC
""".split()
EXTRA = """
GTAGTCCGTAGATTAGAGG
TCTGTTTCATCAGCCCATG
CGATATGTCGTTTTACGCG
CCTGAGTGTTTACGGTACT
CTTACACCTCATTGTCCTG
GCGGCGAAGATTTATAGAG
TGACCCTTAGCAACCTGAA
ACAGCCTAGCCATAACTCA
TTGCCCGCTGTAGAAGATT
GGTGAAACCGTTGAGCATA
ATGGTTAGTGATCTTCCCC
TTGCGAGTCGATTGTGGAA
TAATAAGGCACCACCATGC
ATCATCCCAGGCCAGAAAT
CAACGTGGTCAAACAAGAG
CTTCAAGAGGTATCCAAGG
ACGGGAGTTACTAGAATCG
GGGCCTCCAATAAGAATAC
ATACAGACACACAAGCTCG
CCCGCTGTAGTTAAGTAAC
""".split()


def rc(s):
    return s[::-1].translate(COMP)


def mul(a, b):
    # Polynomial basis, omega**2 = omega + 1.
    z = (a if b & 1 else 0) ^ (2*a if b & 2 else 0)
    return z ^ 7 if z & 4 else z


def seed():
    # The 16 evaluation points are arranged in eight x, x+1 pairs.
    result = []
    for i in range(256):
        a, b, c, e = ((i >> j) & 3 for j in (6, 4, 2, 0))
        partner = (64*a + 16*b + 4*(c ^ a) + (e ^ a ^ b))
        if i >= partner:
            continue
        core = []
        for j in range(16):
            x, y = j % 4, j // 4
            q = mul(x, x) ^ mul(x, y) ^ mul(2, mul(y, y))
            f = mul(a, q) ^ mul(b, x) ^ mul(c, y) ^ e
            scale = 1 + (343 // 3**(j//2)) % 3
            core.append(ALPHABET[mul(f, scale) ^ (j & 1)])
        w = sum(ch in "CG" for ch in core)
        if 6 <= w <= 9:
            tag = TAGS[len(result)]
            assert len(tag) == 3
            result.append("".join(core[::2]) + tag + "".join(core[1::2][::-1]))
    assert len(result) == len(TAGS) == 95
    return result


def distance(x, y):
    return sum(map(ne, x, y))


def lower():
    assert (N, D, W, M) == (19, 12, 9, 115) and M > 99
    reps = sorted(seed() + EXTRA)
    mates = [rc(x) for x in reps]
    full = reps + mates
    assert len(reps) == M and len(set(full)) == len(full) == 2*M
    for s in full:
        assert len(s) == N and set(s) <= set("ACGT")
        assert s.count("G") + s.count("C") == W
    own, pairs = [0]*(N+1), [0]*(N+1)
    for x, y in zip(reps, mates, strict=True):
        assert rc(y) == x
        h = distance(x, y)
        assert D <= h <= N and h % 2 == 1
        own[h] += 1
    # Includes each cross pair, each same-side pair, and each self mate.
    for i, x in enumerate(full):
        for j in range(i):
            h = distance(x, full[j])
            assert D <= h <= N
            pairs[h] += 1
    assert sum(own) == M and own[D:] == [0, 32, 0, 56, 0, 4, 0, 23]
    assert sum(pairs) == comb(2*M, 2) and pairs[D:] == [3212, 6852, 7498, 3230, 1410, 2014, 1908, 211]
    assert pairs[D] > 0
    return reps, own, pairs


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
    words, own, pairs = lower()
    certificate = upper_bound()
    assert certificate["excluded"] == 2280
    hi = (certificate["excluded"] - 1) // 2
    assert hi == 1139
    record = dict(table="GC,RC", n=N, d=D, w=W, size=M, upper_bound=hi,
                  words=words, self_distances=own, unordered_distances=pairs,
                  upper_certificate=certificate)
    first = json.dumps(record, separators=(",", ":"))
    last = json.dumps({"interval": [str(M), str(hi)]})
    assert len(first.encode()) + len(last.encode()) + 2 < 950000
    print(first)
    print(last)


if __name__ == "__main__":
    main()
