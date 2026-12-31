"""Exact certificate for A4(GC,RC) at (18,4,9)."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from functools import cache
from itertools import combinations, product
from math import comb, perm

N, D, W = 18, 4, 9
DIM = 1 << N
FULL = DIM - 1
LETTERS = "ATCG"
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

# The first and last six positions form the outer set.
A = (1, 26, 31, 55, 41, 20, 43, 61, 57, 58, 62, 41, 29, 35, 60, 22, 19, 9)
B = (71, 69, 112, 120, 100, 97, 95, 84, 107, 109, 81, 90, 103, 98, 127, 119, 65, 67)
INNER = 63 << 6
TARGET = 96
KEYS = 128
SIZE = 2048
M = 25006080


def rev(x):
    return int(f"{x:018b}"[::-1], 2)


def checks(columns):
    assert len(columns) == N and all(0 <= x < KEYS for x in columns)
    out = bytearray([0])
    for c in columns:
        out += bytes(x ^ c for x in out)
    assert len(out) == DIM
    return out


def pack(data):
    text = base64.b64encode(zlib.compress(data, 9))
    assert zlib.decompress(base64.b64decode(text, validate=True)) == data
    return text.decode("ascii")


def verify_alphabet():
    assert N == 18 and W == 9 and D == 4
    assert len(LETTERS) == 4 and set(LETTERS) == set("ACGT")
    # The 18 coordinate maps apply to the full Cartesian products below.
    for i in range(N):
        for g, t in product((0, 1), repeat=2):
            x, y = g << i, t << i
            assert 0 <= x < DIM and 0 <= y < DIM
            a = LETTERS[2*g+t]
            j = N-1-i
            b = LETTERS[2*((rev(x) >> j) & 1) + (((FULL ^ rev(y)) >> j) & 1)]
            assert COMP[a] == b and COMP[b] == a
            assert (a in "GC") == (b in "GC") == bool(g)
            for h, u in product((0, 1), repeat=2):
                assert (a != LETTERS[2*h+u]) == bool((g ^ h) | (t ^ u))


def dictionary(low):
    blocks = [[] for _ in range(KEYS)]
    mates = [-1]*KEYS
    for t, key in enumerate(low):
        u = FULL ^ rev(t)
        assert 0 <= t < DIM and 0 <= u < DIM and FULL ^ rev(u) == t
        if mates[key] == -1:
            mates[key] = low[u]
        assert mates[key] == low[u]
        blocks[key].append(t)
    assert sorted(mates) == list(range(KEYS))
    data = bytearray()
    for k, row in enumerate(blocks):
        assert len(row) == SIZE and mates[mates[k]] == k
        prev = 0
        for i, t in enumerate(row):
            assert low[t] == k and (i == 0 or prev < t)
            data.extend((prev ^ t).to_bytes(3, "little"))
            prev = t
    assert len(data) == DIM*3
    return blocks, mates, pack(data)


def construct(high, low, blocks, mates):
    # A block is the full Cartesian product of one high mask and one
    # enumerated dictionary row. Check its image under the involution.
    # Verify all possible letter columns of the dictionary, entry by
    # entry. Every selected block below consists of 18 such columns.
    classes = []
    for row in blocks:
        bits = []
        for i in range(N):
            col = bytes((t >> i) & 1 for t in row)
            for bit in (0, 1):
                letters = col.translate(bytes.maketrans(
                    bytes((0, 1)), LETTERS[2*bit:2*bit+2].encode("ascii")))
                assert len(letters) == SIZE
                assert set(letters) <= set(b"ACGT")
                assert letters.count(b"G") + letters.count(b"C") == SIZE*bit
            bits.append((0, 1))
        classes.append(bits)
    groups = {g: high[g] ^ TARGET for g in range(DIM)
              if g.bit_count() == W and (g & INNER).bit_count() % 2 == 1}
    records = bytearray()
    seen = set()
    count = self_four = 0
    for g, k in groups.items():
        h = rev(g)
        assert 0 <= g < DIM and 0 <= h < DIM and rev(h) == g and g != h
        assert g.bit_count() == h.bit_count() == W
        assert 0 <= k < KEYS and groups[h] == mates[k]
        columns = [pair[(g >> i) & 1] for i, pair in enumerate(classes[k])]
        assert len(columns) == N == 18 and sum(columns) == W == 9
        if g > h:
            continue
        assert g not in seen and h not in seen
        seen.update((g, h))
        # At class distance > 4, no low mask can realize distance 4.
        # Odd GC weight forces at least one unequal mirror pair.
        delta = g ^ h
        assert delta.bit_count() % 4 == 2
        if delta.bit_count() < D:
            for t in blocks[k]:
                u = FULL ^ rev(t)
                assert low[u] == groups[h]
                distance = (delta | (t ^ u)).bit_count()
                assert distance >= D
                self_four += distance == D
        records.extend(g.to_bytes(3, "little"))
        records.append(k)
        count += len(blocks[k])
    assert seen == set(groups) and self_four == 15360
    assert len(groups) == 24420 and count == M == len(records)//4*SIZE
    assert M > max(11202048, 11266112)
    return groups, pack(records), self_four


def distances(groups, low):
    # Index ALL possible short displacements by their GC part. A pair
    # producing (u,v) must have low keys differing by low[v].
    bad = {}
    n = 0
    for size in range(1, D):
        for support in combinations(range(N), size):
            for values in product((1, 2, 3), repeat=size):
                u = v = 0
                for i, value in zip(support, values, strict=True):
                    if value & 2:
                        u |= 1 << i
                    if value & 1:
                        v |= 1 << i
                assert (u | v).bit_count() == size
                bad.setdefault(u, set()).add(low[v])
                n += 1
    assert n == sum(comb(N, j)*3**j for j in range(1, D)) == 23463
    assert 0 not in bad[0]  # covers every distinct pair in a single row
    near = [(u, keys) for u, keys in bad.items() if u.bit_count() == 2]
    assert len(near) == comb(N, 2)
    # Same weight forces even GC distance. Distinct GC masks outside
    # this list are at distance >= 4 on their own.
    adjacent = 0
    for g, k in groups.items():
        for u, keys in near:
            h = g ^ u
            if g < h and h in groups:
                assert k ^ groups[h] not in keys
                adjacent += 1
    size = SIZE
    far = comb(len(groups), 2) - adjacent
    total = len(groups)*comb(size, 2) + (adjacent + far)*size**2
    assert adjacent == 525690
    assert far >= 0 and total == comb(2*M, 2)
    return adjacent, total


DUAL = {
    (0, 0): [0, 0, 11541753441792000, 1626739483824000, 152941318992000, 12394205591040, 973262939040, 78898299480, 6276001095],
    (1, 0): [2768623681130496000, 957082902412492800, 143145459735667200, 15109784603136000, 1382630174784000, 125883213765120, 13031309150496, 1837477746624, 485143049820],
    (1, 1): [4398511131695923200, 1157035923390816000, 160742038321612800, 16967933294400000, 1628977489977600, 163227930740784, 19826853723040, 3604964264616, 1265373545150],
    (2, 0): [7296568938490406400, 2048468219066304000, 290395089386438400, 30508221040070400, 2844691981160400, 267827370462288, 29220662622060, 4819433744268],
    (2, 1): [20667503554390425600, 4991191794196070400, 678681866797056000, 72797301061632000, 7332626248496640, 803074911754752, 115141493795328, 29988869676480],
    (2, 2): [15638945054745600000, 3710352993744384000, 503142952523904000, 54126872950026240, 5449778102845440, 587354007240000, 80879523444720, 19852314973920],
    (3, 0): [22299698032148275200, 5636141774458675200, 791875464686208000, 87154473117600000, 8961532266960000, 1001121875417664, 155294943948144],
    (3, 1): [35983615684101120000, 8794100731905216000, 1235695725633600000, 139527737563032000, 15136303858079040, 1866417198445800, 354095243381880],
    (3, 2): [57977838639737856000, 13770837106016256000, 1914075018955008000, 215464727124541440, 23199877461720960, 2757814945966080, 464398147493280],
    (3, 3): [37271855053375488000, 8952747838594560000, 1261234360944230400, 142516838689505280, 14706643023072000, 1357681937451840],
    (4, 0): [43022554580855808000, 11160893386098892800, 1635645097193184000, 188355583948896000, 19497740930740800, 1454557360576320],
    (4, 1): [73969005588387840000, 18556368374283264000, 2749462624254528000, 336820204611072000, 41272725602908800, 6362455417718400],
    (4, 2): [81869205861660672000, 20102360967456768000, 2886679338850944000, 329394766405985280, 32482722111840000, 1104996983650560],
    (4, 3): [113415786731520000000, 27886850561396736000, 4055306695824384000, 469676709479577600, 45310343965286400],
    (4, 4): [56988557307601920000, 14658874836634828800, 2252275040003788800, 278353200565440000, 28517001364051200],
    (5, 0): [110607613344442368000, 30155798254159872000, 4824062558497728000, 622926543343104000, 62544859833456000],
    (5, 1): [121169875058878464000, 32566696085033510400, 5188687276400409600, 670398655870944000, 67492917155664000],
    (5, 2): [142641813509269401600, 36883904870082816000, 5604266093371545600, 644346460171814400, 20190812544302400],
    (5, 3): [123989649659869593600, 32467117313952921600, 4973243850102528000, 556706401130880000],
    (5, 4): [131163270578436096000, 36260565019744665600, 6195406495614336000, 915793502367744000, 146465784258393600],
    (5, 5): [31077396355048243200, 15314197800251750400, 5079788113720320000, 1797012916412313600, 898506458206156800],
    (6, 0): [214945353670089369600, 63342466695783475200, 10233781942970476800, 368869537638201600],
    (6, 1): [259439541785948160000, 76566547623960576000, 13501166458171392000, 1566183490679808000],
    (6, 2): [177738857394197299200, 50160837331609804800, 7603018849730304000],
    (6, 3): [173121690322893312000, 52116448308148224000, 9698068931283532800, 1477892696549068800],
    (6, 4): [86040299786208768000, 46260004415495270400, 17298546838949376000, 8123554062470246400],
    (6, 5): [14348367333780480000, 53069706282629836800, 33005233859857459200, 20136373048471680000],
    (6, 6): [0, 98871056840844288000, 74153292630633216000, 49435528420422144000],
    (7, 0): [629945336578102272000, 206021980782019584000, 24485930108640000000],
    (7, 1): [413719323901019136000, 134514110534836032000, 13905910610399808000],
    (7, 2): [296961640459900416000, 95212790471006208000, 9520134389910144000],
    (7, 3): [101694732301274112000, 78409003785944832000, 46113973130953728000],
    (7, 4): [31651887445161984000, 115363076085024768000, 104014430433897984000],
    (7, 5): [0, 299476232014063104000, 298331007417451008000],
    (7, 6): [0, 540834472105095168000, 540834472105095168000],
    (7, 7): [419039093757892608000, 907505661363485184000, 802745887924012032000],
    (8, 0): [1186452682090131456000],
    (8, 1): [941628164270137344000, 191226216405159936000],
    (8, 3): [0, 436050734225154048000],
    (8, 4): [13884080912013312000, 1200336763002144768000],
    (8, 5): [0, 1622503416315285504000],
    (8, 6): [772772108358362112000, 3145677472538625024000],
    (8, 7): [706221123202603008000, 3515177221608019968000],
    (8, 8): [0, 1779679023135197184000],
    (9, 2): [86836194867502080000],
    (9, 3): [4610928720315101184000],
    (9, 4): [5889138088231157760000],
    (9, 5): [10864533669429952512000],
    (9, 6): [8746870937479234560000],
    (9, 7): [11685871783829827584000],
}
CELLS = {(7, 1, 0, 8): 25863563775550685184000, (7, 5, 0, 0): 18763359790892580864000}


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
    # Exclude a doubled code of this size.
    m = 166189222
    raw = {(a, b, ell): v for (a, b), row in DUAL.items()
           for ell, v in enumerate(row) if v}
    raw.update(CELLS)
    for idx, v in raw.items():
        a, b, *tail = idx
        assert 0 <= a <= W and 0 <= b <= N-W and v > 0
        if len(tail) == 1:
            assert 0 <= tail[0] <= min(W-a, N-W-b)
        else:
            c, d = tail
            assert 0 <= c <= W-a and 0 <= d <= N-W-b
        diag = kernel(idx, 0, 0, 0)
        assert diag > 0

    def score(r, j, t):
        return sum(c*(kernel(idx, r, j, t) + kernel(idx, r, t, j)) for idx, c in raw.items())

    # r changes of class each way, j GC mismatches and t AT mismatches.
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    cap = m*score(0, 0, 0) + m*(m-1)*max(values)
    floor = 2*sum(raw[idx]*collisions(idx, m) for idx in CELLS)
    assert len(raw) == 201 and len(values) == 372
    assert score(0, 0, 0) == 2091864440156632438413312000
    assert max(values) == 1602654906488832000
    assert floor - cap == 3979953604150382119919616000
    assert floor > cap and m % 2 == 0
    return m//2 - 1


def main():
    verify_alphabet()
    high, low = checks(A), checks(B)
    blocks, mates, data = dictionary(low)
    groups, records, self_four = construct(high, low, blocks, mates)
    adjacent, total = distances(groups, low)
    upper = upper_bound()
    assert M <= upper == 83094610
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W,
                         "size": M, "doubled_pairs_checked": total,
                         "gc_distance_two_block_pairs": adjacent,
                         "self_distance_four": self_four,
                         "encoding": "ATCG, LE24 masks, 8-bit keys, XOR deltas, zlib/base64",
                         "words": {"groups": records, "blocks": data}},
                        separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(upper)]})
    assert len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)


if __name__ == "__main__":
    main()
