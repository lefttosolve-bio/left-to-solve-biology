"""Integer certificates for the ordinary constant-GC cell (18,4,9)."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from functools import cache
from itertools import combinations, product
from math import comb, perm

N, D, W = 18, 4, 9
M = 50372608
WIDTH = 2048
DIM = 1 << N
LEFT = (1 << 14) - 1
LETTERS = b"ATCG"
A = (16, 26, 1, 19, 48, 20, 63, 9, 38, 0, 22, 58, 24, 49, 0, 3, 4, 16)
B = (64, 65, 93, 115, 73, 104, 66, 87, 83, 119, 98, 84, 114, 123, 86, 88, 113, 127)


def linear(labels):
    assert len(labels) == N and all(0 <= h < 128 for h in labels)
    table = bytearray([0])
    for h in labels:
        table += bytes(x ^ h for x in table)
    assert len(table) == DIM
    return table


def pack(data):
    encoded = base64.b64encode(zlib.compress(data, 9))
    assert zlib.decompress(base64.b64decode(encoded, validate=True)) == data
    return encoded.decode("ascii")


def make_list(high, low):
    assert (N, D, W) == (18, 4, 9) and set(LETTERS) == set(b"ACGT")
    for a, b in product(range(4), repeat=2):
        assert (LETTERS[a] in b"CG") == (a >> 1 == 1)
        assert (LETTERS[a] != LETTERS[b]) == bool((a ^ b) & 3)

    # Store all low masks grouped by checksum, in increasing order.
    blocks = [[] for _ in range(128)]
    for t, key in enumerate(low):
        blocks[key].append(t)
    data = bytearray()
    columns = []
    for key, row in enumerate(blocks):
        assert len(row) == WIDTH
        prev = 0
        for i, t in enumerate(row):
            assert 0 <= t < DIM and low[t] == key and (not i or prev < t)
            data.extend((prev ^ t).to_bytes(3, "little"))
            prev = t
        # Both possible versions of every letter column, indexed by g_i.
        columns.append([[bytes(LETTERS[2*b + ((t >> j) & 1)] for t in row)
                         for b in (0, 1)] for j in range(N)])
    assert len(data) == 3*DIM
    groups = {}
    records = bytearray()
    alphabet = bytes.maketrans(b"ACGT", b"1111")
    for g in range(DIM):
        if g.bit_count() != W or (g & LEFT).bit_count() % 2 != 1:
            continue
        key = high[g]
        assert 0 <= g < DIM and g not in groups
        groups[g] = key
        records.extend(g.to_bytes(3, "little"))
        records.append(key)
        # Check all WIDTH words at once, column by column.
        weight = 0
        assert len(columns[key]) == 18
        for j, pair in enumerate(columns[key]):
            bit = (g >> j) & 1
            col = pair[bit]
            assert len(col) == WIDTH and col.translate(alphabet) == b"1"*WIDTH
            assert col.count(b"C") + col.count(b"G") == bit*WIDTH
            weight += bit
        assert weight == 9
    assert len(groups) == 24596 and len(records) == 4*len(groups)
    assert len(groups)*WIDTH == M > max(26357760, 2*11266112, 2*11232288, 2*25006080)
    # Decode the two streams and verify all block identifiers and low masks.
    for i, (g, k) in enumerate(groups.items()):
        assert int.from_bytes(records[4*i:4*i+3], "little") == g
        assert records[4*i+3] == k
    for k, row in enumerate(blocks):
        t = 0
        for i, expected in enumerate(row):
            pos = 3*(k*WIDTH+i)
            t ^= int.from_bytes(data[pos:pos+3], "little")
            assert t == expected
    return groups, dict(groups=pack(records), blocks=pack(data))


def distances(groups, high, low):
    # Every possible difference of weight one through four, exactly once.
    bad = {}
    at_four = {}
    for h in range(1, D+1):
        count = 0
        for positions in combinations(range(N), h):
            for digits in product((1, 2, 3), repeat=h):
                u = v = 0
                for j, digit in zip(positions, digits, strict=True):
                    u |= (digit >> 1) << j
                    v |= (digit & 1) << j
                assert (u | v).bit_count() == h
                count += 1
                if h < D:
                    bad.setdefault(u, set()).add(low[v])
                elif high[u] == low[v]:
                    at_four[u] = at_four.get(u, 0) + 1
        assert count == comb(N, h)*3**h

    assert 0 not in bad[0]  # All pairs of distinct words in each block.
    near = [(u, keys) for u, keys in bad.items() if u.bit_count() == 2]
    assert len(near) == comb(18, 2)
    adjacent = 0
    for g, k in groups.items():
        for u, keys in near:
            h = g ^ u
            if g < h and h in groups:
                assert k ^ groups[h] == high[u] and high[u] not in keys
                adjacent += 1
    # Remaining distinct block pairs have at least four class changes.
    far = comb(len(groups), 2) - adjacent
    assert adjacent == 635778 and far > 0
    checked = len(groups)*comb(WIDTH, 2) + (adjacent+far)*WIDTH**2
    assert checked == comb(M, 2) == 1268699793174528

    # Count ordered minimum pairs by the support of their class difference.
    @cache
    def starts(a, b):
        if a % 2 or (a+b) % 2:
            return 0
        # i,j are the numbers of set bits inside the changed left and
        # right positions. k counts set bits on unchanged left positions.
        return sum(comb(a, i)*comb(b, j)*comb(14-a, k)*comb(4-b, W-i-j-k)
                   for i in range(a+1) for j in range(b+1) if 2*(i+j) == a+b
                   for k in range(15-a) if (i+k) % 2 and 0 <= W-i-j-k <= 4-b)

    assert starts(0, 0) == len(groups)
    pairs = WIDTH*sum(n*starts((u & LEFT).bit_count(), (u >> 14).bit_count())
                      for u, n in at_four.items())
    assert pairs > 0 and pairs % 2 == 0
    return dict(unordered_pairs=checked, distance_four=pairs//2,
                adjacent_blocks=adjacent, far_blocks=far)


# Integer multipliers of the ordinary-space dual from #659. Each row
# lists ell starting at zero. CELLS gives the two occupancy coefficients.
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
    m = 166189221
    assert N == 2*W == 18 and D == 4
    raw = {(a, b, ell): v for (a, b), row in DUAL.items()
           for ell, v in enumerate(row) if v}
    raw.update(CELLS)
    for idx, value in raw.items():
        assert type(value) is int and value > 0
        assert all(type(i) is int and i >= 0 for i in idx)
        a, b, *tail = idx
        if len(tail) == 1:
            assert max(a, b)+tail[0] <= W
        else:
            c, d = tail
            assert max(a+c, b+d) <= W

    def score(r, j, t):
        return sum(c*(kernel(key, r, j, t)+kernel(key, r, t, j))
                   for key, c in raw.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(W-r+1) if 2*r+j+t >= D]
    assert len(raw) == 201 and len(values) == 372
    peak = max(values)
    floor = 2*sum(c*collisions(key, m) for key, c in CELLS.items())
    cap = m*diag + m*(m-1)*peak
    assert diag == 2091864440156632438413312000 and peak == 1602654906488832000
    assert floor - cap == 1896467072797956100958208000 > 0
    return m-1, dict(excluded=m, diagonal=diag, peak=peak, floor=floor,
                     cap=cap, gap=floor-cap)


if __name__ == "__main__":
    high, low = linear(A), linear(B)
    groups, words = make_list(high, low)
    checks = distances(groups, high, low)
    upper, proof = upper_bound()
    assert M <= upper == 166189220
    record = json.dumps(dict(table="GC", n=N, d=D, w=W, min_distance=D,
                             size=M, lower_bound=M, upper_bound=upper,
                             checks=checks, certificate=proof,
                             encoding="ATCG, LE24 masks, byte keys, XOR deltas, zlib/base64",
                             words=words), separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(upper)]})
    assert record.isascii() and len(record)+len(claim)+2 < 950000
    print(record)
    print(claim)
