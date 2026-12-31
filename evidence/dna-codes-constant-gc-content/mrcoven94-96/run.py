"""An ordinary GC(18,5,9) list and two integer certificates."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from functools import cache
from itertools import combinations
from math import comb, perm

N, D, W, M = 18, 5, 9, 6223360
F = (1 << N) - 1
P, Q = 32471, 241144
GEN = (3, 1, 3, 0, 1, 3, 1)
ABC = b'ATCG'


def span(rows):
    out = [0]
    for v in rows:
        out.extend([a ^ v for a in out])
    return out


def generators():
    assert P | Q == F
    rows = []
    for i in range(12):
        a = sum((x & 1) << (i+j) for j, x in enumerate(GEN))
        b = sum((x >> 1) << (i+j) for j, x in enumerate(GEN))
        for x, y in ((a, b), (b, a ^ b)):
            g = (x & P) ^ (y & Q)
            t = (y & P) | (x & (F ^ P))
            rows.append((g << N) | t)
    # Reduce from the highest bit. First 17 pivots are the free GC bits.
    r = 0
    for j in reversed(range(2*N)):
        p = next((i for i in range(r, len(rows)) if rows[i] >> j & 1), None)
        if p is None:
            continue
        rows[p], rows[r] = rows[r], rows[p]
        for i, v in enumerate(rows):
            if i != r and v >> j & 1:
                rows[i] ^= rows[r]
        r += 1
    assert r == len(rows) == 24
    assert [v >> N for v in rows] == [(1 << j) | 1 for j in range(17, 0, -1)] + [0]*7
    kernel = span(rows[17:])
    assert len(kernel) == len(set(kernel)) == 128 and kernel[0] == 0
    lifts = span([v & F for v in rows[:17][::-1]])
    assert len(lifts) == 1 << 17 and lifts[0] == 0
    return kernel, lifts


def packet(data):
    return base64.b64encode(zlib.compress(data, 6)).decode('ascii')


def unpack(data):
    return zlib.decompress(base64.b64decode(data, validate=True))


def word_list(kernel, lifts):
    # Four literal 128-letter blocks per column. A byte selects one block.
    assert set(ABC) == set(b'ACGT') and len(ABC) == 4
    masks = [g for g in range(F+1) if g.bit_count() == W]
    assert len(masks) == comb(N, W) and M == 128*len(masks)
    words = []
    for j in range(N):
        table = b''.join(bytes(ABC[c ^ ((s >> j) & 1)] for s in kernel)
                         for c in range(4))
        indices = bytes(2*((g >> j) & 1) + ((lifts[g >> 1] >> j) & 1) for g in masks)
        words.append([packet(table), packet(indices)])
    # Read the exact blocks that go to stdout, including their order.
    tables, codes = [], []
    assert len(words) == N
    for j, (blocks, stream) in enumerate(words):
        table, indices = unpack(blocks), unpack(stream)
        assert len(table) == 512 and set(table) == set(b'ACGT')
        assert len(indices) == len(masks) and max(indices) <= 3
        tables.append([table[i:i+128] for i in range(0, 512, 128)])
        for c, block in enumerate(tables[-1]):
            assert all(ch == ABC[c ^ ((s >> j) & 1)]
                       for ch, s in zip(block, kernel, strict=True))
        codes.append(indices)
    previous, count = -1, 0
    for g, row in zip(masks, zip(*codes, strict=True), strict=True):
        assert previous < g <= F and g.bit_count() == W
        previous = g
        # Thus every recovered word is exactly (g, lifts[g>>1] XOR s).
        assert sum((c >> 1) << j for j, c in enumerate(row)) == g
        assert sum((c & 1) << j for j, c in enumerate(row)) == lifts[g >> 1]
        cols = [tab[c] for tab, c in zip(tables, row, strict=True)]
        group = list(map(bytes, zip(*cols, strict=True)))
        assert len(group) == len(set(group)) == 128
        for w in group:
            assert len(w) == N and w.count(b'C') + w.count(b'G') == W
            assert w.count(b'A') + w.count(b'T') == N-W
        count += len(group)
    assert count == M
    return words


def all_pairs(kernel, lifts):
    hist = [0]*(N+1)
    patterns = 0
    for i, t in enumerate(lifts):
        h = (i << 1) | (i.bit_count() & 1)
        r = h.bit_count()
        assert r % 2 == 0 and h <= F and t <= F
        # For this class difference exactly half the flipped bits start GC.
        multiplicity = 128*comb(r, r//2)*comb(N-r, W-r//2)
        assert multiplicity > 0
        bins = [0]*(N+1)
        for s in kernel:
            bins[(h | (t ^ s)).bit_count()] += 1
        assert bins[0] == int(i == 0) and not any(bins[1:D])
        for k, b in enumerate(bins):
            hist[k] += multiplicity*b
        patterns += sum(bins)
    assert patterns == 1 << 24 and hist[0] == M and sum(hist) == M*M
    hist[0] = 0
    assert hist[D] and not any(hist[:D]) and all(v % 2 == 0 for v in hist)
    hist = [v//2 for v in hist]
    assert sum(hist) == comb(M, 2)
    return hist


def covering(kernel, lifts):
    # Reduce the difference from the lift of the proposed mask modulo the kernel.
    reps = set(range(4096)) - {i for i in range(4096) if i & 1024}
    assert len(reps) == 2048 and all((s & 0x3f400) != 0 for s in kernel[1:])
    pairs = [(i, j, (1 << i) | (1 << j)) for i, j in combinations(range(N), 2)]
    hard = 0
    for z in reps:
        if any((z ^ s).bit_count() < D for s in kernel):
            continue
        hard += 1
        comp = [1 << i for i in range(N)]
        for i, j, h in pairs:
            if comp[i] == comp[j]:
                continue
            y = z ^ lifts[h >> 1]
            if any((h | (y ^ s)).bit_count() < D for s in kernel):
                # Avoiding a neighbor requires g_i = g_j.
                part = comp[i] | comp[j]
                if part.bit_count() > W:
                    break
                comp = [part if a & part else a for a in comp]
        else:
            raise AssertionError("missing covering witness")
    assert hard == 371
    return comb(N, W)*(1 << N)


def family():
    # Polynomial remainder columns of the length-21 parent.
    def times_u(y):
        a, b = y & 1365, (y >> 1) & 1365
        return b | ((a ^ b) << 1)

    cols = [1 << (2*i) for i in range(6)]
    for _ in range(15):
        v = 0
        for c, x in zip(GEN[:-1], cols[-6:], strict=True):
            if c & 1:
                v ^= x
            if c & 2:
                v ^= times_u(x)
        cols.append(v)
    rows = []
    for i in range(12):
        a = sum(((x >> i) & 1) << j for j, x in enumerate(cols))
        b = sum(((times_u(x) >> i) & 1) << j for j, x in enumerate(cols))
        rows.append(a | (b << 21))
    checks = span(rows)
    assert len(set(checks)) == 4096
    short = [(x & F, (x >> 21) & F) for x in checks]
    assert (P, Q) in short
    all21 = (1 << 21)-1
    supports = [((x >> 21) | x) & all21 for x in checks]
    assert min(s.bit_count() for s in supports[1:]) == 12
    assert sum(comb(s.bit_count(), N) for s in supports) == 7623
    small = {s for s in supports if s.bit_count() == 12}
    assert len(small) == 63 and all((a | b) != all21 for a in small for b in small)
    # If no full parity check, at most seven nonconstant characters.
    assert sum((9 + (1 << j)-1) >> j for j in range(4)) > N
    coeff = [sign(N, i, W) for i in range(N+1)]
    assert coeff[0] == -coeff[N] == comb(N, W)
    assert max(map(abs, coeff[9:N])) == 2860
    assert (coeff[0]+7*2860)*64 < M == 2*coeff[0]*64
    return M


DUAL = {
    (0, 0): [0, 0, 2511616587072929, 314080354545121, 26312197769866, 1915079830284, 136736161491, 10254910129, 771731679],
    (1, 0): [730354332582744342, 208378882215464292, 26680667261667798, 2434462355878635, 193773090373826, 15457191031021, 1415347998291, 178847438609, 43311912240],
    (1, 1): [1189231029974136298, 245556111626805709, 27711792069890929, 2404216472339874, 190105189835036, 15612423917137, 1535152502866, 223582990633, 65868099153],
    (2, 0): [1780815806009518205, 390913823897014609, 45134569335892651, 3920940817845864, 305124309356001, 24185227274886, 2235284644884, 307838108907],
    (2, 1): [4524684936688437498, 865012984045137995, 94144841694917033, 8087530342851167, 647362751996000, 55169673021854, 5877628987026, 1073999593561],
    (2, 2): [3127968185914008536, 561392107270146214, 57822663770006932, 4690704248934977, 348441024943346, 25969923151050, 1901476140734],
    (3, 0): [4150520178527175011, 825702259344981633, 92476786241853943, 8179507322856009, 686596952680043, 65215108300347, 9558460773373],
    (3, 1): [6917466252204279509, 1267313899414083402, 133543201623009226, 11147319908891479, 862250489771598, 68475674055702, 5379022588944],
    (3, 2): [9592345716003780003, 1672415729804475326, 168092334248757470, 13292431635079913, 949003754251355, 62207467732927],
    (3, 3): [5385086437308948204, 850935750877099864, 73599553195151815, 4468825751350136, 180435813705090, 47044595115],
    (4, 0): [6714396503488930361, 1243203169666880574, 128489522920117307, 10058607019383760, 655293996175479, 17734354514527],
    (4, 1): [11725984300242280988, 2109618861549183661, 217993588304105257, 17468476413105790, 1159969930835143],
    (4, 2): [11919871368393569384, 1913743693186619564, 167672090535939245, 10177447238493358, 381506583713355],
    (4, 3): [14502662756927444849, 2163026727064669851, 164242303780643992, 6778853574219535, 0, 119447446206803],
    (4, 4): [6662680644309497673, 753038605762732404, 23754788160630765, 0, 2174163207675472, 1989345899654187],
    (5, 0): [13109541997842919746, 2348332907286551963, 232570683679777171, 17367124634110881, 1696301836982407],
    (5, 1): [16417887195228397254, 2742204453769470307, 243951315325538870, 13318759273948732],
    (5, 2): [17895064549607719002, 2713731193073110145, 200234753614153703, 5745086772354323],
    (5, 3): [14503599535624972976, 1578427553173941362, 30298918641996835, 0, 11090619844983584],
    (5, 4): [17724908640070554763, 1775888787149208799, 0, 464776390773540, 19022609644795738],
    (5, 5): [7730186334865612392, 439757564539572280, 0, 60911696445932613, 59706721962890155],
    (6, 0): [17158106544879334716, 2075064111657440866],
    (6, 1): [28244484200559585167, 4344578724186799165, 273474370660088480],
    (6, 2): [19527799100199885660, 1940954399569790812, 0, 74061046891300600],
    (6, 3): [21856060029570521134, 2073560641200984927, 0, 97153009743588428],
    (6, 4): [16207902701833252855, 569407151173205562, 0, 310677862183617917],
    (6, 5): [30471206536614617192, 2982660117635611769, 0, 100757374385947535],
    (6, 6): [20193047464954600875, 2243671940550511208],
    (7, 0): [26935317043869405213, 16864091723573540, 14050652407755862],
    (7, 1): [33792278670727440982, 2779913085184447000, 1062859239154120380],
    (7, 2): [30491732796168421130, 891917377390571657],
    (7, 3): [19835880934470385985, 0, 1772045588033937129],
    (7, 4): [36996094225428464446, 2518007734705582487],
    (7, 5): [45804397405225773213, 4720083529654909678],
    (7, 6): [118352491460465575030, 22857107043464860133],
    (7, 7): [97717193601450730605, 21063790489536915839],
    (8, 0): [0, 33448731878853066221],
    (8, 1): [56522155782663447022, 13647449889613516116],
    (8, 2): [28393473448692542959, 19295858937944910418],
    (8, 3): [50135868994838506181],
    (8, 4): [59433878138505563276],
    (8, 5): [144002474286577082301],
    (8, 6): [255528118065339233182, 58697292971114448403],
    (8, 7): [653350828355008031220, 328421065448731082031],
    (8, 8): [693688938238377370108, 483044710549424721582],
    (9, 0): [90377710794448019551],
    (9, 1): [329985489757085684069],
    (9, 4): [231772880161352804928],
    (9, 5): [197649551902796922232],
    (9, 6): [1431049335501666373226],
    (9, 7): [1847186599537712676720],
    (9, 8): [4975604169596557324987],
    (9, 9): [3208762081602559952056],
}
CELLS = {
    (5, 0, 0, 9): 800645028840169053052,
    (6, 4, 0, 0): 103592650071902418240,
    (7, 0, 1, 0): 808177142712864345586,
    (8, 0, 0, 0): 19360982268342717287415,
    (8, 1, 0, 0): 233083462661780441041,
}


@cache
def sign(u, j, a):
    return sum((-1)**k * comb(j, k) * comb(u-j, a-k) for k in range(a+1))


@cache
def contrast(u, r, a, b, ell):
    return sum((-1)**i * comb(ell, i) * perm(u-a, ell-i)
               * perm(u-b, ell-i) * perm(r, i)**2 for i in range(ell+1))


def score(r, j, t):
    u = W-r
    total = 0
    for (a, b), row in DUAL.items():
        if max(a, b) > u:
            continue
        signs = sign(u, j, a)*sign(u, t, b) + sign(u, t, a)*sign(u, j, b)
        total += signs*sum(c*contrast(u, r, a, b, ell)
                           for ell, c in enumerate(row) if c)
    for (a, b, p, q), c in CELLS.items():
        if max(a, b) <= u:
            total += c*comb(u-a, p)*comb(u-b, q)*(
                comb(u-j, a)*comb(u-t, b) + comb(u-t, a)*comb(u-j, b))
    return total


def upper():
    m = 23483225
    for (a, b), row in DUAL.items():
        for ell, c in enumerate(row):
            assert type(c) is int and c >= 0
            assert type(a) is type(b) is int and min(a, b) >= 0
            assert not c or 0 < max(a, b)+ell <= W
    floor = 0
    for (a, b, p, q), c in CELLS.items():
        assert all(type(x) is int and x >= 0 for x in (a, b, p, q, c))
        assert max(a+p, b+q) <= W and c > 0
        bins = comb(N, a)*comb(N-a, b)*comb(N-a-b, p)*comb(N-a-b-p, q)*2**(a+b)
        hits = m*comb(W, a)*comb(W, b)*comb(W-a, p)*comb(W-b, q)
        k, e = divmod(hits, bins)
        floor += 2*c*((bins-e)*k*k + e*(k+1)**2)
    diagonal = score(0, 0, 0)
    off = [score(r, j, t) for r in range(W+1)
           for j in range(W-r+1) for t in range(W-r+1) if 2*r+j+t >= D]
    cap = m*(diagonal + (m-1)*max(off))
    assert sum(c > 0 for row in DUAL.values() for c in row) == 184
    assert len(CELLS) == 5 and len(off) == 363
    assert (diagonal, max(off)) == (61846310929844740164699520, 444261059028992892)
    assert floor-cap == 1965496261407680621570536 > 0
    return m-1, dict(excluded=m, relations=len(off), diagonal=diagonal,
                     peak=max(off), occupancy=floor, cap=cap, gap=floor-cap)


def main():
    assert (N, D, W) == (18, 5, 9)
    assert M == 6223360 > max(5601024, 2*699624, 2*2146048)
    kernel, lifts = generators()
    words = word_list(kernel, lifts)
    hist = all_pairs(kernel, lifts)
    covered = covering(kernel, lifts)
    best = family()
    hi, proof = upper()
    assert hi == 23483224 > M
    record = dict(problem="dna-codes-constant-gc-content", table="GC",
                  n=N, d=D, w=W, size=M, lower_bound=M, upper_bound=hi,
                  min_distance=D, unordered_distances=hist, pairs=sum(hist),
                  covered=covered, shortening_family_max=best, upper_certificate=proof,
                  encoding="18 columns [4 ASCII blocks of 128, byte indices], zlib+base64",
                  words=words)
    result = json.dumps(record, separators=(',', ':'))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert result.isascii() and len(result)+len(claim)+2 < 950000
    print(result)
    print(claim)


if __name__ == "__main__":
    main()
