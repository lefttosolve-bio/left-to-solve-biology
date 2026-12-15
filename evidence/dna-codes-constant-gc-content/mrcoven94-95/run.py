"""Exact ordinary GC(19, 8, 9) certificate. No input files required."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from collections import Counter
from functools import cache
from math import comb, perm

N, D, W, M = 19, 8, 9, 140864
MASK = (1 << 17) - 1
SCALE = "011112222233333133"
MUL = ("0000", "0123", "0231", "0312")
# MacWilliams, Odlyzko, Sloane and Ward via Grassl and #777.
ROWS = (
    "100000001302321111",
    "010000003302022330",
    "001000003101321232",
    "000100001000121223",
    "000010000101103312",
    "000001001301102120",
    "000000103301033022",
    "000000013100131011",
    "000000000011111131",
)
# Two low bits are the omitted symbol. The high bits fix the suffix classes.
ENDING = {7: 3, 8: 2, 9: 0}


def parent():
    assert len(ROWS) == 9 and len(SCALE) == 18 and SCALE[0] == '0'
    assert set(SCALE[1:]) <= set("123")
    span = [0]
    for row in ROWS:
        assert len(row) == 18 and set(row) <= set("0123")
        for factor in (1, 2):
            digits = [int(MUL[factor][int(x)]) for x in row]
            outer = [int(MUL[int(s)][x]) for s, x in zip(SCALE[1:], digits[1:], strict=True)]
            g = sum((x >> 1) << i for i, x in enumerate(outer))
            t = sum((x & 1) << i for i, x in enumerate(outer))
            v = (g << 19) | (t << 2) | digits[0]
            span += [x ^ v for x in span]
    assert len(span) == 1 << 18 and span[0] == 0
    groups = Counter()
    for i, x in enumerate(span):
        g, t, a = x >> 19, (x >> 2) & MASK, x & 3
        if i:
            assert (g | t).bit_count() + (a != 0) >= D
        groups[g] += 1
    assert len(groups) == 4096 and set(groups.values()) == {64}
    layers = {k: [g for g in groups if g.bit_count() == k] for k in ENDING}
    assert [len(layers[k]) for k in (7, 8, 9)] == [531, 835, 835]
    span.sort()
    return span, layers


def encode(span):
    alphabet = b'ATCG'
    cols = [bytearray() for _ in range(N)]
    previous = -1
    for x in span:
        g, t, a = x >> 19, (x >> 2) & MASK, x & 3
        k = g.bit_count()
        if k not in ENDING:
            continue
        # Strict order of the unextended prefixes proves uniqueness.
        assert previous < x >> 2
        previous = x >> 2
        hi = g | (ENDING[k] << 17)
        lo = t | (a << 17)
        word = bytes(alphabet[2*((hi >> i) & 1) + ((lo >> i) & 1)] for i in range(N))
        assert len(word) == N and set(word) <= set(b'ACGT')
        assert word.count(b'C') + word.count(b'G') == W
        for col, c in zip(cols, word, strict=True):
            col.append(c)
    result = []
    for col in cols:
        assert len(col) == M
        data = base64.b64encode(zlib.compress(col, 9)).decode('ascii')
        assert zlib.decompress(base64.b64decode(data, validate=True)) == col
        result.append(data)
    return result


def pair_counts(span, layers):
    # Index ordered mask pairs by the XORs of their suffix and prefix classes.
    counts = [[0]*(MASK+1) for _ in range(4)]
    for k, first in layers.items():
        for h, second in layers.items():
            row = counts[ENDING[k] ^ ENDING[h]]
            for g in first:
                for f in second:
                    row[g ^ f] += 1

    # For a fixed difference x and first mask g, each of the 64 lifts y
    # gives exactly one pair (y, y XOR x). The suffix low XOR equals a.
    hist = [0]*(N+1)
    for x in span:
        r, s, a = x >> 19, (x >> 2) & MASK, x & 3
        prefix = (r | s).bit_count()
        for delta, row in enumerate(counts):
            if row[r]:
                d = prefix + (delta | a).bit_count()
                assert (x == 0 and d == 0) or (x != 0 and d >= D)
                hist[d] += 64*row[r]
    assert hist[0] == M and sum(hist) == M*M
    hist[0] = 0
    assert not any(hist[:D]) and hist[D] > 0 and all(v % 2 == 0 for v in hist)
    pairs = [v//2 for v in hist]
    assert sum(pairs) == comb(M, 2)
    return pairs


# Normalized integer weights of #609, applied to arbitrary ordinary codes.
DUAL = {
    (0, 0): [0, 0, 102662933713, 523532629844, 1261231151380, 1719926978199, 1315043527149, 453701635466],
    (0, 1): [47903964991, 621893151477, 3247863600125, 9255959390298, 16053282212216, 17674154329253, 12727783452293, 6915882681970, 3990698862774, 1599642539401],
    (0, 2): [347952194151, 3385616745794, 13811114661651, 30716595362202, 39934192315549, 29334476538340, 9739219761424, 0, 24419051998],
    (0, 3): [1167826978841, 9261764725874, 30254673354747, 51770414766064, 47920160192309, 21827541486055, 6211376429148, 8374760166723],
    (0, 4): [1540987634178, 10164447584632, 25937854081276, 31032560341656, 15259241745692],
    (0, 5): [1568662277005, 8099662379424, 14101679858910, 8642836200844, 1980580142549, 4494233104966],
    (0, 6): [0, 0, 0, 2437466485718],
    (0, 7): [32021026588, 542096566712, 4563061864691, 21402988535634],
    (0, 8): [0, 1061267453905, 9520808559267],
    (0, 9): [0, 3873376147359],
    (1, 0): [13312087668, 361391330876, 2376512118744, 7483951328039, 13437629164302, 14529300354460, 9698278359553, 4933650676820, 3371530483695],
    (1, 1): [819003511430, 8179124724119, 33854905039292, 75756935537775, 98330305443701, 71520990998043, 23619695032474, 1490861947315, 2174319712563],
    (1, 2): [5300771495785, 41268973401754, 132916246291893, 224899957697341, 204736031906479, 83390113023338, 0, 57966193558, 6663960621834],
    (1, 3): [14383081389372, 91528856618427, 230391392875922, 278451289690219, 142276417707179, 0, 0, 33560234419140],
    (1, 4): [22962705126162, 113722386245730, 200274732660844, 129489963454990, 0, 0, 35993012265028],
    (1, 5): [19252266675408, 69031264310736, 66898365852646],
    (1, 6): [10619759022039, 20166258608629, 0, 13362735613858],
    (1, 7): [1369925252661, 0, 3943000580001],
    (1, 8): [160499742704, 0, 8890004688648],
    (1, 9): [0, 7946719849160],
    (2, 0): [50117489850, 1380887605998, 7844664458682, 19934485144170, 26029106126766, 15951260848144, 1829179106911],
    (2, 1): [3797374612788, 31667612621014, 106021062548041, 181189361528490, 160236510124080, 58311122801390, 831758842336, 13607864212946],
    (2, 2): [20025054186452, 128878632023125, 325132367952757, 389810911488710, 195168419306078, 0, 0, 40463336827040],
    (2, 3): [52775465752606, 262470829388614, 466209323486352, 306370833087199, 297109332055, 0, 102960198672306, 53400434767505],
    (2, 4): [61900968800374, 222823763226991, 221746260642518, 0, 0, 102547752726632],
    (2, 5): [49261244597615, 104179853600706, 0, 0, 176070555820231],
    (2, 6): [9693558269657, 225975693215, 0, 87344956121955],
    (2, 7): [0, 0, 13610179844607],
    (2, 8): [2665171572053],
    (2, 9): [0, 8501196572209],
    (3, 0): [151911355325, 3452538988647, 15951709823519, 31249190440625, 28949493903705, 12762608708163, 9791140712123],
    (3, 1): [7999561531550, 56610937220824, 149248416870307, 176690017869200, 78277935731542, 0, 25575725323801],
    (3, 2): [41791865817899, 210006933279776, 368517162113637, 230892695829883, 0, 0, 21142882568403],
    (3, 3): [81085493978541, 294853157575739, 295903577631442, 0, 0, 138998700276279],
    (3, 4): [87373671945448, 187229297025963, 0, 0, 436868359727263, 337012734646748],
    (3, 5): [27485287048247, 19798279477220, 0, 213223717877108, 286875414363971],
    (3, 6): [0, 15],
    (3, 7): [0, 69225678569806],
    (3, 10): [6398341605225],
    (4, 0): [0, 3296933561690, 12238706996762, 12854950621222],
    (4, 1): [11331996947589, 61217252935063, 104594066566389, 52668229717060, 0, 13392794009517],
    (4, 2): [42633780802602, 153028542856096, 138282927625276, 0, 50712180628026],
    (4, 3): [79953672463433, 170821882088359, 0, 4570572800575, 303574848798912],
    (4, 4): [43750487315899, 53734674449471, 0, 183863516497238, 278880498921840],
    (4, 5): [0, 0, 40, 0, 0, 38],
    (4, 6): [0, 132259917703619, 0, 0, 529039670814351],
    (4, 7): [0, 121554176520211, 0, 108129757302612],
    (4, 9): [609399879632],
    (5, 0): [279093413819, 4155487229231, 8905011173553, 5702636455806],
    (5, 1): [7710101459194, 28578957505903, 18374308496095],
    (5, 2): [25840987251678, 43866849645193, 0, 103323545617978],
    (5, 3): [26037493922364, 24460272349226, 0, 125784073245667],
    (5, 4): [0, 0, 39],
    (5, 5): [0, 169445231711570, 31596889113802, 0, 582990259505018],
    (5, 6): [0, 203345395408262, 0, 0, 203345395408389],
    (5, 7): [0, 183608356728582],
    (5, 8): [0, 173777682213385],
    (6, 0): [0, 637724116370],
    (6, 1): [2939785816836, 1648596592344],
    (6, 2): [344692677080, 0, 50444579767143],
    (6, 4): [12505205309456, 157270328322515],
    (6, 5): [0, 167952077638582, 0, 202832780727179],
    (6, 6): [0, 218444027690627],
    (6, 7): [0, 391941760433090, 282095808889153],
    (6, 8): [0, 193617292132633],
    (7, 0): [139650825751, 0, 1080402418457],
    (7, 1): [762902609929, 1257638741892, 8098023250613],
    (7, 2): [0, 13295097551476],
    (7, 3): [13987807455424],
    (7, 6): [0, 233937067667887],
    (7, 7): [0, 219797224162306],
    (7, 8): [0, 120918530414986],
    (7, 9): [0, 41442834433529],
    (7, 10): [13426939614541],
    (8, 0): [0, 2769242160958],
    (8, 1): [0, 1707895697424],
    (8, 2): [3040989065492],
    (8, 7): [0, 16735095890107],
    (8, 8): [0, 65417155916230],
    (8, 9): [8801897880821, 31438202542087],
    (9, 2): [366374988315],
    (9, 6): [1958797526477],
    (9, 8): [20017752847333],
    (9, 10): [1885973651036],
}
CELLS = {
    (0, 5, 0, 3): 20414386965110,
    (0, 7, 0, 1): 104653319735056,
    (1, 7, 0, 0): 334654558641179,
    (2, 6, 0, 0): 106969957773348,
    (3, 0, 5, 0): 14722239460596,
    (5, 3, 0, 0): 592672568209250,
    (6, 1, 1, 0): 130154049951069,
    (6, 2, 0, 0): 434356442596566,
}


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
    # Any larger ordinary code contains a subset of exactly this size.
    m = 1378824
    raw = {(a, b, ell): v for (a, b), row in DUAL.items()
           for ell, v in enumerate(row) if v}
    raw.update(CELLS)
    coeff = {}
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
        coeff[idx], rem = divmod(v*1316818944000, diag)
        assert rem == 0

    def score(r, j, t):
        return sum(c*kernel(idx, r, j, t) for idx, c in coeff.items())

    # r changes of class each way, j GC mismatches and t AT mismatches.
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(N-W-r+1) if 2*r+j+t >= D]
    cap = m*score(0, 0, 0) + m*(m-1)*max(values)
    floor = sum(coeff[idx]*collisions(idx, m) for idx in CELLS)
    assert score(0, 0, 0) == 26336378880000553063956480000
    assert max(values) == 3080866588020574617600
    assert floor - cap == 13722782409882453444938956800
    assert len(values) == 370
    assert floor > cap
    assert len(coeff) == 265 and len(CELLS) == 8
    return dict(excluded=m, types=len(values), diagonal=score(0, 0, 0),
                max_off=max(values), floor=floor, cap=cap, gap=floor-cap)


if __name__ == "__main__":
    span, layers = parent()
    words = encode(span)
    pairs = pair_counts(span, layers)
    upper = upper_bound()
    record = json.dumps(dict(table="GC", n=N, d=D, w=W, size=M,
                             encoding="base64(zlib(ASCII columns))", words=words,
                             pairs=pairs, upper=upper), separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(upper["excluded"]-1)]})
    assert len(record.encode()) + len(claim.encode()) + 2 < 950000
    print(record)
    print(claim)
