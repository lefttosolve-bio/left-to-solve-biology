"""Ordinary GC(18,7,9). All words, all pair distances and an integer dual."""
if not __debug__:
    raise SystemExit(1)

import base64
import json
import zlib
from collections import Counter
from functools import cache
from math import comb, perm

N, D, W, M = 18, 7, 9, 183040
F = 65535
MUL = ("0000", "0123", "0231", "0312")
SCALE = "012213211232112022"
# Grassl, BKLC q=4, n=18, k=9. The two omitted columns are 0 and 15.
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


def parent():
    # Pack GC, within-class, label and unused digit in descending order.
    assert len(SCALE) == N and [i for i, s in enumerate(SCALE) if s == '0'] == [0, 15]
    span = [0]
    for row in ROWS:
        assert len(row) == N
        for factor in (1, 2):
            digits = [int(MUL[factor][int(c)]) for c in row]
            outer = [int(MUL[int(s)][x]) for s, x in zip(SCALE, digits) if s != '0']
            g = sum((x >> 1) << j for j, x in enumerate(outer))
            t = sum((x & 1) << j for j, x in enumerate(outer))
            v = (g << 20) | (t << 4) | (digits[0] << 2) | digits[15]
            span += [u ^ v for u in span]
    assert len(span) == 262144 and span[0] == 0
    groups = Counter()
    for i, v in enumerate(span):
        g, t, a, b = v >> 20, (v >> 4) & F, (v >> 2) & 3, v & 3
        assert g.bit_count() % 2 == 0
        if i:
            assert (g | t).bit_count() + (a != 0) + (b != 0) >= 8
        groups[g] += 1
    assert len(groups) == 2048 and set(groups.values()) == {128}
    return sorted(span)


def words_and_masks(span):
    cols = [bytearray() for _ in range(N)]
    small = {}
    kernel = []
    previous = -1
    for v in span:
        g, t, a = (v >> 20) ^ 1, (v >> 4) & F, (v >> 2) & 3
        if g == 1:
            kernel.append(t)
        k = g.bit_count()
        if k not in (7, 9):
            continue
        # Strict order of the untranslated prefixes proves distinctness.
        assert previous < v >> 4
        previous = v >> 4
        small.setdefault(g, t)
        letters = ''.join('ATCG'[2*((g >> j) & 1) + ((t >> j) & 1)] for j in range(16))
        pair = 'CG' if k == 7 else 'AT'
        word = letters + pair[a >> 1] + pair[a & 1]
        assert len(word) == 18 and set(word) <= set('ACGT')
        assert word.count('C') + word.count('G') == 9
        for col, c in zip(cols, word, strict=True):
            col.append(ord(c))
    assert len(small) == 1430 and len(set(kernel)) == len(kernel) == 128
    packed = []
    for col in cols:
        assert len(col) == M
        data = base64.b64encode(zlib.compress(col, 9)).decode('ascii')
        assert zlib.decompress(base64.b64decode(data, validate=True)) == col
        packed.append(data)
    return packed, small, kernel


def pair_counts(span, masks):
    # For each GC difference count ordered mask pairs of each ending type.
    same, cross = [0]*65536, [0]*65536
    for g in masks:
        w = g.bit_count()
        for h in masks:
            arr = same if w == h.bit_count() else cross
            arr[g ^ h] += 1
    hist = [0]*(N+1)
    for v in span:
        r, s, a = v >> 20, (v >> 4) & F, (v >> 2) & 3
        prefix = (r | s).bit_count()
        # For each first mask there are 128 first words, and XOR by v
        # is a bijection onto the lifts of the second mask.
        d = prefix + a.bit_count()
        if v and same[r]:
            assert d >= D
        if cross[r]:
            assert prefix + 2 >= D
        hist[d] += 128*same[r]
        hist[prefix+2] += 128*cross[r]
    assert hist[0] == M and sum(hist) == M*M
    hist[0] = 0
    assert all(x % 2 == 0 for x in hist) and not any(hist[:D]) and hist[D] > 0
    hist = [x//2 for x in hist]
    assert sum(hist) == comb(M, 2)
    return hist


def saturation(masks, kernel):
    # Every low fiber is its first element plus the low kernel.
    coset = [-1]*65536
    count = 0
    for t in range(65536):
        if coset[t] == -1:
            for k in kernel:
                assert coset[t ^ k] == -1
                coset[t ^ k] = count
            count += 1
    assert count == 512 and min(coset) == 0
    # All two-plane errors supported in a four-subset of the prefix.
    errors = {}
    for support in range(65536):
        if support.bit_count() != 4:
            continue
        parts = [i for i in range(16) if (support >> i) & 1]
        sub = [0]
        for j in parts:
            sub += [x | (1 << j) for x in sub]
        for r in sub:
            errors.setdefault(r, set()).update(sub)
    assert sum(map(len, errors.values())) == sum(comb(16, i)*3**i for i in range(5))
    covered = [0]*65536
    for t in set(masks.values()):
        changes = []
        for r, lows in errors.items():
            bits = 0
            for s in lows:
                bits |= 1 << coset[t ^ s]
            changes.append((r, bits))
        for g, first in masks.items():
            if first == t:
                for r, bits in changes:
                    covered[g ^ r] |= bits
    required = [g for g in range(65536) if 7 <= g.bit_count() <= 9]
    assert all(covered[g] == (1 << count)-1 for g in required)
    return len(required) * 65536


# Symmetrized integer multipliers from #672, evaluated on ordinary words.
DUAL = {
    (0, 0): [0, 0, 0, 5472087235465773297504327661008000, 609032887081778629996285089330000, 86452685707814031752750751797520, 6308459639851676787687146603895, 781010549829871034385212347275],
    (1, 0): [609229461162786794896267260447191654400, 81460783076022564592707672805789286400, 6254120177487942424938887385383337600, 379625531491715444225632228554662400, 21410757030456305763772717337112000, 1268030312151096164906761972121088, 88702517505306732758545208818788, 8500802972654507300436183778232, 1507560721962479230567836312998],
    (1, 1): [702090614340926692314103330444624896000, 93842792157029436910908978602186736000, 7087298984036147711508487081736832000, 409090792216721420933381777010840000, 20629861406300035136523787171365600, 985230576171603193486084337156850, 46851715193039815347093143861340, 2161052534980102575075093892920],
    (2, 0): [776584324965710780295497964699196608000, 98348180363027661051926331727718592000, 7024199998891915991978229899701296000, 386500924273768041190391604289008000, 19082321313492188551743068274607500, 939482680875653913414827311462380, 47165665670002668632494601921880],
    (2, 1): [1686860235357428146943242037162422886400, 221054891417734807888262128509506841600, 16197052769721760694442095151367488000, 886918392515640704144235431643648000, 40357623487467175180720157971962720, 1546411574737453294708290790738128, 49535829045888395431182692482752, 8974510084955571414352440815040],
    (2, 2): [895839717893879555620992405997502400000, 112334870332833508439139486455265600000, 7652030158539054722920871382527376000, 362926873350246652619495271934527360, 11358442607703240377739489402870000, 0, 0, 35393607508875787483812709389180],
    (3, 0): [851842415376003141926999153654443315200, 101344445551861199179055151887551795200, 6751755904278553787040385897900915200, 355664220262285573460614983287832000, 19262514947249301349668181697671200, 1461155945375907004948959201758064, 197884620633824487777852754059744],
    (3, 1): [1730771815293431577943181433817228800000, 215507286567613262247875854287480288000, 14550739702048125867521068399804320000, 681638766925125026126486115721710000, 20733751949766533440172615947407120, 0, 116374923474903982612686729006240],
    (3, 2): [1631157949803113292167236133213068800000, 187366199261753412135171099653704704000, 10965455572482323835067325489662080000, 366055605955362655422064719478056960, 0, 0, 995979811232909589537157550363520],
    (3, 3): [613167001447830342654851361037556352000, 58279757351257818953993203834606560000, 2312723270462231393530253914824691200, 10769910974799882155253744939918720, 0, 2487320961926287970975906986331760, 1635739244755302609377391131395200],
    (4, 0): [786263165068932620327504132995046400000, 72136832649135415364682933391042560000, 2734990003332066698510227236786038400, 21343986159270532115144914703721600],
    (4, 1): [1697222566829391345847503966195302400000, 192722289098708976421871523819024691200, 11046843620266897327299391113437664000, 352976042576994198375048105428467200, 0, 1888127374392135560437440038352000],
    (4, 2): [1329592126136359959607515207461904960000, 126234102957814998080823333789049305600, 4868227753423848482618383147892505600, 0, 0, 8404906497258638932936466798102400],
    (4, 3): [831959404299748118636415853678252800000, 50791777786120768626361453106123520000, 0, 0, 30405211135643826182126421803808000],
    (4, 4): [218917520176635548511310236987417600000, 0, 0, 425672955899013566549769905253312000, 91215633406931478546379265411424000],
    (5, 0): [912666592050016126125089979764352000000, 70215960185894081658715875422637465600, 2529059077276861034050787120719968000, 296160930993340801178353374288422400],
    (5, 1): [1498959653323613252483534457284342784000, 134656803158599000807934070836351980800, 4480787647116801837844037090102131200],
    (5, 2): [992972837615330055167149139031810816000, 59406376731989311263851078116785408000, 0, 82688711663327643823726660980096000],
    (5, 3): [488655949190805079366356708331385088000, 0, 0, 851345911798027133099539810506624000],
    (5, 4): [415192067379557723427812060416579584000, 0, 4236072874618354022199979266243609600, 1779837780077431775389946310339686400],
    (5, 5): [357495273241252200985145211417028608000, 3440074849966100460928716470529561600, 0, 525093881322560058351190534528742400],
    (6, 0): [802690556190948382442946970207220121600, 0, 0, 1864658011040359429026238164708249600],
    (6, 1): [1081385216921276587084573417029378048000, 38424705458642349342952335639072768000],
    (6, 2): [580680442697834937725822963785208832000, 0, 4302289585990569590893873124792064000],
    (6, 3): [451070287939805913364463782215335424000, 0, 7902571662602486934264961501732992000],
    (6, 4): [735562867793495442998002396277723136000],
    (6, 5): [1556857391839528987112444594659609804800, 0, 0, 22813736779056487336512283288385740800],
    (6, 6): [1657561209937463645532637523830017792000, 0, 0, 35827216001130997889823231269198784000],
    (7, 0): [1251824782494819020757083379288873676800, 100845328743147690927895838762700288000, 159927211227476439603452291511700684800],
    (7, 1): [644764813245854286201244581956282880000],
    (7, 2): [648203658040111464647923041804865536000, 53450579741492973458085647783362560000],
    (7, 3): [974284493917201770525146934623437824000, 19670888107588687608470111480648448000],
    (7, 4): [2206688603380486328994007188833169408000],
    (7, 5): [4007154201118460690874408322037323776000, 0, 56389486908340120208655143313575424000],
    (7, 6): [7108623753604087874051105263852978176000],
    (7, 7): [8468611964818900041826697485366867968000, 779719085962968746680991541499159296000],
    (8, 0): [0, 145071849825266891186458694540316672000],
    (8, 4): [816305356795501160175659604407626752000],
    (8, 5): [6342981818348366327234053636063358976000],
    (8, 6): [14352376274536379398701875427262648320000],
    (8, 7): [35628716278526721401692735988316014592000],
    (8, 8): [32430862942635697801964863976116933632000, 400213302904545762783543396174922752000],
    (9, 1): [36525404824419058907334874164554416128000],
    (9, 2): [9374888179839900101874329939345326080000],
    (9, 3): [912489967640677819801003932056168448000],
    (9, 7): [65202369819949914209241855520366301184000],
    (9, 8): [101642280586773767954709412138218344448000],
    (9, 9): [144837177276935209442798639632751271936000],
}
CELLS = {(5, 3, 0, 0): 440139777243788620538424965230166016000, (6, 1, 1, 0): 36255992246068224918862430501305909248000, (7, 1, 0, 0): 11103438564677982502638294275029598208000}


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
    m = 1445036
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
    assert len(off) == 335
    assert floor-cap == 341061057709974094306480041410251352801280000 > 0
    return m-1, dict(excluded=m, relations=len(off), diagonal=diagonal,
                     peak=max(off), occupancy=floor, cap=cap, gap=floor-cap)


def main():
    assert (N, D, W) == (18, 7, 9) and M == 183040 > max(97520, 2*43632, 2*57138)
    span = parent()
    words, masks, kernel = words_and_masks(span)
    hist = pair_counts(span, masks)
    prefixes = saturation(masks, kernel)
    hi, proof = upper()
    assert M < hi == 1445035
    result = json.dumps(dict(problem="dna-codes-constant-gc-content", table="GC",
                             n=N, d=D, w=W, size=M, lower_bound=M, upper_bound=hi,
                             min_distance=D, unordered_distances=hist,
                             prefixes_covered=prefixes, upper_certificate=proof,
                             encoding="18 ASCII columns, each zlib then base64",
                             words=words), separators=(',', ':'))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert result.isascii() and len(result)+len(claim)+2 < 950000
    print(result)
    print(claim)


if __name__ == "__main__":
    main()
