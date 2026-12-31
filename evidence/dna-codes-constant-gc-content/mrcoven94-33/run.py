"""Integer certificates for the (20,10,10) GC,RC cell."""
if not __debug__:
    raise SystemExit(1)

import json
from functools import cache
from math import comb, perm

N, D, W = 20, 10, 10
M = 6076
U, V = 882525, 1036275
SHIFT_G, SHIFT_T = 18450, 1023
F = (1 << N) - 1
ORDER = (*range(10), *range(19, 9, -1))
COMP = str.maketrans("ACGT", "TGCA")
ROWS = """00001000022213130211
00002021301303030122
00000011222010021221
00003023212011220332
00002033010220130132
00003021223321011130
00003022032203023012
00001002200022211121
00003032121232231323
00000012010032121312
10002011133212121133
01002003102100232111
00100020322301231301
00011021201210222100
00000103220323113012""".split()


def generate():
    # A row is stored with its first digit in the least significant bits.
    assert len(ROWS) == 15 and U | V == F
    bases = [(0, 0)]
    offsets = [(0, 0)]
    for i, row in enumerate(ROWS):
        assert len(row) == N and set(row) <= set("0123")
        x = sum((int(c) >> 1) << j for j, c in enumerate(row))
        y = sum((int(c) & 1) << j for j, c in enumerate(row))
        # Multiples by 1 and omega with omega^2 = omega + 1.
        if i < 10:
            offsets.extend([(x, y), (x ^ y, x), (y, x ^ y)])
        else:
            for a, b in ((x, y), (x ^ y, x)):
                bases += [(g ^ a, t ^ b) for g, t in bases]
    assert len(bases) == 1024 and len(offsets) == 31
    parent = set()
    for a, b in offsets:
        for x, y in bases:
            p, q = x ^ a, y ^ b
            q ^= p & (F ^ 1023)  # Field conjugation on the second half.
            g = (p & U) ^ (q & V) ^ SHIFT_G
            t = (q & U) ^ (p & (F ^ U)) ^ SHIFT_T
            assert 0 <= g <= F and 0 <= t <= F and g.bit_count() % 2 == 0
            parent.add((g, t))
    assert len(parent) == 31744
    return {''.join("ATCG"[2*((g >> j) & 1) + ((t >> j) & 1)] for j in ORDER)
            for g, t in parent if g.bit_count() == W}


def rc(word):
    return word.translate(COMP)[::-1]


def lower_bound():
    assert (N, D, W) == (20, 10, 10) and M > 2868
    layer = generate()
    assert all(rc(x) in layer for x in layer)
    fixed = sum(x == rc(x) for x in layer)
    words = sorted(x for x in layer if x < rc(x))
    assert len(words) == M and len(layer) == 2*M + fixed
    mates = list(map(rc, words))
    both = words + mates
    assert len(set(both)) == len(both) == 2*M
    assert set(both) == {x for x in layer if x != rc(x)}
    own = [0]*(N+1)
    for x, y in zip(words, mates, strict=True):
        d = sum(a != b for a, b in zip(x, y, strict=True))
        assert D <= d <= N and d % 2 == 0
        own[d] += 1

    # Bit k in seen[j][c] records whether earlier word k has letter c at j.
    seen = [{c: 0 for c in "ACGT"} for _ in range(N)]
    hist = [0]*(N+1)
    for i, word in enumerate(both):
        assert len(word) == N and set(word) <= set("ACGT")
        assert word.count("C") + word.count("G") == W
        bit = 1 << i
        previous = bit - 1
        planes = [0]*N.bit_length()
        for j, c in enumerate(word):
            # Increment each earlier word's distance iff its letter differs.
            carry = previous ^ seen[j][c]
            seen[j][c] |= bit
            for k in range((j+1).bit_length()):
                old = planes[k]
                planes[k] = old ^ carry
                carry &= old
            assert not carry

        # Partition the i earlier words by their full binary distances.
        bins = [previous]
        for plane in planes:
            bins = [v & ~plane for v in bins] + [v & plane for v in bins]
        assert not any(bins[:D]) and not any(bins[N+1:])
        assert sum(v.bit_count() for v in bins) == i
        for d in range(D, N+1):
            hist[d] += bins[d].bit_count()
    assert sum(own) == M and sum(hist) == comb(2*M, 2)
    assert not any(hist[:D]) and hist[D] and own[D]
    return words, own, hist, fixed


COEFF = {
    (0, 0, 2): 1193803221710085691727770451705856,
    (0, 0, 3): 78430529598750558295440157048832,
    (0, 0, 4): 3106288152899841270787969384448,
    (0, 0, 5): 92705469480761094427914534912,
    (0, 0, 6): 2191859924711976766795677696,
    (0, 0, 7): 38187601168693789137567744,
    (0, 0, 8): 96933592620736347897856,
    (1, 0, 0): 191194872474607514117845322093821952,
    (1, 0, 1): 55170409490466784977416113392451584,
    (1, 0, 2): 4210505687617315015163237105664000,
    (1, 0, 3): 187092568140381366620249999278080,
    (1, 0, 4): 5892921429943662045571250651136,
    (1, 0, 5): 138350007082782197331320111104,
    (1, 0, 6): 2245478542217235223988404224,
    (1, 0, 7): 27180408338239260398190592,
    (1, 0, 8): 4028198797576876068962304,
    (1, 0, 9): 1016388980114149250957312,
    (1, 1, 0): 370992798503895481350802202672758784,
    (1, 1, 1): 42455304622111540428483611032813568,
    (1, 1, 2): 2326353661692364680282971387723776,
    (1, 1, 3): 82394778320470325101276879126528,
    (1, 1, 4): 2034265198256444976098611036160,
    (1, 1, 5): 30857107335829140141150044160,
    (1, 1, 8): 3477607923378848580763648,
    (1, 1, 9): 519358613505895682801664,
    (2, 0, 0): 472538537814002133037512086352035840,
    (2, 0, 1): 67330823924668052075437620056817664,
    (2, 0, 2): 3984628883632165200202547763085312,
    (2, 0, 3): 143188281763260612350330617724928,
    (2, 0, 4): 3426613019984192796794411810816,
    (2, 0, 5): 47822703272671467963968126976,
    (2, 0, 7): 3354581930511363716677632,
    (2, 1, 0): 785851493255732322544142686697291776,
    (2, 1, 1): 74328723497339742617604358183845888,
    (2, 1, 2): 3391375895290741923961345677459456,
    (2, 1, 3): 94228340693995602564518965673984,
    (2, 1, 4): 1465793423182796382528751009792,
    (2, 1, 5): 260762803987897564341993472,
    (2, 1, 7): 93156639648156873419390976,
    (2, 2, 0): 321181394871166231780386282735140864,
    (2, 2, 1): 24988603802753663967118117566414848,
    (2, 2, 2): 877716702781199521058814160797696,
    (2, 2, 3): 14887483653787457143732290191360,
    (2, 2, 6): 515334068919977958367559680,
    (2, 2, 7): 1930202600443891708592128,
    (3, 0, 0): 535869462037398648682705787685961728,
    (3, 0, 1): 58283665660344048722026586961870848,
    (3, 0, 2): 2809485947599138355313116025192448,
    (3, 0, 3): 76498579408569518865982563549184,
    (3, 0, 4): 1007164288837991900447034572800,
    (3, 0, 5): 654047172345304540224946176,
    (3, 0, 6): 1227585452556569144062902272,
    (3, 1, 0): 617704798830367498341605365132558336,
    (3, 1, 1): 48877214492409092537772608413761536,
    (3, 1, 2): 1756674985518367364902175004164096,
    (3, 1, 3): 30777805646976947849628613607424,
    (3, 1, 6): 1409567345165686507588026368,
    (3, 2, 0): 397520405811006990281434429543940096,
    (3, 2, 1): 23607898744637873204592080328851456,
    (3, 2, 2): 513242021900507760671921329405952,
    (3, 2, 3): 52199261894128665719082057728,
    (3, 2, 5): 22642716444115934521799475200,
    (3, 3, 0): 89840146681011583911943068568256512,
    (3, 3, 1): 3134559472153838276584130232713216,
    (3, 3, 4): 167691229633881648492724617216,
    (3, 3, 7): 2148276650885779117559513088,
    (4, 0, 0): 400361280571520514420833426652266496,
    (4, 0, 1): 37486540635073500208844130603761664,
    (4, 0, 2): 1281431482497275473195444872413184,
    (4, 0, 3): 14029272537886897592887934976000,
    (4, 0, 5): 4075284357354607217955831808,
    (4, 1, 0): 350492697061086427605507156522041344,
    (4, 1, 1): 22929255608216614727202907264909312,
    (4, 1, 2): 537804038321175122717753986777088,
    (4, 1, 5): 17482888993723361359548121088,
    (4, 2, 0): 153581638533546300172725903884812288,
    (4, 2, 1): 6262191856463981135689308256075776,
    (4, 2, 4): 554454230703369074887998046208,
    (4, 3, 0): 39746215432878026158687928075681792,
    (4, 3, 3): 3271106905950405689226811146240,
    (4, 3, 6): 14193140456805017664683507712,
    (5, 0, 0): 300838464741111873965324830513299456,
    (5, 0, 1): 17077851021849414912971969545633792,
    (5, 0, 2): 143846347343365016669160579530752,
    (5, 1, 0): 167654927521052622743990245871583232,
    (5, 1, 1): 6240768206389952347545140132315136,
    (5, 2, 0): 37275272294357241909541572741955584,
    (5, 2, 3): 6346831283519537162960555212800,
    (5, 3, 2): 91841125347077813628019054477312,
    (5, 4, 1): 157332177788938900654749179183104,
    (5, 4, 4): 246521620544796007804723789824,
    (6, 0, 0): 157882987593858582925655674072334336,
    (6, 0, 2): 190868846354232275711243445075968,
    (6, 1, 0): 47972325155027122955797829030772736,
    (6, 1, 2): 134660363403687287503381696872448,
    (6, 3, 1): 1198382762615095161294576852926464,
    (6, 4, 0): 3554891009232838243755361338130432,
    (7, 1, 0): 15091610482871003872378123037179904,
    (7, 3, 0): 6004822852725225521474625192591360,
    (8, 0, 0): 81322230092314034496148591505047552,
    (8, 1, 0): 20855724862193776443537182846615552,
    (9, 0, 0): 1447059590876268777993705140751695872,
    (9, 1, 0): 157195614590167295947777475400957952,
    (5, 2, 0, 0): 1151003085045550507026772438594617344,
    (6, 0, 1, 0): 4626732675091511891267367340894846976,
}
LIMIT = 268958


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
    assert m % 2 == 0 and len(COEFF) == 105
    floor = 0
    for idx, c in COEFF.items():
        a, b, *tail = idx
        assert all(type(i) is int for i in idx)
        assert type(c) is int and c > 0 and 0 <= b <= a <= W
        if len(tail) == 1:
            assert 0 <= tail[0] <= W-a and sum(idx) > 0
        else:
            p, q = tail
            assert 0 <= p <= W-a and 0 <= q <= W-b
            floor += 2*c*collisions(idx, m)

    def score(r, j, t):
        return sum(c*(kernel(idx, r, j, t) + kernel(idx, r, t, j))
                   for idx, c in COEFF.items())

    diag = score(0, 0, 0)
    values = [score(r, j, t) for r in range(W+1)
              for j in range(W-r+1) for t in range(W-r+1) if 2*r+j+t >= D]
    cap = m*diag + m*(m-1)*max(values)
    assert len(values) == 381
    assert diag == 268956673891645322477643022772410351878144
    assert max(values) == 611307499091996418770085683392413696
    assert floor - cap == 521083113833425358571260378298459768225792
    assert floor > cap
    return m//2 - 1


if __name__ == "__main__":
    words, own, pairs, fixed = lower_bound()
    hi = upper_bound()
    assert hi == 134478
    record = json.dumps({"table": "GC,RC", "n": N, "d": D, "w": W, "size": M,
                         "fixed_removed": fixed, "self_distances": own,
                         "unordered_distances": pairs, "words": words},
                        separators=(",", ":"))
    claim = json.dumps({"interval": [str(M), str(hi)]})
    assert len(record) + len(claim) + 2 < 950000
    print(record)
    print(claim)
